# Model compiler: SBML in

First part of the pipeline in [docs/model_interface.md](../docs/model_interface.md): SBML → model
IR → lane channels. Every tool downstream (stage-1 C copy, `stage2/gen_model.py`, `stage2/sim.py`)
now accepts an `.xml` or `.sbml` file wherever it took a BioNetGen `.net`.

| File | What it is |
|---|---|
| [sbml_import.py](sbml_import.py) | SBML (Level 2 or 3, via python-libsbml) → `ImportedModel`: species, initial counts, lane channels, slow-path reactions, model features (rules, events), a per-reaction report and warnings. `python compiler/sbml_import.py MODEL.xml` prints the report |
| [ir.py](ir.py) | **Model IR v2** (docs/work_plan.md W1): compartments with volume laws and division, mass-action propensities with volume and parameter scales, stack programs for every other law, events, observables, and an explicit `unsupported` list. Reference evaluator `run`; `from_network` and `with_growth` for `.net` models |
| [sbml_ir.py](sbml_ir.py) | SBML → IR v2. `python compiler/sbml_ir.py MODEL.xml` prints the summary. `ssafpga.Model.load` uses it for every SBML file |
| [sbml_export.py](sbml_export.py) | Writes a `.net` model as SBML, in the stochastic style (items, falling-factorial laws, as in DSMTS) or the deterministic style (moles, concentrations, mass-action laws, as BioNetGen and COPASI export) |
| [copasi_check.py](copasi_check.py) | Checks against COPASI (below); needs `pip install python-copasi copasi-basico` |
| [tests/test_ir.py](tests/test_ir.py) | IR v2: identical channels for constant models, law fidelity at random states, growth, division, events, the SBML Test Suite stochastic cases 1–39 |
| [tests/test_sbml.py](tests/test_sbml.py) | `python -m pytest compiler/tests` (set `SSA_SLOW=1` for the four large networks, about 20 min) |

Requires `pip install python-libsbml` (5.22 used) and sympy.

## Semantics

- **Propensity.** A kinetic law is a rate in substance units per time. Species symbols mean
  amounts if `hasOnlySubstanceUnits`, concentrations (amount / compartment size) otherwise. The
  propensity is the law taken literally at the molecule counts, times F molecules per substance
  unit (1 for `item`, N_A for `mole`, scaled by the unit's multiplier and scale).
- **Units.**
  - SBML Level 2 with no units declared defaults to moles. That is often not what a model written
    for stochastic simulation means, so the importer warns and offers `--substance-units item`.
  - Level 3 leaves undeclared units undefined; the importer assumes items and warns.
- **Lane channels.** A polynomial propensity is rewritten in the falling-factorial basis
  Σ c_k Π C(n_i, k_i). Each positive term of order ≤ 2 becomes a channel firing the reaction's
  stoichiometry. For a reversible reaction, negative terms become the reverse channel.
- **Deterministic form.** One exception to the literal reading: a single monomial k·Π n_i^e_i
  whose exponents equal the reactant stoichiometry (k·A² for 2A → …) is read as mass action,
  k·A(A−1)…. That is the form the modeller meant for the master equation. The importer warns, and
  `--literal` keeps the extra lower-order term as a second channel instead. COPASI's own reading
  of such laws agrees (see "Against COPASI").
- **Constant and boundary species** fold into the rate constants.
- **Nothing is refused.** Order-3 laws, laws with negative terms, rational laws (Michaelis–Menten,
  Hill), general expressions, explicit time dependence, rules, events and variable compartments
  are all imported, classified and listed as slow-path work. Only the lanes cannot run them yet;
  the ARM slow path does not exist. `lane_network()` raises with the report in that case.

## Model IR v2 (2026-12-18)

[sbml_import.py](sbml_import.py) still builds the lane channels. [sbml_ir.py](sbml_ir.py) reads the
same SBML into the IR v2 of [ir.py](ir.py), which no longer stops at "slow path":

| SBML construct | IR v2 |
|---|---|
| Mass action (any order), constant volumes | `MassAction(c, pattern)`; c identical to the lane importer's |
| Compartment size set by a rate rule dV/dt = gV or = r, or an assignment rule V = f(t) | volume law: exponential, linear, or a program in t |
| Laws that depend on a varying volume, or on a parameter an event changes | `MassAction.scales`, e.g. `{"V:cell": -1}` for a bimolecular law: the factor is applied at run time, never frozen at the initial value |
| An event that resets a growing compartment at a threshold and halves its species | **division**, with exact binomial partitioning (warned: SBML's own halving is deterministic) |
| Rational laws (Michaelis–Menten, Hill), explicit time dependence, general expressions, irreversible laws with negative terms | `Program`: a stack program, evaluated by `ir.run` (and by the engines, W3–W5) |
| Time- and state-triggered events | events with assignments converted to molecule counts |
| Assignment rules on species | observables |
| Rate rules on species, algebraic rules, delayed events, variable stoichiometry | `unsupported`, with the reason |

Checks ([tests/test_ir.py](tests/test_ir.py), 85 tests):
- Constant models: identical channels and initial counts to the lane importer for every DSMTS
  file, the eight small benchmark networks in both SBML styles, and the four large ones (scratch
  check, 2026-12-18).
- Law fidelity: at random counts, volumes (0.7–2.5 × V0), parameter values and times, the IR's
  propensities equal the SBML law to 10⁻⁹ relative, for growth models (amount and concentration
  species), rational, Hill, time-dependent, piecewise, order-3 and negative-term laws, and every
  suite case.
- Growth: rate rules and assignment rules give the right law; bimolecular, first- and zero-order
  reactions get V⁻¹, V⁰ and V¹; a division event is recognised for amount and concentration species,
  and an event that halves only some species, or quarters concentrations, is not.
- SBML Test Suite stochastic cases 00001–00039 (the DSMTS): all import with nothing unsupported;
  events, rules and the observable of 00019 are found.
- Not yet: COPASI on growth and rational models. That compares simulations, so it moves to W3.

## Checks (2026-12-15)

- **DSMTS models** (independent SBML from the Discrete Stochastic Model Test Suite, copies in
  RSSALib):
  - 003 dimerisation imports to the expected tables; `k1·P·(P−1)/2` becomes c = k1.
  - 001 birth–death and 002 immigration–death, run on the stage-1 C lane straight from SBML
    (200,000 trajectories, T = 50), match the exact moments: means z = +0.15 and +0.28, variances
    within 0.3 %.
  - 003 and 004 run through the RTL lane bit-exactly against the C copy.
- **Round trip** of all 12 benchmark `.net` models through both SBML styles: identical tables,
  c to 1e-12 relative. For the Design A models the compiled 17-bit mantissas match bit for bit.
  This is self-consistency (my exporter, my importer): it checks the unit and homodimer
  arithmetic, not agreement with other tools.
- **Classification** of reversible, homodimer (both readings), boundary-species, rational, Hill,
  non-integer power, time-dependent, order-3 and signed laws.
- **Speed:** about 1.3 ms per reaction (egfr_net, 3,749 reactions, 5 s).

## Against COPASI (2026-12-15, COPASI 4.49.313 via python-copasi / basico)

[copasi_check.py](copasi_check.py) `convention | reexport | stats`:

- **COPASI's propensity convention, measured.** On 2A → 0 with A(0) = 10, where the readings give
  exactly known, clearly different means, COPASI's direct method multiplies *every* law by
  (A−1)/A per stoichiometry-2 substrate, whatever form the law is written in (20,000 trajectories:
  within 0.7 σ of that reading, 10–30 σ from the literal ones). So:
  - deterministic-form laws (k·A², k·[A]²·V, what COPASI and BioNetGen export): COPASI and this
    importer agree — both give mass action k·A(A−1);
  - laws already written for counts (DSMTS-style k·P·(P−1)/2): COPASI computes k·(P−1)²/2, this
    importer the law as written, which is what DSMTS defines. On DSMTS 003 at T = 10, COPASI's P
    mean is 52.54 ± 0.04, an independent SSA gives 52.57 for COPASI's reading and 52.21 for the
    DSMTS one, and the lane gives 52.22.
  - `--convention copasi` reproduces COPASI's reading when wanted (such laws usually gain
    negative terms and go to the slow path).
- **Re-export:** all 14 benchmark models, written by us in both styles, loaded by COPASI and
  written back by COPASI (SBML L2V4, its own unit definitions), import to tables identical to the
  `.net` (relative error ≤ 2 × 10⁻¹⁵).
- **Statistics:** COPASI direct-method ensembles (4,000; 20,000 for the two closest cases) vs
  the stage-1 C lane (200,000–400,000) from the same SBML file, means and variances of every
  species: dimerisation, two-stage, telegraph, birth–death, multistate, Vilar, DSMTS 004 all
  |z| ≤ 1.9 (28 species, 56 tests). DSMTS 003 differs, by the convention above.

## Not yet checked

- BioNetGen's own SBML export (`writeSBML`); BioNetGen is not installed.
- The full DSMTS suite (about 40 models with published means and variances); only 4 are local.
- SED-ML input, and output files (HDF5 or CSV time courses), which need the lane's output grid.
