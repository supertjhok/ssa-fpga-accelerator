# Model input, method selection and results: design notes

Status: analysis, 2026-12-15. Nothing here is built yet. It records the questions raised once
the Design A lane worked (stage 2):
- how users give the engine a reaction network and get results back;
- how the engine should move between exact simulation and cheaper approximations by itself;
- how to support models that are more than small mass-action networks, without throwing them away.

References marked **[verify]** are cited from memory and have not yet been checked against the
paper. The others are in [literature_survey.md](literature_survey.md) or were checked on
2026-12-15.

## 1. Principles

1. **SBML in, standard formats out.** Most tools users already have (COPASI, BioNetGen, Tellurium,
   VCell, CellDesigner) export SBML. The engine should not need its own modelling language.
2. **Never refuse a valid model.** Each feature of a model maps to the fastest engine able to run
   it exactly or to a stated accuracy. Whatever the FPGA lanes cannot do runs on the ARM cores (the
   slow path) or on the PC. The tool reports how much of the work went where, so slow-path use is
   visible rather than silent.
3. **Accuracy is a user setting, not an accident of the method.** Approximate methods are welcome
   (decision 2 of [design_space.md](design_space.md) §8). But the user asks for an accuracy, the
   engine picks methods to meet it, and the output says what was used.
4. **Match COPASI's interpretation.** Where SBML is ambiguous for stochastic simulation (below), do
   what COPASI does. That makes "run the same file in COPASI" the validation for every import.

## 2. Pipeline

```
SBML (+ SED-ML)  ->  import & classify  ->  model IR  ->  planner  ->  engines  ->  results
                     (PC, libsbml)                       (PC)         FPGA lanes / ARM / PC
```

- **Import** reads the file with python-libsbml. It resolves function definitions, assignment
  rules, initial assignments, compartments and units. It then converts every kinetic law into a
  stochastic propensity (§3).
- **Model IR** is engine-neutral. It lists species with initial amounts and observed or estimated
  ranges. Each reaction carries its stoichiometry, a classified propensity (§4), any time
  dependence, and the events. Today's `CompiledModel` (stage 1) is the special case "mass-action,
  order ≤ 2, no time dependence".
- **Planner** assigns each reaction (or the whole model) to a simulation method and an engine
  (§5, §6). It also chooses the format parameters that stage 1 sizes by hand today: count bits, W,
  Ft.
- **Engines**:
  - Design A lanes: small mass-action networks;
  - Design B lanes: large sparse networks, including spatial models expanded into voxels;
  - leap mode in the same lanes (Design C);
  - the ARM slow path: general rate expressions, events, ODE parts of hybrids;
  - PC solvers: ODE, moment equations and mass fluctuation kinetics (MFK), used for screening and
    planning.

## 3. SBML to stochastic propensities

SBML kinetic laws are rates for the deterministic equations, usually in concentration units.
Converting them for stochastic simulation has known traps.

| Issue | Handling |
|---|---|
| Concentrations vs amounts | Convert to molecule counts with compartment volume × N_A, honouring `hasOnlySubstanceUnits` and the unit definitions |
| Bimolecular constants | c = k / (N_A V) for heterodimers. For a homodimer, k·A² in SBML becomes c·A(A−1)/2. Follow COPASI's convention exactly, including whether the factor 2 goes into c |
| Reversible reactions | Split into forward and reverse channels when the law separates as f − r. Otherwise mark it non-separable and send it to the slow path, with a warning |
| Several compartments | Each species keeps its own volume; transport reactions convert units |
| Boundary or constant species | Fold into the rate constants, or keep them as clamped species |

**Validation for every imported model:** run COPASI's stochastic direct method on the same SBML
file and compare means, variances and distributions, the same way stage 0 compares against exact
results.

## 4. What a model can contain, and where it runs

Nothing is rejected. Each feature has a destination.

| Feature | Example | Engine | Notes |
|---|---|---|---|
| Mass-action, order ≤ 2 | most rule-based expansions | Design A/B lanes | today's path |
| Mass-action, order 3+ | trimer formation | lanes with a wider count-product unit; for now the slow path | x(x−1)(x−2)/6 is one more multiplier stage |
| Rational rate laws in species counts | Michaelis–Menten, Hill with integer n, competitive inhibition | lanes with a *propensity program* (below) | numerator and denominator are polynomials; the division uses the existing reciprocal unit |
| General expressions | non-integer Hill exponents, exp, piecewise | slow path at first; later table-lookup units (the segmented-polynomial units already in the lane) | |
| Assignment rules on species or parameters | totals, derived quantities | evaluated inside the propensity program, or on the ARM | |
| Explicit time dependence, piecewise constant | SBML events at fixed times, dosing | lanes: stop each trajectory at the next breakpoint (generalising today's stop-at-T), change parameters, continue | natural fit with the output time grid (§7) |
| Explicit time dependence, continuous | periodic forcing, circadian inputs | thinning with an upper bound on the total propensity (Extrande, Voliotis et al. 2016 **[verify]**); tRSSA (Thanh & Priami 2015) and MNRM (Anderson 2007) also cover it | rejection sampling is already part of Design B (RSSA) |
| State-triggered events | threshold crossings, cell division | the lane flags the trigger condition each step; the ARM applies the event | |
| Rate rules (ODE-defined species) | deterministic buffers | hybrid: species integrated on the ARM between events | HRSSA (Marchetti, Priami & Thanh 2016) |
| Spatial | several compartments (core SBML); the SBML spatial package **[verify maturity]** | reaction-diffusion master equation (RDME): voxelise, diffusion becomes first-order hops between voxels, the network grows to N × voxels but stays sparse | Design B territory, next-subvolume method (Elf & Ehrenberg 2004). Isaacson 2009: voxels cannot be made arbitrarily small for bimolecular reactions |

**Caution on non-mass-action laws.** Using a deterministic reduced law such as Michaelis–Menten as
a stochastic propensity is itself an approximation (stochastic quasi-steady state). It is often
good, sometimes badly wrong. The import should run it as COPASI does but say so in the output, and
offer the elementary mass-action expansion when the model provides one.

**Propensity program.** A configurable lane (§8) can evaluate more than mass-action laws if each
reaction's propensity is a short fixed-length program over a few operations:
- multiply by a species count or by (count − k);
- multiply by a constant;
- add;
- reciprocal, using the existing unit;
- table lookup.

Per-model builds would instead compile the expression straight into the pipeline, like a small
high-level-synthesis step. The cost is unknown and has to be measured, as for the configurable
lane.

## 5. Choosing a method automatically: exact → leap → Langevin → moments

Simulating every reaction becomes pointless once many events happen in the time over which no
propensity changes appreciably. The standard ladder, from exact to cheapest:

| Level | Method | Valid when | Cost per unit of simulated time |
|---|---|---|---|
| 0 | Exact SSA (Design A/B) | always | ∝ number of events |
| 1 | Tau-leaping (Poisson; binomial or other bounded variants near zero) | no propensity changes much over a leap (Gillespie 2001; Cao, Gillespie, Petzold 2006 step selection) | ∝ number of leaps |
| 2 | Chemical Langevin equation | additionally, every reaction fires many times per leap (Gillespie 2000, J. Chem. Phys. 113:297 **[verify]**) | Gaussian instead of Poisson draws |
| 3 | Moment equations: MFK, linear noise approximation | fluctuations small and close to Gaussian (MFK sets third central moments to zero) | one ODE system for means and covariances, no ensemble at all |
| 4 | Deterministic mass action | fluctuations negligible | one ODE system |

Mass fluctuation kinetics (Gómez-Uribe & Verghese, J. Chem. Phys. 126:024109 (2007),
10.1063/1.2408422) evolves the means and covariances together. Each reaction's effective rate is
its mass-action rate plus a correction from the covariances, and the closure drops third-order
central moments. It reduces to mass action when there are no second-order reactions or the
fluctuations vanish. Follow-on work:
- equilibria and local dynamics of MFK: Azunre, Gómez-Uribe & Verghese, IET Syst. Biol. 5:325
  (2011), 10.1049/iet-syb.2011.0013;
- when moment closures can be trusted: Schnoerr, Sanguinetti & Grima, J. Chem. Phys. 141:084103
  (2014), 10.1063/1.4892838, and 143:185101 (2015), 10.1063/1.4934990;
- overview of Langevin, system-size expansion and moment-closure methods: the same authors' review,
  J. Phys. A 50:093001 (2017), 10.1088/1751-8121/aa54d9.

**How to decide automatically.** Three layers, coarse to fine.

1. **Planning, on the PC, before the run.**
   - Integrate the moment equations (MFK) for the requested time span. This takes milliseconds and
     gives each species' expected range and coefficient of variation over time, and each
     reaction's expected firing rate.
   - Use these to:
     - size the formats (count bits, W, Ft);
     - flag species that will stay in the hundreds or above (leap or Langevin candidates) and those
       near zero (must stay exact);
     - estimate events per trajectory, and so the cost of exact simulation.
   - If the user asks only for means and variances and the closure is trustworthy, MFK alone may
     answer the question. Trustworthiness is checked as in Schnoerr et al. 2014: compare two
     closures, or check against a short exact ensemble. The output says so.
2. **Per step, in the lane.** The lane already computes every propensity each step, which is
   exactly what a leap decision needs. For each trajectory and step:
   - compute the Cao–Gillespie–Petzold leap size τ_ε for the accuracy ε the user asked for;
   - if a0·τ_ε is large (more than about 10 expected events per leap), take a leap: one
     Poisson-distributed firing count per reaction;
   - otherwise take an exact step.

   This is the adaptive scheme of StochKit2 and cuTauLeaping, but per trajectory and in hardware.
   It needs pipelined Poisson samplers (the novelty and risk already noted for Design C). The
   normal approximation, used when the mean is large, is the Langevin limit and is cheap.
3. **Per reaction (partitioning), when scales are mixed.** Fast reactions on abundant species are
   leaped or treated as Langevin, while slow or low-copy channels stay exact. Examples are the
   Haseltine–Rawlings hybrid, slow-scale SSA and partitioned leaping (literature survey §3).
   Partitions are recomputed as populations change. This is the most complex mode; build it only
   if a target model needs it.

**Keeping approximations honest.**
- Every result records the method mix (fraction of simulated time and of reactions per level).
- On request, a small exact sub-ensemble estimates the bias. Better still, multilevel Monte Carlo
  (Anderson & Higham 2012) couples leap paths with exact corrections to give *unbiased* estimates
  at most of the leap speed. That is Design C, and it fits the ensemble lanes well.

**Effect on the energy claim.** "Energy per event" stops being the right unit once events are
skipped. For approximate runs, compare *energy per trajectory to a given accuracy* (or per unit of
simulated time) against the CPU and GPU tau-leap baselines. Those baselines are still owed from
stage 0.

## 6. Results: what users get back

- **Time courses on an output grid.** Most users want x(t_k) at chosen times, either per trajectory
  or summarised: means, variances, covariances, histograms or quantiles at each t_k.
- **Hardware consequence.** When an event or leap crosses the next output time, the lane emits a
  record (slot, k, counts) to an output FIFO, then DMA to DDR. One τ can cross several grid points,
  so the record repeats. This generalises the current stop-at-T logic and shares it with the
  breakpoints of §4. Records are far fewer than events, so bandwidth is small.
- **Reduction on the ARM.** For ensemble statistics the ARM cores accumulate moments and histograms
  as records arrive. The PC receives kilobytes, not every trajectory. This is the "ARM runs the
  loop" claim in practice.
- **Formats.**
  - CSV or TSV laid out like COPASI's time-course reports for small outputs;
  - HDF5 for large ensembles and per-trajectory output;
  - eventually SED-ML and COMBINE archives: SED-ML describes the experiment (method, time span,
    output grid, observables), and a `.omex` archive bundles it with the SBML. That gives a
    COPASI-compatible round trip and a reproducible record.
- **Provenance in every result:**
  - the model's checksum;
  - each reaction's classification and engine;
  - the method mix of §5;
  - the formats used;
  - flags from the counters already in the lane (overflow, negative counts, truncation to zero,
    precision gap exceeded);
  - seeds and stream indices;
  - the bitstream version.

## 7. Interfaces

- **Command line:**
  `ssa-fpga run model.xml --t-end 100 --samples 0:1:100 --trajectories 1e6 --accuracy 1e-3 --out results.h5`.
  It also accepts a `.omex` or SED-ML file in place of the options.
- **Python API:** the same, for notebooks and parameter scans. A scan reuses one compiled model
  and changes only the rate constants and initial counts, which are already run-time inputs of the
  lane.
- **COPASI:** COPASI has no plug-in interface for simulators, as far as I know **[verify]**. A
  round trip through SBML and SED-ML files is the realistic integration.

## 8. The decision this forces early: per-model bitstreams vs a configurable lane

Today a lane's reaction structure is fixed at synthesis: which species each reaction reads and
the stoichiometry. Rate constants and initial counts are run-time inputs. A new SBML structure
means a new place and route, about an hour for the full chip.

| | Per-model build | Configurable lane (up to M_max reactions, N_max species, propensity programs) |
|---|---|---|
| New model | resynthesis, about 1 h | upload tables, seconds |
| Rate laws | anything, compiled into the pipeline | what the propensity program can express; the rest on the ARM |
| Lane size | smallest (multistate 13.5 k LUT, 46 DSP) | larger: species selectors per reaction operand, stoichiometry in RAM, sized for M_max |
| Lanes on chip | 14–16 | to be measured; guess 8–10 at M_max = 32, N_max = 16 |

An SBML-driven tool needs the configurable lane, or at least a fallback that runs while a
per-model build compiles. Per-model builds then become a "fast mode" for long studies of one
model.

**Measured 2026-12-15** ([stage2/README.md](../stage2/README.md), configurable lane). All four
builds are from one RTL source and placed and routed at 200 MHz.

| Lane | LUT | DSP | Lanes | Events/s | nJ/event (dynamic, vectorless) |
|---|---:|---:|---:|---:|---:|
| per-model, multistate | 14.5 k | 46 | 13 | 2.6 × 10⁹ | 5.4 |
| configurable 24 × 12 | 25.5 k | 69 | 7 | 1.4 × 10⁹ | 8.9 |
| configurable 32 × 16 | 32.8 k | 85 | 5 | 1.0 × 10⁹ | 11.4 |

Configurability costs about 2× in throughput and energy, about 0.9 k LUT per reaction slot. Even
so, the 32 × 16 configurable array beats the GPU's 25–40 nJ/event. Options:
- configurable only;
- per-model only;
- a few prebuilt configurable sizes, with per-model builds as a fast mode for long studies (my
  suggestion).

**Decided 2026-12-15:** a set of prebuilt configurable sizes (16 × 16, 24 × 16, 32 × 16; 10, 7
and 5 lanes), the planner picking the smallest that fits, with per-model builds as a fast mode.
See stage2/README.md "Size set".

## 9. Suggested order of work

> **Superseded (2026-12-18):** the order of work and its status are now in [work_plan.md](work_plan.md); this section keeps the design reasoning only.


1. **SBML importer to today's model IR** (done 2026-12-15, [compiler/](../compiler)) (mass-action only at first, everything else classified
   and reported). Check: export the existing benchmark models to SBML via BioNetGen or COPASI,
   import them, and require identical compiled tables; run COPASI on the same files for the
   statistics.
2. **Cost the configurable lane** (§8; done 2026-12-15).
3. **Output-grid records** in the lane, and ARM-side reduction: needed for any real use, and
   shared with the time breakpoints.
4. **Planner level 1** (MFK or moment pre-run, on the PC): format sizing and cost estimates. No
   hardware needed.
5. **Propensity programs** for rational laws, and events and breakpoints through the ARM.
6. **Leap mode** (Poisson samplers) plus an exact/leap switch per trajectory, then MLMC. That is
   Design C, now with the automatic selection of §5.
7. **Spatial (RDME)** on Design B.
