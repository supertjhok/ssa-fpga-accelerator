# Work plan (single source, 2026-12-18)

This is the one plan for the system. It replaces the order-of-work lists in
[model_interface.md](model_interface.md) §9, [supervisor_scope.md](supervisor_scope.md) §6 and
[project_plan.md](project_plan.md). Those documents keep the *design* (what each feature needs and
why); this file holds *what is built, what is next and in what order*. Update the status column here,
and nowhere else, when work lands.

**Rule.** A feature counts as built when it runs **through the supervisor** on at least one engine and
passes its check. A prototype under `study/` is not built.

## 1. Required model scope

Fixed by the user. Nothing in this list is optional, and every status review lists all of it.

| # | Feature | Required since |
|---|---|---|
| R1 | Mass action, order ≤ 2 | start |
| R2 | Compartment volumes changing with time (growth), and division | 2026-12-16 |
| R3 | Nonlinear rate laws: rational (Michaelis–Menten, Hill with integer n), then general expressions | 2026-12-15 |
| R4 | Time dependence: piecewise-constant changes and time events (dosing), then continuous forcing | 2026-12-15 |
| R5 | State-triggered events (thresholds), assignment rules | 2026-12-15 (follows from R3/R4: SBML) |
| R6 | Space: several compartments, then diffusion on a lattice | 2026-12-16 |
| R7 | Results as time courses on an output grid (moments per grid time; histograms) | 2026-12-15 (model_interface §6) |
| R8 | Approximate methods chosen automatically under an accuracy limit, checked against exact runs | 2026-12-15 |
| R9 | Mass action of order 3 and up | model_interface §4 |

## 2. Status by layer (updated 2026-12-18, after W3 core)

✔ built; ◐ prototype or partial; ✘ not built; – not applicable.

CPU engines: **rssa/hybrid** = study/hybrid.c (rssa_cpu exact, hybrid_cpu approximate), which reads the
model IR since W3; **jump** = jump_cpu (JumpProcesses); **tau** = tauleap_cpu; **ref** = ir_ref (Python, the
reference and last resort).

| # | Importer (SBML/.net → IR) | Supervisor | CPU engines | GPU (dm_gpu) | Board lanes / ARM |
|---|---|---|---|---|---|
| R1 | ✔ | ✔ | ✔ all | ✔ | ✔ |
| R2 growth, division | ✔ IR v2: volume laws, division events (binomial or kept species), V scales | ✔ routed by capability | rssa/hybrid ✔ exponential and linear volume, division with kept (replicated) species; ref ✔; jump ✘; tau ✘ | ✘ | ✘ |
| R3 rational laws | ✔ stack programs | ✔ routed | rssa/hybrid ✔ (exact bounds by interval arithmetic, also for laws that read a growing volume); ref ✔; jump ✘; tau ✘ | ✘ | ✘ (propensity programs) |
| R4 time events, forcing | ✔ time events, parameter scales, time-dependent programs | ✔ routed | rssa/hybrid ✔ time events and continuous forcing (time windows ≤ T/100); ref ✔; jump ✘; tau ✘ | ✘ | ✘ (pause/resume) |
| R5 state events, rules | ◐ state events, assignment rules (observables); rate rules ✘ (species, and parameters used as clocks: SBML suite cases 40–100); random draws in event assignments (SBML distrib) ✘ | ✔ routed | rssa/hybrid ✔ state events (checked after every event and window end), observables; ref ✔; jump ✘; tau ✘ | ✘ | ✘ |
| R6 space | ◐ compartments | ◐ lattices (split_cpu) | ◐ operator splitting | ✘ | ✘ |
| R7 output grid | ✔ observables | ✔ moments per grid time, bias check per grid time | rssa/hybrid ✔, jump ✔ (saveat), ref ✔; tau ✘; lane_c ✘ (moves with W5) | ✘ | ✘ (one record per trajectory) |
| R8 approximations | – | ✔ plan + bias check | ✔ hybrid (now with every IR feature), tau-leap (plain models only) | ✘ (exact only) | ✘ (exact only) |
| R9 order ≥ 3 | ✔ | ✔ routed | rssa/hybrid ✔ any order; jump ✔; ref ✔; tau refuses (C(x, k) for k ≤ 2) | ✔ (≤ 2 distinct reactants) | ✘ |

Also built: one ensemble across devices with merged moments; learned rates and power; 10G board
path; MFK pre-run; bias check; three board images (lanes ≤ 32 reactions × 16 species).

## 3. Phases

Each phase ends with a check. Effort figures are estimates.

| Phase | Work | Covers | Depends on | Check (pass condition) | Effort |
|---|---|---|---|---|---|
| **W1. Model IR v2 and importer** | IR gains: compartments with volume law V(t) (constant, exponential, linear, piecewise), division (period or V threshold, binomial); rational propensities as polynomial ratios in counts; time events and piecewise-constant parameters; observables. Importer maps SBML compartments, rate laws, time events and rules onto it; anything still unsupported is named, not dropped. | R2–R5, R7 inputs | – | SBML Test Suite stochastic cases for the covered features; COPASI on the same files; existing models compile to identical tables. | 3–4 days |
| **W2. Supervisor v2** | Problem carries the IR v2 fields and an output grid. Results are moments per grid time (and optional histograms). Engines declare capabilities; the planner only uses engines that cover the model. Bias check per grid time. Provenance records which features ran where. | R7, R2–R5 routing | W1 | Existing E-results reproduce at one grid point; a model with an unsupported feature on one engine is routed around it, not failed. | 2–3 days |
| **W3. CPU engines** | hybrid.c (rssa_cpu, hybrid_cpu): wire growth and division, add the output grid, rational propensities, time events. jump_cpu: the same through JumpProcesses (variable-rate jumps, callbacks). tauleap_cpu: grid and rational laws. lane_c stays the board's bit-exact copy (moves with W5). Found in W2: C(x, k) for k ≥ 3 in hybrid.c, tauleap.c, spatial_os.c; per-species partition rules at division (replicated genes); continuous forcing (time-dependent laws) and programs that read a varying volume, in ir_ref first (bounds over a window), then here. Each fast engine is checked against ir_ref. **Done 2026-12-18 for hybrid.c and ir_ref (see log); open: jump_cpu on the IR, tauleap_cpu, SBML distrib and parameter rate rules.** | R2–R5, R7 on CPU | W1, W2 | Growth: Poisson birth–death and the thinning reference (as in study/hybrid.md); division: binomial partition theory; rational laws: SBML Test Suite and closed-form telegraph/Hill cases; grid: time courses match exact references. | 4–5 days |
| **W4. GPU engine** | dm_gpu: output grid, rational propensities, growth (exact thinning or windowed), division, time events. | R2–R4, R7 on GPU | W3 (its checks are the reference) | Same checks as W3 against rssa_cpu; rate within 2× of today's on mass-action models. | 4–6 days |
| **W5. Board tier 1** (supervisor_scope §5 tier 1) | Output-grid records; per-slot pause/resume for breakpoints; per-(compartment, order) volume scale registers; division and events on the ARM; propensity programs for rational laws (cost measured first, model_interface §8). lane_c and XSIM kept bit-exact. Rebuild the three images. | R2–R4, R7 on the board | W3 | Time courses and growth-with-division match hybrid.c's exact mode; bit-exact against lane_c; lane count per image reported. | 2–3 weeks |
| **W6. Approximations on GPU/board** | Tau-leap and splitting on the GPU (supervisor_scope S4); binomial/Poisson sampler and voxel-slot image on the board (S3). | R6, R8 off the CPU | W4, W5 | Beats the CPU on the same harness at the same accuracy. | later |
| **W7. Larger networks on the board** | Design B (RSSA/SRSSA lanes, supervisor_scope S2); order ≥ 3 count products. | R9; networks > 32 reactions | W5 | egfr_net class at the predicted rate ± 50 %. | later |
| **W8. User interface** | CLI as in model_interface §7; CSV/HDF5 results; SED-ML/OMEX. | usability | W2 | Round trip with COPASI on the test models. | 3–4 days, any time after W2 |

Order: W1 → W2 → W3 together (about two weeks), then W4 and W5 in parallel (W5 is the long pole),
W8 alongside. W6 and W7 follow.

## 4. Measurements that depend on the phases

| Measurement | On today's images | After W5 (new images) |
|---|---|---|
| E1 whole-board power (current clamp, 2026-12-18) | run now | rerun: the images change |
| E8 resources per lane, normalisation | done | rerun (tier 1 adds logic per lane) |
| E3/E4/E7 planner accuracy and regret | rerun after E1 | rerun on the new images |
| E2 external baselines | done | unchanged (CPU/GPU tools) |

**Decision for the user:** whether the paper reports today's images (and the scope rows marked ✔
above) or waits for W5. The showcase example in either case needs W1–W3 (growth and division run
through the supervisor).

## 5. Log

- 2026-12-18: **W3 core done; W3 not finished** (open items below). study/hybrid.c reads the model IR
  (`ssair 1`, compiler/ir.py `to_text`): compartments with constant, exponential or linear volume, division
  with binomial or kept (replicated) species, mass action of any order with volume and parameter scales,
  rate laws as stack programs whose RSSA bounds come from interval arithmetic over the species' intervals
  and the window's volume and time ranges (exact for rational laws, continuous forcing and laws that read a
  growing volume), time and state events, observables and an output grid. rssa_cpu and hybrid_cpu use it
  for every model that is not plain at one time; plain models keep the old format and are unchanged (same
  event counts; moments equal to 1e-15, as from run to run). ir_ref gained the same interval bounds
  (time-dependent laws, laws reading a growing volume) and kept species. jump_cpu records an output grid
  (saveat). tauleap.c and spatial_os.c refuse stoichiometry > 2 instead of computing it wrongly.
  Checks: study/w3_check.py (each feature on rssa_cpu and hybrid_cpu against the CME, Poisson closed
  forms or ir_ref; 28/28 pass, 14 cases x 2 engines, incl. Vilar with growth, division and kept genes against ir_ref, and a large-count case that runs the hybrid's CLE part; results in study/w3_check.jsonl); through the supervisor, a growing, dividing Hill model is routed to rssa_cpu (exact) or hybrid_cpu with an exact check, whose per-time bias check measured 0.047/0.070/0.062 SD on the mean at t = 2/6/10 (PASS at 0.1); study/w3_suite.py: the SBML Test Suite stochastic
  cases 1–39 on rssa_cpu on their whole published grids (50 times, one ensemble each, n = 10,000): 39/39
  pass, incl. time events (28, 29, 32), a state event (33), negative-terms laws (34–36) and an observable
  (19). The suite's own variance test (normal theory) fails case 3 near extinction (as the stored E6b run
  did on the old path); the decision uses the fourth-moment standard error, reported beside it. jump_cpu's
  grid matches the CME (DSMTS 001, 003: max |Z| 1.3, |Y| 2.3). Found: the hybrid's Euler–Maruyama error
  with growth is about 0.06 SD on the mean at its default steps (0.01–0.04 at constant volume), shrinking
  with the step; the supervisor's bias prior for hybrid_cpu (0.03) is optimistic for growing models (the
  bias check measures it on every run). **Open in W3:** jump_cpu on the IR (VariableRateJumps with bounds,
  callbacks for division and events); tauleap_cpu grid and programs; SBML suite cases 40–100 need
  parameter rate rules (clocks) and random draws in event assignments (SBML distrib), both new IR features;
  COPASI comparisons not run (COPASI is not installed: the suite's published results served instead).

- 2026-12-18: **W2 done.** `engines.Problem` carries the IR (`ir`, `features`, `plain`, `values`) and
  an output grid `times` (default (T,)); every engine declares `supports` (IR feature names) and
  `grid`, and `capable()` is checked before `eligible()`, so excluded engines are listed with the
  reason ("does not run division, volume_exponential", "records only the final time"). New engine
  ir_ref (`ssafpga/ir_engine.py`): exact direct method with Lewis–Shedler thinning in windows of
  ≤ 1 % volume change, binomial division, time and state events, observables, the grid; it runs
  only when no faster exact engine covers the model. Results are moments at every grid time
  (`Result.times`, `Result.at(t)`); the bias check reports the worst bias per grid time;
  `Result.provenance` (and the run log) record which engine ran which share with which features.
  Checks: E6 (DSMTS) re-run through the v2 layer at its seeds reproduces the stored means
  (lane_c, rssa_cpu, dm_gpu: identical, ≤ 1.4e-14); ir_ref passes DSMTS Z/Y at 10, 25 and 50 from
  one grid ensemble on all four models; ir_ref matches Poisson theory with growth and with
  division, and the independent hybrid.c prototype on diluted dimerisation (mean |z| ≤ 1,
  variance ratio 0.98–1.02); Vilar with growth + division is routed to ir_ref, not failed
  (tests/test_supervise_v2.py, 13 tests). Found: hybrid.c, tauleap.c and spatial_os.c compute
  C(x, k) only for k ≤ 2, so an order-3 model on rssa_cpu was silently wrong before; no stored
  result was affected (every E-run model has order ≤ 2); capabilities now route order 3 to
  jump_cpu, dm_gpu or ir_ref, and the C fix is part of W3. Open: Division partitions every species
  of the compartment, genes included (a single-copy gene is lost with probability 1/2): W3 adds
  per-species partition rules (replicated, binomial).

- 2026-12-18: **W1 done** (compiler/ir.py, compiler/sbml_ir.py, compiler/tests/test_ir.py; compiler/README.md
  "Model IR v2"). `ssafpga.Model` carries the IR; `.network` raises `NotPlainModel` for any model
  with growth, division, programs or events, so no engine can run one while ignoring them.
  `Model.with_growth` adds growth and division to a `.net` model. COPASI comparisons of growth and
  rational models move to W3, where they compare simulations.
- 2026-12-18: plan consolidated. R2 found unwired since 2026-12-16 (the study prototype was recorded
  as done); R3 and R4 never started.
