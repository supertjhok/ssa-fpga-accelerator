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

## 2. Status by layer (updated 2026-12-18, after W1)

✔ built; ◐ prototype or partial; ✘ not built; – not applicable.

| # | Importer (SBML/.net → IR) | Supervisor | CPU engines | GPU (dm_gpu) | Board lanes / ARM |
|---|---|---|---|---|---|
| R1 | ✔ | ✔ | ✔ all | ✔ | ✔ |
| R2 growth, division | ✔ IR v2: volume laws, division events (binomial), V scales | ✘ (Problem has no volume law) | ◐ hybrid.c has both (exact and hybrid modes, validated); not wired | ✘ | ✘ |
| R3 rational laws | ✔ stack programs | ✘ | ✘ | ✘ | ✘ (propensity programs) |
| R4 time events, forcing | ✔ time events, parameter scales, time-dependent programs | ✘ | ✘ | ✘ | ✘ (pause/resume) |
| R5 state events, rules | ◐ state events, assignment rules (observables); rate rules on species listed unsupported | ✘ | ✘ | ✘ | ✘ |
| R6 space | ◐ compartments | ◐ lattices (split_cpu) | ◐ operator splitting | ✘ | ✘ |
| R7 output grid | ✔ observables (the grid itself is W2) | ✘ (moments at one T) | ✘ | ✘ | ✘ (one record per trajectory) |
| R8 approximations | – | ✔ plan + bias check | ✔ hybrid, tau-leap | ✘ (exact only) | ✘ (exact only) |
| R9 order ≥ 3 | ✔ | ✘ | ✘ | ✘ | ✘ |

Also built: one ensemble across devices with merged moments; learned rates and power; 10G board
path; MFK pre-run; bias check; three board images (lanes ≤ 32 reactions × 16 species).

## 3. Phases

Each phase ends with a check. Effort figures are estimates.

| Phase | Work | Covers | Depends on | Check (pass condition) | Effort |
|---|---|---|---|---|---|
| **W1. Model IR v2 and importer** | IR gains: compartments with volume law V(t) (constant, exponential, linear, piecewise), division (period or V threshold, binomial); rational propensities as polynomial ratios in counts; time events and piecewise-constant parameters; observables. Importer maps SBML compartments, rate laws, time events and rules onto it; anything still unsupported is named, not dropped. | R2–R5, R7 inputs | – | SBML Test Suite stochastic cases for the covered features; COPASI on the same files; existing models compile to identical tables. | 3–4 days |
| **W2. Supervisor v2** | Problem carries the IR v2 fields and an output grid. Results are moments per grid time (and optional histograms). Engines declare capabilities; the planner only uses engines that cover the model. Bias check per grid time. Provenance records which features ran where. | R7, R2–R5 routing | W1 | Existing E-results reproduce at one grid point; a model with an unsupported feature on one engine is routed around it, not failed. | 2–3 days |
| **W3. CPU engines** | hybrid.c (rssa_cpu, hybrid_cpu): wire growth and division, add the output grid, rational propensities, time events. jump_cpu: the same through JumpProcesses (variable-rate jumps, callbacks). tauleap_cpu: grid and rational laws. lane_c stays the board's bit-exact copy (moves with W5). | R2–R5, R7 on CPU | W1, W2 | Growth: Poisson birth–death and the thinning reference (as in study/hybrid.md); division: binomial partition theory; rational laws: SBML Test Suite and closed-form telegraph/Hill cases; grid: time courses match exact references. | 4–5 days |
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

- 2026-12-18: **W1 done** (compiler/ir.py, compiler/sbml_ir.py, compiler/tests/test_ir.py; compiler/README.md
  "Model IR v2"). `ssafpga.Model` carries the IR; `.network` raises `NotPlainModel` for any model
  with growth, division, programs or events, so no engine can run one while ignoring them.
  `Model.with_growth` adds growth and division to a `.net` model. COPASI comparisons of growth and
  rational models move to W3, where they compare simulations.
- 2026-12-18: plan consolidated. R2 found unwired since 2026-12-16 (the study prototype was recorded
  as done); R3 and R4 never started.
