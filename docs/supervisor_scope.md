# Scope: a CPU-side supervisor, and the FPGA changes the new methods need

**Written:** 2026-12-16. **Status:** scoping only. Nothing here is built. Figures marked *measured* come from
[stage0/results/baselines.md](../stage0/results/baselines.md), [stage3/README.md](../stage3/README.md) and
[study/](../study/README.md). Figures marked *estimate* are predictions and should be checked before they drive a
decision. This follows the FDFD_PE rule "check before building".

**Proposal (from the user).** A supervisor on the host CPU that:
- accepts a model;
- analyses its properties;
- farms the work out between the FPGA (programmable logic and the ARM cores), the CPU and the GPU;
- balances user-set preferences for speed, accuracy and energy efficiency.

This note scopes:
1. what the supervisor needs to know and decide (§1–§3);
2. what each method needs from each engine, and which FPGA build changes follow (§4–§5);
3. a staged plan with pass conditions (§6);
4. the decisions left open (§7).

## 1. Why a supervisor: the method dominates the engine

The study measured that, for one model, choosing the method changes cost more than choosing the engine:

| Model | Plan | Time / trajectory | Energy / trajectory | Status |
|---|---|---|---|---|
| Vilar (9 × 16) | FPGA Design A, 10 lanes | 1× (1.99 × 10⁹ events/s) | 4.6 nJ/event (PL rails), about 8–9 nJ whole board | measured / estimate |
| | GPU, direct method | about 1× (2.14 × 10⁹) | 51 nJ/event gross | measured |
| | FPGA + GPU together | about 0.5× | about 30 nJ/event | estimate |
| | CPU, 20 threads | 8× | 339 nJ/event gross | measured |
| BCR (1,122 × 24,388), T = 1 | CPU, exact RSSA | 24.5 ms | about 2.5 J | measured time, energy from the RSSA-CR baseline |
| | **CPU, hybrid θ = 100** | **0.61 ms** | **about 50 mJ** | measured time, estimated power |
| | FPGA Design B, exact (2 lanes) | about 10 ms | about 170 mJ whole board (18 mJ PL rails) | estimate, not built |
| egfr_net (356 × 3,749), T = 10 | CPU, exact RSSA-CR | 17 ms | 1.6 J | measured |
| | CPU, hybrid | 2.2–6× *slower* than exact | – | measured |
| | FPGA Design B, exact | about 1–3 ms | about 17–48 mJ | estimate, not built |
| | GPU, direct method | 560 ms | 46 J | measured |
| Reversible binding, 4³ voxels, about 840 per voxel | CPU, exact | 103 ms | – | measured |
| | CPU, operator splitting k·dt 0.05 | 5.8 ms | – | measured |
| | CPU, tau-leap | 7.2 ms | – | measured |
| | CPU, hybrid | 2,100 ms | – | measured |

How to read the table:
- No engine wins everywhere, and no method wins everywhere.
- On BCR the **CPU running the right method beats the planned FPGA running the exact one** by 16× in time and about 3×
  in whole-board energy.
- On egfr_net the same hybrid loses to exact, and exact Design B is the best plan.
- A supervisor therefore decides *method and engine together*. Choosing an engine for a fixed method leaves most of the
  gain behind.

## 2. The supervisor

### 2.1 Inputs

- **Model:** SBML, BioNetGen `.net`, or the IR from [compiler/sbml_import.py](../compiler/sbml_import.py). Compartments,
  volume growth and division, events, and a lattice description (voxels, D per species) are optional.
- **Question:**
  - end time and output grid;
  - observables;
  - what is wanted: means and variances, distributions, rare-event tails, or whole trajectories;
  - either a trajectory count or a target precision for the wanted statistics.
- **Preferences.** I recommend constraints first, then one trade-off. Three free weights are hard for users to set and
  hard to make reproducible. The recommended form:
  - **accuracy as a constraint**: a maximum relative bias on the requested statistics, or "exact only";
  - then **one speed ↔ energy weight** w ∈ [0, 1];
  - optional hard limits: a deadline and an energy budget.
  - The supervisor reports the speed/energy Pareto set, so the user sees what w bought.
  - This keeps [model_interface.md](model_interface.md) §1 principle 3: accuracy is a setting, not an accident.

### 2.2 Analysis (on the CPU, seconds at most)

| Step | Tool (exists) | What it yields | Cost |
|---|---|---|---|
| Structure | `sbml_import`, `Model.info()` | M, N, reaction orders, rate-law classes, compartments, time dependence, events; which lane image fits | ms |
| Moments | [study/mfk.py](../study/mfk.py), or the ARM port | Events per trajectory (within 0.02% on good models), count bits, CVs, per-reaction rates; the LNA self-check says whether moments alone can answer | ms–s |
| Pilot | [study/netstat.c](../study/netstat.c) with `NWIN` | RSSA acceptance at K = 1 and 16; flux structure: net share and high-copy share | about 1–10 s |
| Hybrid suitability | from the pilot plus θ | Expected slow-event reduction (BCR 2–4% net → hybrid; egfr 38–45% → exact) | – |
| Spatial | voxel counts | Hop share; molecules per voxel-species n̄ → splitting if n̄ ≳ 40, exact otherwise | – |

### 2.3 Plans and their predicted cost

A **plan** is a list of (method, engine, settings, share of the ensemble). The supervisor scores each candidate with
calibrated cost models:
- **Time** = events (or steps, or draws) per trajectory × trajectories ÷ the engine's rate for that method and size,
  plus fixed costs.
- **Energy** = power × time. Gross figures are the honest ones: the board's 16–18 W whole-board idle is part of the
  claim ([design_space.md](design_space.md) §8).
- **Fixed costs** are what the stage-0/3 tables omit:
  - model upload;
  - **image switch** (seconds, to be measured; `rst -system` after the HP0 trap);
  - the GPU kernel build;
  - the record drain, which is ARM-bound at 2.8 M records/s.
- **Accuracy:**
  - Exact methods: sampling error only.
  - Approximations: a bias table from validation runs. The hybrid at EPSC 0.005 / STAB 0.01 is at the noise floor of
    1,000 trajectories on BCR; tau-leap biases variances 3–6%; splitting at k·dt ≤ 0.05.
  - **The plan includes an exact sub-ensemble when an approximation is chosen**, as a bias check (model_interface.md
    §5).
- **Rates** come from a table seeded with the measured figures (§1) and refined online: every run logs events/s and
  joules per engine, method and size.

### 2.4 Farming out

- **By trajectory.** Ensembles are embarrassingly parallel and every engine uses jumped RNG streams. Disjoint stream
  ranges (`first`, as in today's API) let the supervisor split one ensemble across engines and merge the moments or
  histograms exactly.
  - Shares are set so that all engines finish together; minimising makespan weighs each engine by its rate.
  - Shares are dispatched in chunks with work stealing, so a misestimated rate costs one chunk, not the run.
  - Splitting raises energy whenever a slower, hungrier engine joins: the w setting decides.
- **By function:**
  - MFK and planning on the CPU (or the ARM);
  - the exact bias-check sub-ensemble on the FPGA;
  - the bulk approximate ensemble wherever it is cheapest.
- **Within the board:**
  - The ARM keeps everything between initialisation and readout ([design_space.md](design_space.md) §8 decision 4):
    refill, slow path, events, division, reductions.
  - The supervisor talks to the board in jobs, not register writes.
- **Board ownership.** The ZC706 is shared with FDFD_PE. The supervisor must take a lock, check that no other
  hw_server, xsdb or Vitis session is running, and know which image is loaded before it plans an image switch.

### 2.5 What it returns

The results of model_interface.md §6, plus the plan:
- which method ran on which engine, for what share;
- predicted against measured time and energy;
- the bias-check result.

## 3. Engines and what each is good for

| Engine | Methods (now) | Methods (after this scope) | Best for |
|---|---|---|---|
| FPGA PL, Design A lanes | exact direct method, ≤ 32 × 16, 3 images | + output grid and breakpoints, + time-varying volume, + division hand-off (§5 tier 1) | Small networks, any copy numbers, long ensembles; lowest energy |
| FPGA PL, Design B lanes | – | exact RSSA/SRSSA, 10²–10⁴ reactions at high copy numbers | egfr_net class |
| FPGA PL, voxel-slot lanes | – | operator-split RDME (§5 tier 2) | Lattices with n̄ ≳ 40 |
| FPGA ARM | bus programs, DMA drain, power log; MFK (measured: 0.2–200 ms per lane-sized network) | slow path (Design B), events, division, ARM-side reductions, splitting's boundary exchange | Control; small-network moments |
| CPU (20 threads) | exact RSSA, the hybrid, tau-leap, splitting, MFK, Julia baselines; the lane's C copy | supervisor; FSP validator | Large low-copy networks (fceri); BCR-class hybrids; planning |
| GPU (RTX 4060 Ti) | CUDA direct method (stage 0) | splitting (MPD-style, as Lattice Microbes); tau-leap; maybe the hybrid's continuous part | Small networks at speed; lattices at high n̄ |

## 4. What each method needs, engine by engine

| Method | Status | FPGA PL | FPGA ARM | CPU | GPU |
|---|---|---|---|---|---|
| Exact direct method (Design A) | built, on board | – | – | C copy exists | exists |
| Output grid / time course | missing everywhere on the board | **records at grid times (tier 1)** | reduce records | trivial | trivial |
| Breakpoints (SBML time events, dosing) | missing | **pause and resume per slot (tier 1)** | apply changes | trivial | trivial |
| Compartments, fixed volume | compiler done | nothing: more species and reactions | – | done | done |
| Volume growth | study done (hybrid.c) | **per-(compartment, order) scale registers (tier 1)**; exact thinning (tier 2) | update scales per window | done | port |
| Division | study done | breakpoint at the division time (tier 1) | **binomial halving and slot reload** | done | port |
| State-triggered events | missing | flag the condition (tier 1, optional) | apply the event | – | – |
| MFK (moments) | CPU and ARM done | – | done | done | – |
| Exact RSSA/SRSSA (Design B) | software model only | **new lane (tier 2)**; stage-4 plan | slow path | done (netstat) | poor fit |
| HRSSA-style hybrid | CPU prototype, 40× on BCR | Design B slow part + **CLE unit (tier 3)** | too slow for the continuous part (about 6 ms per BCR trajectory) | **done** | candidate for the continuous part |
| Tau-leap / MLMC | CPU only | sampler (tier 2) shared with splitting; leap mode was Design C | – | done | cuTauLeaping-style port |
| Operator-split RDME | CPU (spatial_os.c) | **voxel-slot lane + diffusion stage + binomial sampler (tier 2)** | boundary exchange | done | MPD port |
| Particle diffusion | – | out of scope | – | external tools | external tools |

## 5. FPGA build changes, by tier

Today's images use 76–89% of the LUTs and 86–98% of the slices
([stage3/README.md](../stage3/README.md#images)). **Every new PL unit costs lanes**, so each tier states what it
displaces.

### Tier 0: no RTL

1. The supervisor itself, with the existing engines (§6, phase S0).
2. Multi-compartment models: compiler only (they already compile).
3. MFK on the ARM, wired into the run (exists as a standalone program).
4. A board job protocol: the ARM program accepts "model + plan chunk" jobs from PS DDR and returns reductions. Today's
   bus-program interpreter (`ssarun.c`) is the base.

### Tier 1: small changes to the Design A lane

These fit the current images at a cost of perhaps one lane on the 98%-slice 16 × 16 image. That estimate must be
checked by a build.

1. **Output grid and breakpoints.**
   - Today a slot runs to one lane-wide T_end, then emits one record and refills.
   - Add a per-slot *next stop* time (from a per-lane grid: t₀ + k·Δ, or a small table). Crossing it emits a record
     (slot, k, counts), possibly several for one long waiting time.
   - At a *breakpoint* the slot **pauses** until the ARM resumes it, optionally after changing its counts or the lane's
     constants.
   - Hardware: one more 64-bit comparison per slot issue, a sample index in the record, a PAUSED state, and RESUME and
     SET_SLOT_STOP commands in [ssa_regs.sv](../stage2/rtl/ssa_regs.sv).
   - This one change serves time courses, SBML time events, division, growth windows and, in tier 2, splitting steps.
     It is model_interface.md §9 item 3.
2. **Volume scale registers.**
   - Each reaction's constant is multiplied by a per-(compartment, order) scale, of which there are few. The lane
     already has a constant multiply per reaction; this adds one stage, or folds the scale into the constant at each
     window.
   - The cheap version is piecewise constant: the ARM rewrites the scales at breakpoints every 1% of volume. Its error
     is of order ΔV/V per window.
   - The exact version needs thinning (tier 2).
3. **Division on the ARM.**
   - At the division breakpoint the ARM reads the slot's counts, halves them binomially (exact; popcounts, as in
     hybrid.c), reloads the slot (`LOAD_SLOT`) and resumes it.
   - Cost: N words over the bus per division. That is fine at cell-cycle time scales, and must be measured against the
     drain.
4. **Condition flags (optional).** A comparator per lane on one species (or observable) against a threshold. The slot
   pauses at the crossing for the ARM to apply a state-triggered SBML event.
5. **Reductions on the PL or on core 1** (already in stage 3's "Next"). Grid records multiply the record rate, and the
   ARM drain (2.8 M records/s) becomes the bottleneck for short trajectories.

### Tier 2: new units, with images that trade lanes for them

6. **A binomial/Poisson sampler**, shared by splitting's diffusion, tau-leap/MLMC and exact division in PL.
   - Exact inversion for a mean ≤ about 40 (a sequential search, a few cycles per unit of mean).
   - A normal approximation above that, which needs a Gaussian: a table-based inverse CDF or Box–Muller on the existing
     `−ln` unit.
   - No pipelined FPGA binomial or Poisson sampler has been published (design_space.md §5): this is the novelty, and the
     risk. *Estimate:* 2–5 k LUT and a few DSPs per sampler.
7. **Voxel-slot lane (operator-split RDME).**
   - Under splitting every voxel runs the same small network independently for dt. A Design A lane's 64 slots already
     run 64 copies of one network, so slot = voxel, a 4³ block per lane.
   - It needs tier 1's per-slot stop, and a **diffusion stage** between reaction phases:
     - a pass over slots × diffusing species;
     - per-link probability q = 1 − e^(−k·dt) (the per-link form is required, [study/spatial.md](../study/spatial.md)
       §2 D);
     - leavers drawn by the sampler, split among the up-to-6 neighbours, written back into the slot counts.
   - It also needs a direct port into the lane's count memory, since the register bus is far too slow, and a face
     exchange between lanes (or the ARM) for lattices beyond one lane.
   - Load per step at k·dt = 0.05 (measured on the CPU): about 0.04 reaction events per voxel at n̄ ≈ 8 and about 4 at
     n̄ ≈ 840. The diffusion stage dominates at low n̄, which is exactly where splitting stops paying (n̄ ≲ 40). So the
     image targets high-n̄ lattices.
   - *To size in a C model first*, as stage 1 did.
8. **Design B (RSSA/SRSSA) lane.** Already planned (design_space.md §4; study recommendation 2), with its slow path on
   the ARM. It runs exact lattice ensembles too: a lattice is a large CME, and RSSA needs only 0.002 bound updates per
   hop at high copy numbers. *Next step unchanged:* a bit-accurate C model including the counts-port schedule.
9. **Exact time-varying rates in Design A** by thinning.
   - Add a phantom "null" channel whose propensity is the gap between the window's upper bound and the true total
     (Extrande/tRSSA).
   - The selection already compares against prefix sums, so the null channel is one more entry. f(t) at the event time
     comes from a small interpolation table.

### Tier 3: only if the data ask for it

10. **A CLE unit beside a Design B lane** for the hybrid: about 11 fast reactions for BCR, Gaussian noise, an Euler step
    synchronised with slow candidates (about 2.7 steps per slow event).
    - The CPU hybrid already gives 40× on BCR, and the ARM is too slow for the continuous part.
    - **Build it only if** the supervisor's measured cost tables show the FPGA hybrid beating the CPU hybrid on the user's
      weighting. On the §1 estimates it would need a whole-board energy at or below the CPU's for the same work.

### Image strategy

Today there are three configurable Design A images. Tier 1 changes all three in place. Tier 2 adds images rather than
growing the existing ones:
- **"Design A + sampler"**, with fewer lanes, for leap and MLMC work;
- **"voxel-slot"**;
- **"Design B"**.

The supervisor chooses an image per job and charges the switch time to the plan. Partial reconfiguration (one static
shell, swappable lane regions) would cut that cost. It is worth a measurement once there are more than three images, but
it is not needed to start.

## 6. Plan

| Phase | Work | Pass condition |
|---|---|---|
| **S0. Supervisor on existing engines** (no RTL) | `ssafpga.supervise`: analysis (§2.2), cost tables seeded from stage 0/3 and the study, plan scoring, trajectory splitting with disjoint streams and merge, provenance. Engines: lane C copy (CPU), netstat RSSA, hybrid, tau-leap, spatial_os, MFK (CPU/ARM), CUDA direct method (GPU), board Design A via `run_board`. Energy: RAPL, NVML, UCD (plus a 12 V meter, §7). | On the benchmark set, the chosen plan is never worse than the best single engine for the user's weighting by more than the cost model's error; merged ensembles match single-engine ensembles statistically. |
| **S1. Tier 1 RTL** | Output grid, pause/resume, scale registers, ARM division and events; rebuild the three images; C copy and XSIM kept bit-exact. | Time courses and growth-with-division match hybrid.c's exact mode on the board; the lane count per image is reported. |
| **S2. Design B** (C model, then RTL) | As planned, with ARM slow path. | egfr_net class at the predicted 0.9–2.5 × 10⁹ events/s, ±50%. |
| **S3. Sampler + voxel-slot image** (C model first) | Tier 2 items 6–7. | 4³ lattice accurate against exact (spatial_bench harness) and faster per joule than the CPU and GPU splitting. |
| **S4. GPU ports** | Splitting (MPD-style) and tau-leap in CUDA, so the supervisor has a real GPU alternative for lattices and leaping. | Beats the CPU on the same harness. |
| **S5. Tier 3** | CLE unit, only if S0's tables say so. | – |

S0 comes first because it turns every later hardware decision into a measured comparison against the plans the
supervisor would otherwise choose. S1 is the smallest RTL with the widest reach: time courses alone are needed by every
real user.

## 7. Open decisions

1. **The preference interface:** constraints + one weight (recommended, §2.1), or three free weights.
2. **Concurrent splitting of one ensemble across engines** (fastest, more energy), or one engine per job (simplest,
   least energy). The recommendation is to allow both, with w choosing.
3. **A whole-board power meter on the 12 V input.**
   - The supervisor's energy decisions are only as good as its energy figures.
   - Today the board's PS side is unmeasured, and the PC's figures carry ±10 W of background drift.
   - Without the meter, the FPGA-vs-CPU energy comparisons above stay estimates.
4. **Board sharing with FDFD_PE.** A lock file or service that both projects respect, so the supervisor never takes the
   board mid-run or reprograms it under the other project.
5. **Scope of "accuracy".** Moments only, or distributions too. Distributions need a validator: FSP on the host for
   small models (approximation_methods.md §3 item 4), or the exact sub-ensemble.
