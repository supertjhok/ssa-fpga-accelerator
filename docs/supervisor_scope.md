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
| Tau-leap / MLMC | CPU and GPU (W6) | sampler (tier 2) shared with splitting; leap mode was Design C | – | done | done (tauleap_gpu: hybrid.c mode 2 in CUDA, 1.3–2.2× the CPU) |
| Operator-split RDME | CPU and GPU on IR lattices (W6); board C model | **voxel-slot lane + diffusion stage + binomial sampler (tier 2)**: C model sized (W6) | boundary exchange | done (hybrid.c mode 3) | done (split_gpu: voxel-parallel, 2.7–6× the CPU) |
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
   - **Carried over the board's 10G Ethernet, not JTAG.** The SFP+ cage is wired to the PL transceivers, so the link
     exists only in images that contain a MAC and UDP stack. The stage-3 SSA images do not: they were brought up with
     the ARM runner driven by xsdb over JTAG.
   - That leaves out FDFD_PE's 10GbE shell, measured at 794 MB/s reads and 421 MB/s writes, which docs/design_space.md
     planned the lanes to sit behind. Putting it in needs RTL, so this item belongs to S1 (§6) despite its tier.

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
   - *To size in a C model first*, as stage 1 did. **Done (W6, 2026-12-18):** [study/voxel_lane.c](../study/voxel_lane.c)
     with [voxel_lane_check.py](../study/voxel_lane_check.py), on the 4³ binding harness (10³ and 10⁵ copies,
     k·dt = 0.05), against exact RSSA on the same lattice and against spatial_os.c:
     - Sampler (per draw): n ≤ 16 by inversion of one 32-bit uniform against a CDF table the ARM writes per species
       and step (one cycle; Bernoulli trials instead cost n cycles); mean ≤ 10 by geometric skips on the `−ln` unit
       (k + 1 cycles); above, round(μ + zσ) with z from a 1,025-entry inverse-normal table at the bin edges with
       linear interpolation (one cycle). Probabilities in 24-bit fixed point. Accurate at every setting tried:
       two-sample z rms 0.92–1.04 against exact (spatial_os.c itself: 0.93–1.00), variance error 1.3 % (10³) and
       3.3 % (10⁵), the splitting's own. A first version put the table entries at bin centres: z was biased by
       +0.003, and the sequential splits turned that into a drift towards each voxel's first neighbour (z rms 1.58
       against spatial_os.c); the check found it.
     - Cycles per trajectory (T = 1, 640 half steps), one lane at 200 MHz: reactions 53 k (10³) and 227 k (10⁵);
       diffusion with Bernoulli trials and one sampler 1.66 M (10³), with CDF tables 455 k; at 10⁵ geometric skips up
       to a mean of 40 cost 11 M, to 10 then normal 2.0 M, with tables 1.07 M. With tables and 4 samplers:
       **1.50 ms (10³) and 2.94 ms (10⁵) per trajectory per lane**; the floor is the count memory (read and write
       every voxel-species twice per step: 246 k cycles), so 8 samplers add little (2.41 ms at 10⁵).
     - Against the GPU (split_gpu, 0.39 and 0.74 ms per trajectory) an image needs 4 such lanes to tie and 8 to win
       by 2×; against the CPU (split_cpu, 20 threads: 1.06 and 4.4 ms) one or two lanes.
   - **Built and measured (W6, 2026-12-19; voxel_lane.md §4–6):** 4 voxel lanes in one 200 MHz image, bit-exact on
     the board, with growth and division (R2), ensembles looped by the ARM, and a route in the supervisor
     (engines.BoardVx).
     - On the harness, after the kept-RNG reload: 0.40 / 0.78 ms per trajectory at split_cpu's accuracy, against
       split_gpu's 0.41 / 0.76 ms and split_cpu's 1.21 / 5.00 ms (same run).
     - Energy: 3.3 / 6.5 mJ per trajectory on the PL rails, gross, against the GPU's 28 / 53 mJ.
     - **Diffusion unit in RTL (W6, 2026-12-18; [voxel_lane.md](voxel_lane.md)).** The sampler was respecified in
       integers ([stage1/ssa_model/diffuse.py](../stage1/ssa_model/diffuse.py)): chunked alias draws below max(17, 10/p),
       else the table normal; one xoroshiro128** stream per (voxel, species). At ensemble scale it matches exact
       as well as spatial_os.c does (z rms 0.90 / 0.95).
       [stage2/rtl/diffuse_unit.sv](../stage2/rtl/diffuse_unit.sv) is XSIM bit-exact against it on 5 lattices at
       S = 2, 4 and 8. Out of context at S = 4: 200 MHz, 14.1 k LUTs, 84 BRAM tiles (alias tables, one copy per
       sampler; halvable), 40 DSPs. With the cycle model calibrated to XSIM: 1.43 ms (10³) and 2.98 ms (10⁵) per
       trajectory per lane.
     - **Joined to lane_a (W6, 2026-12-18; voxel_lane.md §4).** stage2/rtl/voxel_lane.sv:
       - timeline pauses at every step boundary feed the unit;
       - all slots paused → 1 or 2 half steps → a bulk RESUME, with no ARM in the loop.
       XSIM bit-exact against stage1/ssa_model/voxel.py, including the full harness. **1.17 ms (10³) and
       2.49 ms (10⁵) per trajectory per lane** at 200 MHz with 256 steps. At the GPU harness's 320 steps
       that is 1.46 and 3.11 ms, so 4 lanes tie split_gpu (0.39 / 0.74 ms).
     - **On the board (W6, 2026-12-19; voxel_lane.md §4.1–4.2, stage3/README.md).** Image img_vx4x16x16: 4
       voxel lanes, 200 MHz, 39.4 k LUTs and 78.5 BRAM tiles per lane (74 % of the LUTs in all). Loaded over
       the register bus and recorded through the DMA, all 4 lanes are bit-exact against voxel.py. Two Vivado
       mis-syntheses were found on the board and fixed: a table read folded away and a misaligned DSP cascade.
       Each now has a guard.
     - **Growing and dividing lattices (R2) on the board (2026-12-19; voxel_lane.md §5).**
       - Growth: ssafpga/lane_vx.py places the diffusion barriers at equal steps of τ = ∫(V/V0)^(−2/D) dt, so the
         hop tables stay fixed. No RTL change.
       - Division: a barrier of its own kind, the unit's thin pass (BIN(n, 1/2) per voxel and divided species).
       - Both are bit-exact on the board. Accuracy against exact RSSA equals split_cpu's.
       - Next: ensembles on the board, and accuracy and energy against split_cpu and split_gpu on the 4³
         harness (the S3 exit test).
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

> **Superseded (2026-12-18):** the order of work and its status are now in [work_plan.md](work_plan.md); this section keeps the design reasoning only.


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

## 7. Decisions (2026-12-16)

1. **Preferences:** an accuracy limit plus one speed ↔ energy weight (§2.1), with optional deadline and energy
   budget.
   - Accuracy is in standardized units, the same for every model: the mean's bias in standard deviations, the
     variance's relative bias, and skewness and excess kurtosis as absolute biases. 0 means exact methods only.
   - The precision target (the standard error wanted) is in the same units. That sizes n without a model-specific
     scale: for kurtosis, n ≈ 24 / precision².
2. **One ensemble may run on several engines at once.** The weight decides when that is worth its extra energy.
3. **Whole-board DC input metering.**
   - The ZC706's UCD90120A power controller watches five PL-side rails (VCCINT, VCCAUX, VCC1V5_PL, VADJ, VCC3V3).
     It has no sense on the 12 V input, and none on the PS supplies, the transceiver supplies, regulator losses or
     the fan (FDFD_PE `boards/zc706/docs/board_power_measured.md`).
   - A meter has to sit in the 12 V supply cable, outside the board. Two ways to read it:
     - (a) a logging inline DC power meter with a USB or serial interface, read by the PC;
     - (b) a current/voltage monitor IC (INA228 class: shunt plus I²C, rated well above 12 V) spliced into the cable,
       read by the PC through a USB–I²C adapter.
   - Both are read on the host, which is where the supervisor needs the number. Reading through the ZC706's own I²C
     would mean wiring to a PMOD header and adding PL logic, for no benefit.
   - The [USB GPP-3323](python_api.md#measuring-zc706-input-energy) now measures whole-board DC input
     on CH1 when requested. Without a meter the report labels the board estimate as predicted.
     Planning still uses the power model. A gross CH1 reading cannot establish marginal power by itself.
4. **Board sharing:** the board is reprogrammed between the FDFD_PE and SSA projects. So the supervisor does not
   assume what is loaded:
   - before using the board, it refuses if any JTAG tool (hw_server, xsdb, Vitis) is already running, since another
     project may be mid-run;
   - the first board chunk of a session programs the image for the model's lane size. That load is part of the
     board's fixed cost in the plan.
5. **Accuracy covers the first four moments:** mean, variance, skewness and excess kurtosis (`order`, default 4).
   Distributions (histograms, quantiles) are out of scope for now.

## 8. Phase S0 as built (2026-12-16)

`ssafpga.supervise` (Python API) and `ssafpga supervise` (command line). Results are measured in §8.3.

### 8.1 Moments merged across engines

- Every engine now prints the central sums n, mean, M2, M3, M4 per species when `SSA_MOMENTS` is set
  ([include/ssa_moments.h](../include/ssa_moments.h)). They are accumulated online and merged exactly with Pébay's
  formulas, so a split ensemble needs no trajectories kept.
  - Engines covered: the lane C copy, the study engines (RSSA, hybrid, tau-leap, operator splitting), the CUDA
    kernel, and the board (from its records).
- With `SSA_MOMENT_BATCHES` = B (the supervisor uses 32), each engine also reports B batches (trajectory k goes to
  batch k mod B).
- Standard errors of all four statistics come from a weighted delete-a-group jackknife over the batches
  ([ssafpga/moments.py](../ssafpga/moments.py)). So they do not depend on how the work was chunked, and they need no
  higher moments.
- Checked: over 400 ensembles of 20,000 gamma samples (20 groups), the jackknife's RMS standard error is within 1.5%
  of the empirical spread for the mean, variance, skewness and excess kurtosis.
- With only 8–10 groups, the jackknife's own error made exact-vs-exact comparisons reach |z| ≈ 4. That is why every
  chunk now reports 32 batches.

### 8.2 Engines, analysis, plans, dispatch

- **Engines** ([ssafpga/engines.py](../ssafpga/engines.py)):

  | Engine | Method | Notes |
  |---|---|---|
  | lane_c | lane C copy | |
  | rssa_cpu | RSSA (hybrid.c with θ = 0, not the instrumented netstat.c) | |
  | hybrid_cpu | HRSSA-style hybrid, θ 100 | approximate |
  | tauleap_cpu | tau-leap, ε 0.03: tauleap.c for plain models, hybrid.c mode 2 on the model IR otherwise (W3) | approximate |
  | split_cpu | operator splitting, k·dt 0.05 | approximate; lattices only |
  | dm_gpu | CUDA direct method: exact 64-bit integer sums for plain models at one time (stage0/cuda/ssa_dm.cu, `-DFIXED`; float32 before 2026-12-24, which was wrong on EGFR); the model IR v2 in double precision with exact thinning otherwise (stage0/cuda/ssa_ir.cu, W4) | |
  | board | Design A via `run_board.py --no-check` | |
  | jump_cpu | JumpProcesses.jl: SortingDirect up to 100 reactions, RSSACR above (added 2026-12-16); on the model IR (W3): Coevolve with bounded variable-rate jumps ([ssafpga/jump_ir.jl](../ssafpga/jump_ir.jl)) | a persistent Julia worker ([ssafpga/jump_server.jl](../ssafpga/jump_server.jl)) started once per session; loading and compiling (25–80 s) happen in `prepare`, outside the pilot |
  | ir_ref | direct method + exact thinning on the model IR v2 (added 2026-12-18, W2) | the reference and last resort: runs growth, division, rational laws, events and output grids; used only when no faster exact engine covers the model ([work_plan.md](work_plan.md) W2) |

  Since W2 (2026-12-18) every engine declares the model features it runs and whether it records an
  output grid; the planner uses only engines that cover the model and lists the others with the reason.

  - `--no-check` is new. It skips the C-copy comparison for production runs and writes the decoded trajectories.
  - Streams: lane_c and the board draw disjoint xoroshiro stream ranges of one seed, from a shared counter. The other
    engines get a derived seed per chunk.
- **Analysis:**
  - eligibility per engine, with the reason when an engine is excluded;
  - MFK for events per trajectory (models up to 400 species);
  - a time-budgeted pilot per eligible CPU engine;
  - GPU and board rates from the stage-0/3 tables, scaled by events per trajectory. The board is capped at the drain
    rate of 2.8 M records/s.
  - A measured rate in the log (`logs/supervisor_runs.jsonl`) replaces the pilot or table for the same model and T.
- **Plans:**
  - every non-empty set of exact engines, at most one per device;
  - every approximate engine whose bias (prior, or the logged upper bound from earlier bias checks) is within the
    accuracy limit on every requested moment. It runs alone, followed by an exact bias-check run, or together with
    exact GPU or board engines, whose trajectories are then the check.
  - Time: shares that make all engines finish together, with per-call fixed costs.
  - Energy: busy power × busy time, plus idle power in the "gross" basis.
  - Score: (1 − w) ln(T/T_best) + w ln(E/E_best) over the plans that meet the deadline and the energy budget.
- **Dispatch:** one thread per engine pulls chunks from a shared pool:
  - chunk size about max(2 s, 5 × fixed cost) of work, with GPU chunks at least 16,384 trajectories and board chunks
    at least one load of every slot;
  - a tail rule that keeps a slow engine from finishing last;
  - a failed engine's chunk goes back to the pool.
- **Bias check:**
  - per species and statistic: the standardized difference between approximate and exact trajectories, and its z
    against a Student-t threshold, Bonferroni-corrected over the tests;
  - it fails only where a difference is both significant and above the accuracy limit;
  - on failure the approximate trajectories are dropped and replaced by exact ones, unless `--no-fallback` is given;
  - the logged upper bound (difference + 2 SE) becomes that engine's bias for this model next time.
- **Energy, measured during the run:**
  - CPU package (RAPL) and GPU board (NVML), gross and net of an idle baseline taken just before the run;
  - Board energy is predicted by default. Use `--board-meter auto` for gross CH1 energy during production.

### 8.3 Measured (2026-12-16)

**Exact engines agree.** multistate, T = 20, 800,000 trajectories each: RSSA, the CUDA kernel in float32 and in
float64 all agree, with max |z| ≤ 2.1 over 9 species × 4 statistics and none over 3. With 200,000 each, RSSA and the
lane C copy agree too.

**Runs** (CPU 20 threads, RTX 4060 Ti, ZC706 image 10×16×16):

| Model, T | Asked | Plan chosen | Predicted | Measured | Notes |
|---|---|---|---|---|---|
| multistate, 20 | exact, n = 10⁵, w 0.5 | dm_gpu | 2.4 s, 177 J | 2.0 s; GPU 118 J net, CPU 4 J net | one chunk, 32 jackknife batches |
| BCR (24,388 × 1,122), 1 | accuracy 0.1, n = 2·10⁴, w 0.5 | hybrid_cpu, then a 1,000-trajectory exact check on rssa_cpu | 28 s, 1.7 kJ | 31.7 s; CPU 2.6 kJ net | check PASS on 20 testable species (99 too rare to test); worst bias: mean 0.08 SD, variance 0.11, skewness 0.10 |
| BCR, 1 | exact, n = 2·10⁴ | rssa_cpu | 316 s, 19 kJ | 342 s; CPU 23.6 kJ net | the alternative the hybrid plan beat by 11× in time and about 9× in energy |
| vilar, 50 | exact, n = 10⁵, board only | board | 23 s (old table) | 115 s | led to the overhead measurement below |
| A + B ⇌ C on 4³ voxels, 10⁵ copies (992 × 192 expanded), 1 | accuracy 0.1, n = 2,000, w 0.5 | split_cpu, then a 1,000-trajectory exact check on rssa_cpu ([study/supervise_spatial.py](../study/supervise_spatial.py)) | 98 s, 5.9 kJ | 120 s; CPU 8.9 kJ net | check PASS on all 192 species; worst mean bias 0.12 SD = the check's detection floor; the hybrid was excluded (its pilot could not finish one trajectory per thread in 3 s) |

**Board overheads in S0.** Three calls of `run_board.py --no-check` (Vilar, T = 50, 10 lanes):

| Trajectories | Image loaded first | Wall | PL run (between the marks) |
|---|---|---|---|
| 100,000 | yes | 135 s | 7.27 s |
| 100,000 | no | 66.5 s | 7.27 s |
| 20,000 | no | 52.7 s | 1.48 s |

- The PL runs at the table's 1.99 × 10⁹ events/s.
- Everything else is the **JTAG bring-up path** these images were built with: about 48 s per call, plus about 0.106 ms
  per record of readback, plus about 69 s to load the image.
  - This is not a property of the board. The ZC706's 10G SFP+ link is connected to the PC but absent from the SSA
    bitstreams, so control and readback fall back to xsdb.
  - S0 should have flagged that, not just calibrated it.
  - The cost model uses these figures only until the 10G path (§8.4 item 1) replaces them.
- With them, at w = 0.5 the GPU wins Vilar ensembles up to about 10⁶ trajectories. The board enters at 10⁶ with w = 1
  (2.7 kJ against the GPU's 5.1 kJ), and at 10⁷ with w = 0.5 (GPU + board).
- This was the measured case for tier 0 item 4 and tier 1 item 5 (§5):
  - jobs and results over the 10G link (FDFD_PE's UDP shell in the SSA image), so xsdb is used only to load images;
  - moments reduced on the ARM, so a job returns 32 × 5 × N numbers instead of every record.
- **Done the same day (§8.5):** the board's per-call cost fell from about 48 s to 22–24 ms.

**Lessons built in:**
- **Rare species.** A species that is non-zero in a handful of trajectories has no usable jackknife error. The first
  BCR bias check "failed" on such species: 6× relative variance on a species with mean 0.005. A species is now tested
  only when ≥ 75% of the batches on both sides vary, and the rest are reported as untested.
  - Skewness and kurtosis accuracy is absolute while the value is O(1) and relative beyond, because rare species have
    kurtoses in the thousands.
  - n is sized from the 90th-percentile kurtosis, capped at 20, and the report says what share of species missed the
    precision.
- **Learning from checks.** A bias check that is merely underpowered no longer excludes a method next time. Only
  biases that are significant at the Bonferroni-t threshold raise the method's bias above its prior.
- **Exact fallback.** It runs only when it costs at most 5× the plan. Otherwise the approximate result is kept, with
  the failed statistics named.
- **The exact CPU engine** is `hybrid.c` with θ = 0. `netstat.c`'s per-event instrumentation made BCR trajectories
  several hundred times slower.
- **Pilots** have a hard timeout.
- **Regrouping.** Batches are merged into about 32 groups of similar size before the jackknife and the bias check.
  A slow engine's 2 s chunk can hold one trajectory per batch, and the first lattice check then saw "no variation"
  in any species.
- **Planning the check.** An approximate plan must deliver n_check exact trajectories. Exact engines running
  alongside count toward them, and any shortfall is planned and run after. The first lattice plan counted about 30
  GPU trajectories as a check.

### 8.4 Next

1. **Bias-check power.** The check sizes n_check for the mean. Kurtosis biases near the limit need about 24× more
   exact trajectories; the report states what was resolvable.
2. **The GPU's per-call cost** (0.75 s for Vilar) comes from its first runs' log; a model's first
   multi-device run uses the 0.6 s default.

### 8.5 The 10G board path (2026-12-16)

The SSA images now carry the board's SFP+ link (FDFD_PE's PHY and the verilog-ethernet UDP
stack) and a 256 KiB mailbox. An ARM job server folds every record into per-batch moments on the
board (Pébay's update, 32 batches) and counts records per slot. Details and measurements:
[stage3/README.md](../stage3/README.md), "10G images".

- **Exact:** a lane's record set is deterministic given the per-slot counts the board reports. The
  merged moments matched the C copy's records to 3 × 10⁻¹¹ relative or better, on all three lane sizes (16×16, 24×16, 32×16).
- **Per call:** 50 ms from the PC (program build and upload, polling, results), against about 48 s
  over JTAG. Bring-up (image and job server over JTAG) costs about 100 s, once per board session.
- **A job's lane time** is about (n + 64 L) / rate: every slot starts one trajectory, and the last of
  them finish with few slots busy (Vilar on 10×16×16: 0.047 s + n / 13,950 per s, from 640 to 28,000
  trajectories).
- **Supervisor:** the board engine uses the 10G path whenever an `_net` image exists for the lane
  size. A quick UDP probe tells a new session that the board is already serving, so it is not
  charged the bring-up again.
- **Without a log** a serving board is timed by a short pilot and priced like a logged one: 50 ms per call plus the
  lanes' time. (Until 2026-12-24 the pilot was charged the JTAG path's 48 s per call, so the plan avoided the
  board for new models.) Predicted and measured: 0.57 and 0.55 s for telegraph, T = 50, n = 10⁶; 1.81 and 1.79 s
  for Vilar, T = 5, n = 10⁵.

| Vilar, T = 50 | Plan | Predicted | Measured |
|---|---|---|---|
| n = 10⁵, board only | board | 7.3 s | 7.6 s (JTAG path: 115 s) |
| n = 10⁵, w = 0 (speed) | CPU + GPU + board | 4.0 s | 4.2 s: board 52 %, GPU 44 %, CPU 4 % |
| n = 10⁶, w = 0 | CPU + GPU + board | 37.5 s | 39.2 s: board 49 %, GPU 48 %, CPU 4 % |

The moments of the split runs agree with the board-only run.

Plan-only, Vilar, with the 10G costs:
- **w ≥ 0.5:** the board alone, from 10⁴ trajectories (0.8 s, 7 J) to 10⁷ (736 s, 6.6 kJ).
- **w = 0:** CPU + GPU + board.

Before the 10G path, the GPU won at w = 0.5 up to about 10⁶ trajectories.

#### Running three devices at once

The first three-device run took 6.1 s against 3.7 s predicted; then 7.0 s against 4.4 s. Five
causes, each fixed and measured:

| Cause | Fix |
|---|---|
| When the tail rule made every engine decline a small remainder, the retry repeated itself without end. | The remainder goes to the engine that finishes it soonest (test added). |
| The tail rule shared what was left in proportion to rates that still counted engines that had stopped, so the CPU took about 4 % per chunk, 2 s of 0.08 s chunks. | Water-filling: the dispatcher knows when each engine's chunk should end. It finds the time T at which the engines still taking work would finish what is left; each takes its rate × (T − its start). An engine whose share would be less than its smallest job, ending well after T, stops. A fake-engine run with the measured costs lands within 3 % of the plan. |
| Each board job built its 640 stream states by stepping every stream from 0: 4 s of PC time at stream 60,000, and growing through a run. | `stream_state(seed, i)` jumps directly, in one jump per set bit of i (GF(2) matrix powers; test against the sequential states). |
| With the CPU engine and the GPU both running, every core was busy; each of the board's ~110 UDP round trips per job waited for a core, adding 0.1–0.4 s per job. The GPU's process keeps about 3 cores busy. | `HOST_CORES`: the CPU engine leaves 3 cores to the GPU, 1 to the board and 1 to the PC. Up to 15 CPU threads beside both devices left the board's calls at 0.05 s. |
| Each chunk pays the engine's per-call cost; the plan paid it once. The GPU's ten chunks cost 7.7 s at 0.77 s each. | Chunks last about 25 per-call costs (at least 2 s), and the plan counts what is left of that cost (about 4 %). |

The log now also learns each engine's per-call cost when a run has chunks of different sizes
(a fit of wall = fixed + n / rate). It stores a CPU engine's rate scaled to all the threads.

#### The strongest CPU code as an engine (2026-12-16)

The exact CPU engine was our RSSA (study/hybrid.c, θ = 0), which is 2× slower than JumpProcesses'
RSSACR on fceri_gamma2. A planner that beats a weak CPU baseline proves little, so JumpProcesses is
now an engine (`jump_cpu`); the planner uses whichever exact CPU engine its pilot finds faster.

| Model, T | rssa_cpu | jump_cpu (pilot, trajectories/s, 20 threads) |
|---|---:|---:|
| Vilar, 50 | 1,420 | 2,600 (SortingDirect) |
| multistate, 20 | 6,380 | 8,790 |
| multisite2, 10 | 595 | 657 (RSSACR) |
| egfr_net, 10 | 73 | 70 |
| BCR, 1 | 62 | 86 |
| fceri_gamma2, 100 | 14 | 30 |

Two traps on the way, both in the worker:
- **Compiling inside the pilot.** The first ensemble call compiles the ensemble and reply code: the
  first pilot read 12 trajectories/s on Vilar. `prepare` now runs a tiny ensemble first.
- **Problem copies made by one thread.** Each thread needs its own copy of the jump problem (the
  aggregator state is mutable). Deep-copying per call cost more than a short call's simulation on
  large networks; copies made once by the main thread ran 1.7× slower (multistate 6,000 against
  10,400/s), most likely from shared cache lines. Each copy is now made once, inside the task of
  the thread that uses it.

#### The GPU's smallest job (2026-12-16)

Below full occupancy a GPU chunk lasts as long as its slowest trajectory, each running on one GPU
thread: on multisite2 one trajectory takes 5.0 s, 64 take 13.0 s and 438 took 17.4 s, where the rate
(813/s) said 0.5 s. The first benchmark suite chose CPU + GPU for 1,000 multisite2 trajectories
(predicted 1.2 s, measured 17.4 s), and the log then learned a GPU rate of 26/s from that chunk.
Now each rate carries `min_s`, its smallest job's run time: the planner charges an engine with work
at least `fixed + min_s`, the dispatcher treats it like the board's slot round (taken in the tail
only if it ends within 1.25 T), and the log learns `min_s`, not the rate, from GPU chunks below
full occupancy. The GPU's `min_s` comes from the log, else from a 64-trajectory probe during the
analysis (skipped when the estimate events x reactions / 1.5e7 is negligible or already beyond the
probe's limit).

`run()` also prepares the plan's engines before its clock starts (`setup_s` in the profile): with
rates from the log no pilot runs, and the first JumpProcesses call paid the 25 s Julia compile.


#### What the regret runs showed (2026-12-16)

Running every plan on 12 cells (paper experiment E4) found the planner's choice at w = 0 within
1 % of the fastest measured plan in every cell, and at w = 1 within 2.4 % of the lowest measured
energy on average (worst 18 %, multisite2). Two modelling errors behind the energy misses are now
fixed:
- **Power.** The planner charged every CPU engine 60 W and the GPU 75 W while busy. Measured net of
  idle: CPU engines 30–124 W on 20 threads (median 84 W), the GPU 42–46 W on Vilar and 66–90 W on
  multisite2. The log now learns each engine's marginal power per model from single-engine runs
  (`busy_W`: the device's net energy over the engine's busy time); a CPU engine that leaves cores to
  other devices is charged in proportion to the threads it keeps; an engine is charged at least its
  smallest job.
- **Planner and dispatcher disagreed on the smallest job.** The planner kept an engine whose smallest
  job outlasts the water-filled finish time (the plan then ends at fixed + min_s); the dispatcher
  dropped it at its first request, so on multisite2 "hybrid + GPU" ran the hybrid alone: 66.5 s
  against 19.7 s predicted. An engine's first job now counts its smallest job in the finish time, as
  the plan did; afterwards the tail rule decides. Tests added.

#### How strong the bias check is (2026-12-16)

Paper experiment E5 measured the check. Exact against exact (RSSA, JumpProcesses, the GPU; multistate,
Vilar, BCR): 0 false rejects in 80. Injected biases, with the check at 1,000 exact against 10,000
approximate trajectories: a mean bias of 0.19–0.22 SD was caught 18 times in 20, but a variance bias
of 0.13–0.15 (above the 0.1 limit) at most once in 20. The check was sized for the mean alone
(max(1000, (3/a)²)), and at the Bonferroni-t threshold (about 4–5 standard errors) that is far too
few for the variance.

Decision (author): size the check for 80 % power at the limit on the **mean and the variance**, at
the check's own threshold. At accuracy 0.1 that is about 5,000–6,800 exact trajectories (depending on
how many species are tested), and the whole ensemble below about n = 10⁴, where an approximate plan
then cannot pay. Skewness and kurtosis would need 3–12× more; the report gives their smallest
detectable bias and lists them as not verified (`verified` in the check's result).

E3's one failed check (BCR hybrid, skewness 0.46 against 1,000 JumpProcesses trajectories) did not
reproduce with 10,000 trajectories on each side of hybrid, RSSA and JumpProcesses: every pair passed.

The JumpProcesses worker now runs Julia's binary rather than juliaup's launcher (a Windows app
alias): behind the launcher it hung once for 900 s and once exited silently.

### 8.6 Finishing-time promises

With `deadline_p` (`--deadline-p`) next to a deadline, the supervisor accepts only plans that can promise to
finish in time with that probability ([ssafpga/promise.py](../ssafpga/promise.py)). Among those the usual
time/energy score decides, so a loose deadline does not favour the board. Without `deadline_p` plans, scores and
order are as before. If no plan can promise the deadline, the best one still runs and the report says so.

The clock is `Result.wall_s`: the job as the PC sees it, without analysis and set-up. For the board the
engine's own time (`drain_s`) gets a promise too. A late job is never cut short: unfinished trajectories tend
to have the most events, so dropping them would bias the statistics. `Result.promise`, the report and the log
give the promise, the actual time, and whether it was kept.

**Observed, any plan.** From m earlier runs of the same job, the k-th smallest time, k = ⌈(m + 1) p⌉, is met by the
next run with probability p or more if conditions have not changed. 99 % needs 99 runs, 99.9 % needs 999.
- The same job means the same model, times, n, plan, threads, board image and job server.
- A plan's first run in a process or Session is compared only with first runs. Runs that loaded an image never count.
- If the latest runs would have missed such promises too often, the promise is withdrawn until the history
  has caught up.

**Calculated, one refill job on the board's direct lanes.** No earlier run of the job is needed.
- A slot starts one event every 64 clocks, and the ARM folds the records in the order they arrive. So the
  engine's time follows from the events of every trajectory.
- A pilot of at least 4,000 single trajectories, and more than n, gives their distribution. The top 5 % is replaced by a
  fitted tail with a margin ([why](rational_lane.md#completion-time)). Simulated jobs, 20,000 at ordinary sizes, then give the time at p, plus 25 µs.
- The PC's and network's share is observed on earlier board jobs, of any network. It gets 90 % of the allowed misses,
  so 99 % needs 111 logged board jobs.
- Growing or dividing cells, events and several output times need [a fuller calculation](#88-completion-times-for-growing-cells-2026-12-27).

| Requirement | Observed | Calculated |
|---|---|---|
| Plain mass action, one output time | yes | yes, on image 55A10910 |
| Growth, division and time-varying volumes (R2) | yes | yes, for requests with an error limit, on all four direct-lane images that were checked (8.8) |
| Events, several output times | yes | yes, as R2 |
| Nonlinear rate laws (R3) | yes, on every engine that runs them, the board's [rate tables](rational_lane.md#in-the-supervisor) included | yes, on images 55A40810 and 55A50710 |
| Events triggered by a count, rates that depend on time | yes | no: their images (55A3…) were not checked |
| Spatial models (R6) | yes | no |
| Accuracy check, stopping rule, several devices or calls | yes | no |
| Records above 0.75 of the ARM's drain rate | yes | only by the calculation of 8.8 |

Measured on the board (2026-12-24, [study/board_timing_check.py](../study/board_timing_check.py), results in
study/results/board_timing.json):

- **Timing model:** within 17 µs up to a load of 0.75, on birth networks of 1 to 16 species, the oscillator and
  dsmts-001. The record queue matters: when trajectories are all about equally long the slots finish together, and
  folding the last burst took up to 0.43 ms at loads as low as 0.3 to 0.6.
- **Promises:** the oscillator to T = 5, 585 trajectories, 1,000 new seeds through a supervisor Session.

| | Median | Promised | Missed |
|---|---|---|---|
| Board's own time, 99 % | 19.93 ms | 20.51 ms | 5 of 1,000 |
| Board's own time, 99.9 % | 19.93 ms | 20.67 ms | 2 of 1,000 |
| Whole job on the PC, 99 % | 51.8 ms | 60.7 to 103 ms | 6 of 986 |

  The last 14 jobs got no whole-job promise: the PC's share had become slower and the check withdrew it.
- **Lost packets:** a lost UDP request now costs about 40 ms instead of 250 ms.

### 8.7 Growing cells on the direct lanes (2026-12-27)

The board's direct lanes and their C copy hold each rate constant over a time window, so a rate that follows a growing volume is
replaced by its average (R2). This makes them approximate engines. Until now the supervisor judged them by comparing two separate
ensembles, whose noise hides an effect this small, and mostly returned exact CPU or GPU results instead.

**The effect is now measured on one set of trajectories** ([window_error.py](../ssafpga/window_error.py)). The C copy computes, for every
trajectory it simulates, how much more or less likely that trajectory is under the law with the volume of every instant than in the
lane. This ratio L is a product over the firings and an integral over the waiting times. For any output f, the mean of L f over the
lane's trajectories is the mean of f under the law itself. That holds exactly, also for coarse windows. L stays near 1, so the
difference between the two sides has little noise.

| Result | What the supervisor does |
|---|---|
| Upper bounds of all requested statistics within the accuracy limit | The lanes join the plans without a second ensemble, alone or together with exact engines. The report states the bounds. |
| A statistic certainly beyond the limit | The lanes are left out, with the reason. |
| Not settled in the time allowed (2 s or `pilot_s`; more for a large request, up to 30 % of the time the C copy would need for it), or an output that never moved in the sample | As before: a separate exact ensemble must confirm the result. |

- Requests without an error limit are exact requests. They never use the lanes for such a model.
- The result stays marked as not exact, and the lanes are never the reference that checks another approximate method.
- With many events L spreads out. The lanes then use the narrowest windows they can hold (512 in all) instead of 1 % volume change.
  Such a timeline can exceed one message to the board and is then sent in several.
- The bounds cover the volume averages, and the rounding and tables of the averaged laws. They do not cover whether a nonlinear law
  is a [valid description of the noise](rational_lane.md) in the first place.

**Checks.** [window_error_check.py](../study/window_error_check.py) uses windows 20 to 40 times too wide, 409,600 trajectories each:

| Model | Largest gap to an exact solver, weighted | Unweighted | Tests |
|---|---:|---:|---:|
| Feed, loss and pairing, exponential growth | 0.8 SE | 35 SE | 12 |
| The same, linear growth | 1.5 SE | 41 SE | 12 |
| The same, exponential growth and division | 1.5 SE | 15 SE | 12 |
| Three nonlinear laws, exponential growth | 2.8 SE | 14 SE | 18 |
| Three nonlinear laws, growth and division | 2.7 SE | 20 SE | 18 |

The unweighted gaps are large on purpose: they show that the test can see the error it corrects. The 1 % windows of the lanes keep the
error of every mean below 0.01 standard deviations in these five models.

**On the board** ([growing_board_check.py](../study/growing_board_check.py)), limit 5 % on all four statistics. The default weighs time
and energy equally, and the supervisor then chose the board first in all three cases, also where another engine is faster. Trajectories per second, whole engine calls, median of three:

| Cell | Events per trajectory | Board | GPU | Exact CPU (rssa) | C copy of the lane | Largest gap to rssa, SE |
|---|---:|---:|---:|---:|---:|---:|
| Dimerisation, growth and division | 34 | 224,000 | 484,000 | 202,000 | 719,000 | 2.8 |
| Three nonlinear laws, growth and division | 72 | 246,000 | 192,000 | 139,000 | 448,000 | 1.9 |
| Feed, loss and pairing, about 100 times more molecules | 26,698 | 62,900 | 10,300 | 10,700 | 7,400 | 1.1 |

The 2.8 is a kurtosis. A repeat with new seeds and 2 million trajectories gave at most 1.9 for any statistic, and 1.3 for the kurtosis.

The board returns at most about 250,000 of these trajectories per second, because its ARM processor handles every record. So it gains when a
trajectory has many events; for short ones the C copy or the GPU is faster.

**Skewness and kurtosis of the busy cell** are now settled within 5 %, with 8,192 trajectories in 2.3 s (upper bounds: mean 0.010, variance 0.013,
skewness 0.021, kurtosis 0.042). Before, the time ran out first and a separate exact ensemble was needed. The path weights are computed about four
times faster: a mass-action law is a function of the volume times a function of the counts, so its integral over a window is tabulated once.
A busier cell, or a limit much below 5 %, can still end unsettled.

**A bug fixed here.** If the growing volume appeared only inside a nonlinear law, and in no mass-action rate, commit `a580e7a` treated the
lanes as exact. Such a model could get averaged rates even for an exact request.

| Requirement | State on the direct lanes, through the supervisor |
|---|---|
| R2 growth, division | yes with an error limit, for mass action and laws; no for exact requests; volume laws given as programs not supported |
| R3 nonlinear laws | yes for the [covered forms](rational_lane.md#laws-of-several-counts), fixed or growing volume |
| R6 lattices | separate voxel lanes; their splitting error still needs a separate exact ensemble |
| Completion time known in advance | yes, for requests with an error limit (8.8) |

### 8.8 Completion times for growing cells (2026-12-27)

With growth, division, events or several output times, a trajectory gives several records, and at a division or an event its slot waits for the ARM's
answer. For small cells the ARM is then busy all the time, and the time of a job depends on how slots, lanes and the ARM wait for each other.

**The calculation** ([job_time.py](../ssafpga/job_time.py), [job_time.h](../stage1/c/job_time.h)):
1. The C copy of the lane runs single trajectories and counts the turns between their records. A turn is an event, a candidate that thinning
   rejects, or a stop (the end of a time window, an output time, T).
2. A simulation then follows whole jobs, record by record: the slots take a turn every 64 clocks, the ARM handles records in the order they arrive,
   and a slot that waits goes on once the ARM has answered. The tail of the trajectory lengths is treated as in 8.6.
3. The ARM's times per record and per division were fitted to 32 kinds of jobs. 8 % of the ARM's work is added as a margin.
4. The PC's and network's share is observed only on earlier jobs of the same model and output times, because the PC also compiles and sends the time windows.
   So here a new model needs 111 logged jobs for 99 %; the board's own time is given from the first.

**Is the calculation right?** [timeline_timing_check.py](../study/timeline_timing_check.py) runs jobs on the board and calculates each with the board's own trajectories:

| Image | Kinds of jobs | Longest beyond the calculation, of the ARM's work |
|---|---:|---:|
| 55A10910 | 47 | 4.8 % |
| 55A10520 | 6 | 0.8 % |
| 55A40810 | 5 | 0.8 % |
| 55A50710 | 5 | 0.6 % |

They cover 1 to 15 species, up to 80 output times, 25 to 250,000 events per trajectory, divisions, doses and observables. Most agree within 2 %; the calculated time was
up to 6 % too long for some jobs with many output times. Records get up to 8 % slower when the statistics outgrow the ARM's 32 KB cache, which the calculation includes.

**Are the times kept?** 1,000 jobs with new seeds per model, through a supervisor Session, 99 %:

| | Dimerisation, dividing | Busy cell | Three laws, dividing | Three laws, growing |
|---|---:|---:|---:|---:|
| Trajectories per job | 2,007 | 585 | 1,001 | 5,005 |
| Board's own time, calculated / longest seen (ms) | 9.44 / 8.72 | 17.40 / 17.41 | 3.83 / 3.51 | 3.62 / 3.30 |
| Jobs over the board's own time | 0 | 1 | 0 | 0 |
| Whole call, median / longest (ms) | 51 / 133 | 98 / 208 | 214 / 289 | 270 / 337 |
| Whole calls over their time | 9 of 1,000 | 5 of 925 | 10 of 912 | 6 of 785 |

Together 30 of 3,622 whole calls were late (0.83 %). The other 378 got no time, because the PC had become slower and the check withdrew it.
Another program was using one to two of the PC's 20 threads during these runs.

**A job that could hang, fixed.** With divisions and many output times (seen with 8 species and 20 times) the ring for the records could fill up while the ARM waited
for a lane to take an answer, and that lane waited for room in the ring. Neither went on. The PC now sizes the ring so that it holds all that the lanes can write
in one batch (`engines.ring_log2`). Earlier results are not affected: such a job never returned anything.

**Also fixed:** without an image the board's network port is down and Windows reports an error instead of no answer. A run then failed instead of loading the image.
