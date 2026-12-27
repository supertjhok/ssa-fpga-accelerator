# Work plan (updated 2026-12-22)

This is the one plan for the system. It replaces the order-of-work lists in
[model_interface.md](model_interface.md) §9, [supervisor_scope.md](supervisor_scope.md) §6 and
[project_plan.md](project_plan.md). Those documents keep the *design* (what each feature needs and
why); this file holds *what is built, what is next and in what order*. Update the status column here,
and nowhere else, when work lands.

**Rule.** A feature counts as built when it runs **through the supervisor** on at least one engine and
passes its check. A prototype under `study/` is not built.

## Release roadmap and current priorities

The system release plan and the W7 hardware build numbers diverged after
v18. A W7 number identifies a compatible bitstream and ARM server. A
system milestone requires its own supervisor features and validation.
Keep the existing hardware IDs so archived bundles and results stay
reproducible. Record future FPGA changes under W7 separately.

| System milestone | Original objective | Evidence and remaining work |
|---|---|---|
| v17 | Supervisor latency and continuous FPGA scheduling | [Continuous scheduling and latency measurements](w7_ddr_flow.md) shipped. |
| v18 | DDR-backed network capacity and adaptive residency | [Expanded capacity](w7_ddr_wide.md) and [measured residency](../ssafpga/ddr_cache.py) are available. |
| **v19** | Adaptive hybrid MFK–SSA and statistical stopping | [Conditional MFK–SSA](mfk_hybrid.md) repartitions linear fast channels on CPU and in a [CUDA prototype](cuda_mfk.md). [Sequential stopping](stopping.md), exact checks and fallback use [CPU, persistent CUDA and W7 over 10G](v19_execution.md). [Coverage trials](../study/results/v19_stopping.json) exercise bounded means. Automatic GPU selection and [programmable FPGA batches](v19_board.md) are implemented. Nonlinear fast channels, coupled fast GPU transitions and sequential higher moments remain extensions. |
| **v20, after v19** | Large-scale spatial simulation and checkpointing | **Open.** [Lattice engines](../ssafpga/engines.py) run on CPU, GPU and FPGA. Demonstrate scaling on a larger spatial workload and durable restart across processes. A Session snapshot or a cached model cannot restore an interrupted trajectory. |
| **W8, in parallel** | Scientific interoperability, user interface and forward simulation for optimization | **Built for the documented profiles.** [Portable CSV/HDF5 and SED-ML/OMEX](exchange.md) passed a [three-model COPASI round trip](../study/results/w8_exchange.json). [ForwardModel and fit](forward.md) support external optimizers and weighted rate fitting to measured means. The initial scope is fixed-grid CPU ensembles and one uniform SSA task per archive. |

The [v19 accelerator assessment](v19_accelerators.md) compares 20-thread
CPU RSSA, double-precision CUDA SSA and W7 v21 on the ZC706 over 10G.
The [integrated measurements](v19_execution.md) cover cost-based selection,
strict stopping caps, warm device reuse, energy and end-to-end execution.

### Acceptance checks

1. **v19.** Separate Monte Carlo uncertainty from approximation bias.
   Start with an exact, batched ensemble and disjoint streams. Specify
   how repeated looks retain coverage, a maximum cost and an explicit
   unresolved outcome. Check empirical coverage and stopping cost on
   known distributions, including rare outcomes. For the coupled solver,
   test adaptive repartition and fallback against independent exact SSA
   trajectories across the requested time grid. Report bias, cost and
   the stopping reason through the supervisor.
2. **W8 alongside v19.** Give CLI and Python results the same portable
   representation for times, species, units, moments, uncertainty, seeds
   and provenance. Verify round trips on the same test models. Expose a
   repeatable parameter-to-prediction map. Recover a known rate from
   synthetic measurements and validate it on independent trajectories.
3. **v20.** Use a spatial scaling sweep and restart at a completed
   simulation barrier. Preserve time, populations, stochastic stream
   state, pending schedule and accumulated statistics. Compare resumed
   and uninterrupted trajectories and reject mismatched model versions.

The [W7 v19 repair prefetch](w7_ddr_prefetch.md), [W7 v20 paired search](w7_ddr_pair.md)
and [W7 v21 four-way search](w7_ddr_quad.md) are hardware work within W7.
The [programmable W7 performance plan](w7_programmable_plan.md) records
the parallel repair, selection and supervisor experiments and subsequent capacity goals.
The supplied roadmap lists system objectives through v20.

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

## 2. Status by layer (updated 2026-12-21, W7 in progress)

✔ built; ◐ prototype or partial; ✘ not built; – not applicable.

CPU engines: **rssa/hybrid** = study/hybrid.c (rssa_cpu exact, hybrid_cpu approximate), which reads the
model IR since W3; **jump** = jump_cpu (JumpProcesses, ssafpga/jump_ir.jl on the IR); **tau** = tauleap_cpu
(hybrid.c mode 2 on the IR; plain models keep tauleap.c); **ref** = ir_ref (Python, the reference and last resort).

| # | Importer (SBML/.net → IR) | Supervisor | CPU engines | GPU (dm_gpu) | Board lanes / ARM |
|---|---|---|---|---|---|
| R1 | ✔ | ✔ | ✔ all | ✔ | ✔ |
| R2 growth, division | ✔ IR v2: volume laws, division events (binomial or kept species), V scales | ✔ routed by capability | rssa/hybrid ✔ exponential and linear volume, division with kept (replicated) species; lane_c ✔ (W5, the board's bit-exact copy); tau ✔ (leaps lag a target that grows with V: ~0.7 SD at eps 0.03, 0.25 at 0.01, measured by the bias check); jump ✔ (not: volume laws given as programs, events that assign a compartment); ref ✔ | ✔ exponential and linear volume, division with kept species (W4: ssa_ir.cu, exact thinning) | ✔ exponential and linear volume as windows of ≤ 1 % volume change (window-average constants per reaction order, error ~10⁻⁴), division with kept species (binomial on the ARM); bit-exact with lane_c; not: volume laws given as programs (W5). Lattices (W6, 2026-12-19): growth and division on voxel-slot lanes, bit-exact on the board (lane_vx: τ barriers + the unit's thin pass; voxel_lane.md §5) |
| R3 rational laws | ✔ stack programs | ✔ routed | rssa/hybrid ✔ (exact bounds by interval arithmetic, also for laws that read a growing volume); jump ✔ (bounded variable-rate jumps from the same intervals); tau ✔ (finite-difference elasticities for Cao's step); ref ✔ | ✔ (exact bounds by interval arithmetic) | ✘ — cost measured (W5): one Hill/Michaelis–Menten unit (n ≤ 4) is 951 LUT, 14 DSP, 2 BRAM at 272 MHz, about one reaction slot's LUTs; not in the lane. ◐ since 2026-12-26: laws of **one** species count through [rate tables](rational_lane.md), six per lane in an 8-lane image, bit-exact on the board. A second image (7 lanes) reads [weighted sums](rational_lane.md#laws-of-several-counts): changing enzyme, competitive inhibition, two-factor laws, and laws in growing, dividing cells or with a parameter an event changes. The supervisor selects between them; growing cells run there when the request has an error limit (scope, 8.7). Not: uncompetitive or mixed inhibition, most laws of three changing counts, laws that read the time, very steep laws above 127 counts, lattices |
| R4 time events, forcing | ✔ time events, parameter scales, time-dependent programs | ✔ routed | rssa/hybrid ✔ time events and continuous forcing (time windows ≤ T/100); jump ✔; tau ✔ (exact steps thinned over the step, leaps at the midpoint); ref ✔ | ✔ | ◐ time events (species assignments run on the ARM: arithmetic, comparisons, piecewise; parameter changes as windows), parameter steps (W5); one affine source by thinning on revision 3 direct lanes |
| R5 state events, rules | ◐ state events (incl. triggers on t or a varying V, found by exact crossing search), cascades, assignment rules (observables), parameters with a constant rate rule (clocks), random draws in event assignments (SBML distrib, 12 families, truncation); IR v3 for species and nonconstant parameter rate rules | ✔ routes supported rate rules to ode_cpu, ode_gpu or ir_ref with positive accuracy | ◐ W3b ODEs on ode_cpu and ir_ref, fixed volumes and smooth dynamics. Existing event and clock support on rssa/hybrid, jump, tau and ref | ◐ existing events and clocks, ode_gpu for smooth fixed-volume systems | ◐ one count threshold and simultaneous species assignments on revision 3 direct lanes |
| R6 space | ✔ lattices in the IR (W6, compiler/lattice.py): one compartment as 1–3-D voxels that keep growth and division, rational and time-dependent laws, events, observables; hops as first-order reactions (V^(−2/D) when the volume grows), extra directed moves; ◐ several compartments still without transport between them except as `moves` on a lattice | ✔ routed by capability (`lattice`); analysis 35 s on an 832-reaction lattice (was 339 s: jump_cpu now builds mass action as one MassActionJump) | split_cpu ✔ hybrid.c mode 3 (Strang splitting, RSSA per voxel, every IR feature; spatial_os.c kept for plain Lattice problems); rssa/hybrid, jump, tau, ref ✔ exact or approximate on the expanded network | ✔ split_gpu (voxel-parallel kernel from 32 voxels, else a thread per trajectory, incl. state events; 2.7–6× split_cpu on the 4³ harness); dm_gpu ✔ exact on the expanded network | ◐ voxel-slot lanes on the board (stage2/rtl/voxel_lane.sv = lane_a + diffusion unit + barriers; image img_vx4x16x16, 4 lanes, 200 MHz, 39 k LUTs + 79 BRAM tiles per lane): bit-exact against stage1/ssa_model/voxel.py on all 4 lanes through the register bus and the record DMA (stage3/run_vboard.py, 2026-12-19); 1.46 / 3.11 ms per trajectory per lane at the GPU harness's 320 steps (10³ / 10⁵), so 4 lanes tie split_gpu; growth and division on the lattice bit-exact on the board too (2026-12-19; voxel_lane.md §5); ensembles on the board (10G image img_vx4x16x16_net, the ARM loops trajectories, ssajob.c op 11; bit-exact) and the W6 exit test done (voxel_lane.md §6): split_cpu's accuracy, 3.0–6.4× its speed, level with split_gpu's (after the kept-RNG reload), 8.1–8.5× less energy than the GPU (PL rails); the supervisor routes lattices to it (engines.BoardVx); not: rational laws (CPU and GPU only, by decision) |
| R7 output grid | ✔ observables | ✔ moments per grid time, bias check per grid time | rssa/hybrid ✔, jump ✔, tau ✔, ref ✔; lane_c ◐ count observables (W5b) | ✔ | ✔ moments per grid time on the ARM (uniform inner grid, ≤ 65,535 times). ◐ W5b count observables verified on all three direct-lane images with ssajob v5 |
| R8 approximations | – | ✔ one engine per concurrent device, independent reference, per-output pass/fail/unresolved decisions | ✔ hybrid, tau-leap and splitting, optional geometric startup cuts for IR splitting | ✔ tauleap_gpu (hybrid.c mode 2 in CUDA, every IR feature; 1.3–2.2× tauleap_cpu at the same accuracy), split_gpu (W6); hybrid ✘ | ✔ board_vx splitting (W6), direct lanes with window-averaged growth rates classified as approximate, their error measured per model with path weights (2026-12-27) |
| R9 order ≥ 3 | ✔ | ✔ routed | rssa/hybrid ✔ any order; jump ✔; tau ✔ (mode 2; tauleap.c still refuses k > 2); ref ✔ | ✔ (ssa_dm: ≤ 2 distinct reactants; ssa_ir: any order) | ◐ W7 supports static mass action through order four on five 10G lanes. |

Also built: one ensemble across devices with merged moments; learned rates and power; 10G board
path; MFK pre-run; bias check; three board images (lanes ≤ 32 reactions × 16 species; since W5:
9 × 16×16, 7 × 24×16, 5 × 32×16 lanes, 10G only — the JTAG-only images are pre-W5 and no longer match
the register map).

## 3. Phases

Each phase ends with a check. Effort figures are estimates.

| Phase | Work | Covers | Depends on | Check (pass condition) | Effort |
|---|---|---|---|---|---|
| **W1. Model IR v2 and importer** | IR gains: compartments with volume law V(t) (constant, exponential, linear, piecewise), division (period or V threshold, binomial); rational propensities as polynomial ratios in counts; time events and piecewise-constant parameters; observables. Importer maps SBML compartments, rate laws, time events and rules onto it; anything still unsupported is named, not dropped. | R2–R5, R7 inputs | – | SBML Test Suite stochastic cases for the covered features; COPASI on the same files; existing models compile to identical tables. | 3–4 days |
| **W2. Supervisor v2** | Problem carries the IR v2 fields and an output grid. Results are moments per grid time (and optional histograms). Engines declare capabilities; the planner only uses engines that cover the model. Bias check per grid time. Provenance records which features ran where. | R7, R2–R5 routing | W1 | Existing E-results reproduce at one grid point; a model with an unsupported feature on one engine is routed around it, not failed. | 2–3 days |
| **W3. CPU engines** | hybrid.c (rssa_cpu, hybrid_cpu): wire growth and division, add the output grid, rational propensities, time events. jump_cpu: the same through JumpProcesses (variable-rate jumps, callbacks). tauleap_cpu: grid and rational laws. lane_c stays the board's bit-exact copy (moves with W5). Found in W2: C(x, k) for k ≥ 3 in hybrid.c, tauleap.c, spatial_os.c; per-species partition rules at division (replicated genes); continuous forcing (time-dependent laws) and programs that read a varying volume, in ir_ref first (bounds over a window), then here. Each fast engine is checked against ir_ref. **Done 2026-12-18 (see log).** | R2–R5, R7 on CPU | W1, W2 | Growth: Poisson birth–death and the thinning reference (as in study/hybrid.md); division: binomial partition theory; rational laws: SBML Test Suite and closed-form telegraph/Hill cases; grid: time courses match exact references. | 4–5 days |
| **W4. GPU engine** | dm_gpu: output grid, rational propensities, growth (exact thinning or windowed), division, time events. **Done 2026-12-18 (see log).** | R2–R4, R7 on GPU | W3 (its checks are the reference) | Same checks as W3 against rssa_cpu; rate within 2× of today's on mass-action models. | 4–6 days |
| **W5. Board tier 1** (supervisor_scope §5 tier 1) | Output-grid records; per-slot pause/resume for breakpoints; per-(compartment, order) volume scale registers; division and events on the ARM; propensity programs for rational laws (cost measured first, model_interface §8). lane_c and XSIM kept bit-exact. Rebuild the three images. | R2–R4, R7 on the board | W3 | Time courses and growth-with-division match hybrid.c's exact mode; bit-exact against lane_c; lane count per image reported. **Done 2026-12-18 (see log).** | 2–3 weeks |
| **W3b. Rate rules on species** — complete for smooth fixed-volume models on CPU and CUDA | Species driven by a rate rule (an ODE, or a rate that is not constant) integrated beside the stochastic part, on the CPU engines first (the hybrid's continuous machinery), then the GPU; importer stops refusing them. | R5 | W3, W4 | SBML Test Suite cases with species rate rules; closed-form ODE-driven cases against ir_ref. | 1 week, alongside |
| **W5b. Board tier 1b** — verified on all three revision 3 images for affine sources, count thresholds and count observables, ramps and thresholds verified in XSIM (supervisor_scope §5 tier 1 item 4, tier 2 item 9) | Continuous forcing by thinning (a null channel per lane, bound per window); state events by a threshold comparator per lane that pauses the slot for the ARM (W5's pause/resume); observables evaluated on the ARM at grid records. lane_c and XSIM kept bit-exact. Rebuild the three images. | R4 forcing, R5, R7 observables on the board | W5 | Forcing and state-event cases against hybrid.c's exact mode; bit-exact against lane_c; lane count per image reported. | 1–2 weeks |
| **W6. Space and approximations off the CPU** — CPU and GPU parts done 2026-12-18; voxel-slot lanes bit-exact on the board 2026-12-19 (4-lane image, 200 MHz), with growth and division, ensembles and the supervisor's route; exit test passed 2026-12-19 (voxel_lane.md §6) | Lattice and transport in the IR (so voxels keep growth, events, rational laws); CPU splitting on the IR; tau-leap and splitting on the GPU (supervisor_scope S4); binomial/Poisson sampler and voxel-slot image on the board (S3). | R6 (IR, GPU, board), R8 off the CPU | W4, W5 | IR lattices match the expanded exact network; GPU and board beat the CPU on the same harness at the same accuracy. | 3–5 weeks |
| **W7. Larger networks on the board** — [in progress](w7_design_b.md) | Five 200 MHz lanes service exits autonomously. The separate [W7 v24 DDR image](w7_ddr_window.md) supports 61,440 reactions, five resident subtrees, eight-way cold searches, two-clock repair and 32-token prefetch. HP0 loads setup commands from PS DDR. The PL SODIMM supplies descriptors, dependency lists and overflow repair records with thermal recalibration. The ARM stages models and reads final populations. | R9, networks > 32 reactions | W5 | egfr_net class at the predicted rate ± 50 %. | in progress |
| **W8. Scientific interoperability and user interface** | CLI as in model_interface §7; CSV/HDF5 results, SED-ML/OMEX and callable forward simulation for optimization. | usability | W2 | COPASI round trip and independent validation of a fitted synthetic rate. | 3–4 days, any time after W2 |

Original phase order: W1 → W2 → W3 together (about two weeks), then W4 and W5 in parallel (W5 is the long pole),
W8 alongside. Then W6 (with space in the IR) → W5b → W7, W3b alongside (decided 2026-12-18).

Every ✘ in §2 has a phase: R4 forcing, R5 and observables on the board → W5b; species rate rules → W3b;
space in the IR, on the GPU and on the board → W6; R9 on the board → W7.

## 4. Measurements that depend on the phases

| Measurement | On today's images | After W5 (new images) |
|---|---|---|
| E1 whole-board power (current clamp, 2026-12-18) | run now | rerun: the images change |
| E8 resources per lane, normalisation | done | rerun (tier 1 adds logic per lane) |
| E3/E4/E7 planner accuracy and regret | rerun after E1 | rerun on the new images |
| E2 external baselines | done | unchanged (CPU/GPU tools) |

**Decision for the user:** whether the paper reports the pre-W5 images (E1–E8 as measured) or reruns
E1, E8 and E3/E4/E7 on the W5 images (they changed: 16 × 16 went from 10 lanes to 9).

**Decided 2026-12-18 (user), extended 2026-12-26 by an example with [rate tables](rational_lane.md):** rational laws (R3) stay on the CPU and GPU; no rational unit goes
into the lanes (the measured cost stays in §5 for reference). The showcase example in either case needs W1–W3 (growth and division run
through the supervisor).

## 5. Log

- 2026-12-27. **Completion times for growing cells** ([scope, 8.8](supervisor_scope.md#88-completion-times-for-growing-cells-2026-12-27)).
  The time of a board job with growth, division, events or output times is calculated in advance, on four images. 1 of 4,000 jobs exceeded the board's own
  time at 99 %, and 30 of 3,622 whole calls theirs. Skewness and kurtosis of very busy growing cells are now settled as well. Fixed: a job with divisions and many
  output times could hang the board's job server.
- 2026-12-27. **The supervisor uses the board for growing cells** ([scope, 8.7](supervisor_scope.md#87-growing-cells-on-the-direct-lanes-2026-12-27)).
  The effect of averaging the volume over time windows is measured with path weights on one set of trajectories, for mass action and for
  nonlinear laws. Within the limit, no second ensemble is needed. A growing cell with 26,700 events per trajectory runs 6 times faster on the
  board than on the GPU; short trajectories are faster on the GPU or the CPU. Also fixed: a model whose volume appears only in a nonlinear law was treated as exact.
- 2026-12-26. **Laws of several counts, and nonlinear laws in growing cells, on direct lanes**
  ([weighted sums](rational_lane.md#laws-of-several-counts)). Image `img_7x16x16_ws6_net`, 200 MHz (WNS +0.046 ns; 8 lanes missed by 0.099 ns). 19 of 19 cases
  bit-exact, growing cell within 1.56 standard errors of the master equation. On a model with three such laws the board is 4.1 times faster than the GPU
  and 5.6 times faster than the CPU.
- 2026-12-26. **Completion times calculated for rate-table models** (one output time, fixed volumes, no events). At 99 %, 6 of 878 and 7 of 849 whole calls
  took longer than promised. The fitted tail got a margin, also for mass-action models: without it, up to 4.7% of simulated jobs missed a 99 % time.
- 2026-12-26. **Nonlinear laws of one species count on direct lanes** through [rate tables](rational_lane.md), loaded as data.
  8 lanes at 200 MHz (WNS +0.100 ns), bit-exact with the C copy. Example: the stochastic repressilator with its fast operator
  binding averaged at the total repressor count, checked against explicit binding (mean 1.0%, SD 1.5%, sampling 1.8%). A Hill law
  with K = 40 is 35% off there, so agreement between simulators of one law does not show that the law is right. On this model the board is 5.2 times faster than `dm_gpu` with
  16 times less gross device energy per trajectory.
  **The supervisor selects the image** (same day, [what qualifies](rational_lane.md#in-the-supervisor)): every table is checked at all
  2^17 counts, a reaction may consume only what its law reads, and results with such laws carry a note on their noise. Pricing the
  general GPU engine from the mass-action table was up to 7.6 times too fast; a pilot over part of the time span is within 30%.
- 2026-12-24. **The GPU direct method was wrong on large plain networks** (float32 sums lost small propensities;
  EGFR at T = 10: one mean 0.11 instead of 0.84). Now exact 64-bit integer sums (602ba0f). Earlier dm_gpu results on
  EGFR are invalid. All engines measured again on six networks: [device_comparison.md](device_comparison.md).
  The supervisor's default powers and the predicted time of CPU + board plans were wrong by up to 3 and 1.8 times and
  are corrected, and since 2026-12-25 the time of a partly filled GPU. The corrected planner picked the best measured
  plan in 36 of 39 cases, 22 of 24 on requests that no correction used (energy above idle; 33 of 39 with the board's
  whole input). The board's time on FceRI was 3 to 16 times
  too short, priced at BCR's speed; DRAM-backed networks are now priced from their own counted work
  (ssafpga/ddr_cost.py), and all six choices on two new FceRI requests were the best measured plan. Open: CPU + board
  on FceRI to T = 5 is still predicted 1.7 times too short, and why Julia's compiler crashed three times while the server compiled a model (it is
  restarted once now).
- 2026-12-24. [Energy at the board's 12 V input](board_energy.md) for the direct lanes, the five-lane array
  and the voxel lanes, next to CPU and GPU on the same jobs. The board used 3 to 31× less energy than the
  best CPU engine, and 1.1 to 26× less than the GPU.
- 2026-12-22. [W7 hardware v26](w7_ddr_guard.md) added first-fault
  telemetry, read enables and early cold selection. Both images passed
  24,576 trajectories in a fresh comparison. Idle VCCINT dropped 28%
  and all-cold BCR throughput rose 2.6% versus v25. The earlier fault
  did not recur. Keep the diagnostic image available for longer runs.
- 2026-12-22. [W7 hardware v25](w7_ddr_compact.md) tested compact
  repair records and 16-way group selection together over 10G.
  Strided throughput rose 27% and the 1,024-trajectory diffuse decay
  file-to-JSON median fell 4%. Keep v24 preferred until a first-fault
  diagnostic resolves the intermittent PL error. Reduce idle power
  and test costs on shorter blocks before promoting the wider selector.
- 2026-12-22. [W7 hardware v24](w7_ddr_window.md) passed on the ZC706
  at 200 MHz. A 32-token window and four CSR buffers shared seven
  reads. Staged throughput rose 10.3% for long paired repairs and 8.5%
  for strided repairs. Distinguish core and BRAM energy from board DC
  input. Next test compact on-chip records with a DDR escape and a
  compact group selector on cold traffic.

- 2026-12-22. [W7 hardware v23](w7_ddr_ii2.md) passed on the ZC706
  over 10G. Staged throughput rose 13.8% for local repair and 6.3%
  for strided repair. External metadata still consumed 45–48% of
  launch clocks on full-width dependency walks. Evaluate a deeper
  prefetch window while holding the seven read credits fixed.

- 2026-12-22. [W7 hardware v22](w7_ddr_burst.md) passed the 10G
  board checks with the same programmable limits as v21. The matched
  1,024-stream decay comparison went from 4.209 to 3.657 s including
  file loading and JSON, and from 3.528 to 3.187 µJ per accepted event.
  Quantify the remaining service stalls before shortening the three-clock
  repair interval further. Keep system milestones independent of W7 IDs.

- 2026-12-22. [W7 hardware v21](w7_ddr_quad.md) passed the ZC706
  regression over 10G. The four-way search computed partial sums in
  the pipeline. For 1,024 decay trajectories the warm file-to-JSON
  time fell from 4.653 to 3.960 s and CH1 energy fell from 3.936 to
  3.357 µJ/event. BCR changed little. Return to system v19 with W8
  alongside, as listed in the roadmap above.

- 2026-12-22. [v20 paired selection and CH1 metering](w7_ddr_pair.md)
  passed the maximum-capacity and 10G stress checks. On full-width decay,
  sustained throughput rose from 3.198 to 4.396 million accepted events/s.
  A warm 1,024-trajectory file-to-JSON job took 4.681 s and 3.914 µJ/event,
  down from 6.225 s and 5.124 µJ/event. Resident BCR stayed near 44 M/s.
  Cold selection still costs 35.20 ms of 57.28 ms. The proposed follow-up was a narrower
  search using partial sums within the 38.5 remaining RAM tiles.

- 2026-12-22. [v19 concurrent repair reads](w7_ddr_prefetch.md) passed
  maximum capacity, all 16 stream counts and 90 stress runs over 10G.
  Full-width decay repairs fell from 27.00 to 9.31 ms. Alternating
  dependency rows gained 2.07× in staged throughput. Measured counts
  can now replace a repeated advisory solve on the DDR-only path.
  Cold selection still took 60.32 ms of 82.42 ms in full-width decay.
  The next candidate is parallel group or leaf lookup on misses.

- 2026-12-21. [v18 concurrent cold selection and larger networks](w7_ddr_wide.md)
  passed full capacity and 75 stress runs on the ZC706 over 10G. All-cold BCR
  rose from 5.28 to 6.40 M staged events/s. Adaptive BCR held near 44 M/s.
  The 61,440-reaction decay case ran in 100.11 ms on the board and took
  236.08 ms from file to JSON on repeats. Next, overlap repair-record
  fetches with dependency prefetch and measure the effect on mixed rows.

- 2026-12-21. [v17 overlapping rounds and supervisor latency](w7_ddr_flow.md)
  passed on the physical ZC706 over 10G. Adaptive BCR reached 50.70 M
  accepted events/s in the FPGA and 43.80 M/s staged. Repeat public
  supervisor calls fell from 2,258 to 210 ms with a cached idle baseline.
  All-cold BCR remained memory limited. The image passed all slot counts,
  stress runs, thermal replay and full capacity.

- 2026-12-21. [Pipelined PL DDR3 and Python caching](w7_ddr_pipe.md)
  passed full capacity, 45 stress runs and thermal recovery on the ZC706
  over 10G. All-cold BCR staged throughput rose from 2.392 to 5.302 M/s.
  With adaptive residency, repeat file-to-JSON time fell from 602 to
  285 ms. The same Python changes on v15 achieved 289 ms.

- 2026-12-21. [PL DDR3 and thermal recovery](w7_ddr_mig.md) passed full
  capacity, forced recalibration and natural drift on the ZC706 over 10G.
  v15 freed 63 BRAM tiles and improved all-cold BCR staged throughput by
  59.9% over v14. Repeated file-to-JSON time fell from 3.333 to 2.259 s.
  With all active blocks resident it rose from 596 to 606 ms. The next
  targets are overlapping dependency reads with repair and reducing
  repeated parsing and cache lookup costs.

- 2026-12-21. [Direct FPGA access to PS DDR](w7_ddr_hp.md) passed the
  ZC706 capacity check at 200 MHz. BCR with one resident block ran 1.72×
  faster end to end on repeats. Four blocks eliminated misses, giving
  20.84 M accepted events/s staged and 7.27 M/s from file to JSON.
  Remaining opportunities include pipelined descriptor reads, direct
  result writes and reuse of parsed models on the host.

- 2026-12-21. [Autonomous DDR repair](w7_ddr_auto.md) passed the 32,768-reaction
  capacity check on the ZC706. The new image moves all bound repairs into the
  FPGA. BCR reached 22.077 million accepted events/s in simulation. Persistent
  compiled models and adaptive block selection reduce repeated setup costs.
  High-miss cases still pay to synchronize changed PS DDR subtrees.

- 2026-12-21. [DDR proposal engine](w7_design_b.md#ddr-proposal-measurements)
  reached 17.414 million accepted BCR events/s over 10G with the model staged,
  23.74× the ARM-only rate on the same image. The supervisor prefers the
  verified v13 release for DDR and retains v12 and v11 as fallbacks.

- 2026-12-21. [Autonomous W7 service](w7_design_b.md#autonomous-five-lane-service)
  moved interval exit handling into each lane. On multisite2 the five
  lanes reduced mean pause time from 5.93 to 0.90 µs and raised 10G
  throughput from 231.3 to 295.4 million accepted events/s. The gain
  on egfr_net was smaller (574.2 to 582.9 million/s over 10G).
  The supervisor now prefers the v10 archive for resident W7 models.

- 2026-12-21. The [DDR selector](w7_design_b.md#ddr-backed-selection)
  ran the complete 24,388-reaction BCR network on the ZC706. MFK predicted
  96.91% of activity in one block. That subtree served 96.73% of proposals
  across 16 streams. Pinning increased host throughput from 510k to 643k
  accepted events/s over 10G. ARM-only selection still reached 732k/s.
  Full capacity, stale model recovery and the supervisor passed on hardware.

- 2026-12-21. The [five-lane arrays](w7_design_b.md#five-lane-throughput)
  passed on the ZC706 at 200 MHz. Sharing reaction and dependency tables
  saves 39 BRAM tiles and reaches 575.28 million accepted egfr_net events/s
  over 10G. A 12-repeat multisite2 test delivered 229.92 million/s.
  The supervisor initially preferred the shared v9 archive. The [MFK
  pilot](w7_design_b.md#planning-larger-networks-with-mfk) reduced modeled
  remote repair messages from 2,447 to 102 for BCR at 4,096 × 512 per block.
  Both v9 images require a complete resident model.

- 2026-12-21. The [W7 four-lane 10G image](w7_design_b.md#array-throughput)
  reached 485.72 M accepted events/s on egfr_net, 463.87 M/s including
  all UDP transfers. The same four groups of 64 streams scaled 3.88×
  over one active lane. Multisite2 reached 205.75 M/s over 10G (3.13×).
  The v8 image passed a cold reload from the archive. The supervisor
  ran 320 trajectories on four lanes followed by one.

- 2026-12-21. [W7 FPGA tree repair](w7_design_b.md#tree-repair-measurements)
  cut service time by 91.23% on egfr_net and 81.57% on multisite2.
  On the ZC706, 10G throughput rose from 99.69 to 119.89 and 40.89 to
  67.55 M accepted events/s respectively. All 16 timed jobs matched C.
  The supervisor uses the saved v7 bundle and reports servicing times.
  Next measure simultaneous lanes and contention for one ARM core.

- 2026-12-21. The [W7 10G release](w7_design_b.md#10g-throughput-measurements)
  adds live-slot min/max in the PL. Eight board runs on egfr_net matched
  C. Throughput rose from 96.10 to 100.84 M accepted events/s, including
  ARM service. The supervisor served 128 trajectories over 10G with
  `board_b`. Multi-lane throughput and the original S2 target remain open.

- 2026-12-21. [Design B](w7_design_b.md) began with the fixed-point shared-bound C model.
  On egfr_net the four-bank schedule accepted 164,188,542 events at 77.951% acceptance
  and incurred zero modeled count-port stalls. The selector, count banks and rate unit
  through order four each met 200 MHz out of context. These blocks alone use 36 BRAM
  tiles per lane. The first integrated ARM-serviced lane then reached 95.62 M events/s.
  The [local image store](../stage3/README.md#saved-10g-images) also passed a cold load
  of revision 3 and restoration of the refined voxel image on the physical board.
- 2026-12-20. [W5b board verification](board_tier1.md#physical-revision-3-checks)
  passed all 27 cases at 200 MHz. Revision 3 fits 8, 6 and 5 lanes for
  16, 24 and 32 reactions. The 9- and 7-lane attempts exceeded slice capacity.
  The three images matched 43,599 C records bit for bit. The largest normalized
  moment gap was 5.0 × 10⁻¹¹ after compensating ARM mean updates and centering
  the checker's calculations. The supervisor's largest mean gap was 1.405
  analytic standard errors. Affine source thinning and one count threshold
  per direct lane are covered. General time programs and event cascades
  still require other engines. The next planned board phase is W7.
  Regression testing passed all 314 cases with the optional large networks
  and both SBML semantic cases enabled. The fast rerun after the precision
  change passed 306 cases and skipped the eight optional large networks.
- 2026-12-20. W3b CPU and CUDA execution verified. The [GPU solver](w3b_rate_rules.md)
  passed both SBML semantic cases. On the feedback process, 65,536 paths took 156 ms
  on the RTX 4060 Ti and 471 ms on four CPU threads (medians of three calls).
  The supervisor also ran a 524,288-path ensemble across both devices. The largest
  mean gap was 1.958 analytic standard errors. Numerical integration still requires
  positive accuracy. Events, varying volumes, division and lattices combined with
  rate rules remain outside this scope.
- 2026-12-20. W5b [revision 3](board_tier1.md#9-revision-3-direct-lanes) adds a thinned
  affine source and a count threshold per direct lane. The C mirror and exact RSSA
  passed the Poisson and reset checks. At each reaction capacity (16, 24, 32), XSIM
  matched all 3,616 C records through the register bus, refill and DMA.
- 2026-12-20. W3b and W5b started in parallel.
  - W3b. The importer preserves fractional initial amounts and compiles coupled species and
    parameter derivatives into IR v3. Existing discrete models retain v2, including the 100
    stochastic suite models. The supervisor runs smooth fixed-volume systems with
    positive `Preferences.accuracy`. Both `ode_cpu` (compiled Dormand–Prince 5(4)) and
    `ir_ref` (DOP853) integrate the state and cumulative hazard to each firing and restart
    from the post-jump state. Their local tolerances are `rtol=1e-9` and `atol=1e-11`.
    No independent statistical bias bound is available. Tests cover stochastic
    feedback, competing channels, concentration conversion and SBML semantic cases 00031 and
    00032 (L3V2, suite revision `bbcbc80`, 51 times each). Set `SSA_SBML_SEMANTIC` to the suite's
    `cases/semantic` directory to repeat those comparisons. On the [feedback benchmark](../study/w3b_check.py)
    the compiled solver took 19.9 ms against 1.422 s for the Python reference (71.5×).
    See [execution and checks](w3b_rate_rules.md) for the protocol and limitations.
  - W5b. [Timeline observables](board_tier1.md#8-timeline-observables) run through the
    supervisor on `lane_c` and the ZC706. All 12 [physical checks](board_tier1.md#physical-observable-checks)
    passed across the three existing direct-lane images with ssajob v5. The largest normalized
    moment gap was 4.2 × 10⁻¹³.
  - The combined regression run passed 289 tests with both SBML semantic cases enabled.
    Eight optional large-network SBML round trips were skipped (`SSA_SLOW` unset).

- 2026-12-20. [Physical ZC706 verification](voxel_lane.md#physical-zc706-verification)
  passed on the four-lane 10G image `0x55A20410`. Three cases matched all copied
  records and event totals. On the growing 8×8 lattice at 51 barriers, six
  startup cuts reduced the worst terminal corner mean gap from 3.091 to 0.125
  reference SDs. The refined schedule passed all three corner means and variances
  at tolerance 0.20. The measured job time rose from 6.70 to 7.21 s.

- 2026-12-20. Both CUDA split kernels support the geometric startup schedule. The supervisor
  can select the startup depth per CPU or GPU candidate using the initial consumption rate
  ([settings and scope](python_api.md#refining-the-first-cpu-cuda-or-fpga-splitting-step)).
  The default remains zero extra cuts. The [driver](../study/split_startup.py) reproduces
  the [24 GPU runs](../study/split_startup_gpu.jsonl) with
  `python study/split_startup.py --device gpu --cases lin2d div2d --repeats 3`.
  Each repeat used 4,000 RTX 4060 Ti trajectories per schedule and a shared independent
  8,000-trajectory exact CPU reference. Times are median engine calls including transfers.
  The mean gap is the median maximum absolute discrepancy in reference SDs on the W6
  subset (reference mean > 1, variance > 0.5). The full check covers all 192 values.

  | Case | k dt | Extra cuts | Mean gap, uniform → auto | Seconds, uniform → auto |
  |---|---:|---:|---:|---:|
  | Growth | 0.05 | 6 | 3.815 → 0.111 | 2.90 → 2.89 |
  | Growth | 0.0125 | 4 | 0.427 → 0.080 | 3.89 → 3.91 |
  | Growth and two divisions | 0.05 | 6 | 1.277 → 0.067 | 2.89 → 2.89 |
  | Growth and two divisions | 0.0125 | 4 | 0.111 → 0.053 | 4.11 → 4.14 |

  At tolerance 0.1 for both mean and variance, nine uniform runs failed and three were
  unresolved. All twelve automatically refined runs were unresolved. None established
  simultaneous equivalence. The study uses direct calls to isolate the schedule effect.
  A normal supervisor run can invoke exact fallback.

- 2026-12-20. Supervisor and CPU splitting after W6 ([API and check semantics](python_api.md#checking-an-approximation)).
  The planner prevents simultaneous use of two standalone rates on one GPU. CPU exact runs
  can accompany approximate GPU and voxel-board runs. Validation includes grid times and
  observables in its multiplicity budget and distinguishes insufficient evidence from disagreement.
  On growing `lin2d`, 4,000 split against 8,000 RSSA paths per repeat, seeds 19100, 20100, 21100
  for RSSA and offsets +1, +2, +4, +5 for the four split variants. Median maximum absolute
  final mean gap in reference SDs over values with reference mean > 1 and variance > 0.5
  was 3.830 → 0.120 at k dt 0.05 and 0.421 → 0.059 at 0.0125 with six startup cuts.
  This diagnostic covers a subset of outputs. It does not establish full-grid equivalence.
  The cuts are opt-in on `split_cpu`.

- 2026-12-19: **Board voxel ensembles level with the GPU: LOAD_SLOT keeps the RNG** (voxel_lane.md §6).
  - LOAD_SLOT's command bit 8 keeps the slot's RNG state (lane_a skips the write). After a job's first
    trajectory the ARM writes the counts to every lane at once, about 64 bus writes per round instead of
    about 2,000. Each slot's stream carries on, as the jobs' do.
  - Checked: XSIM (stage2/sim_vens.py, 2 lanes × 2 trajectories, growing and dividing lattices) and the voxel
    and single-lane regressions; image rebuilt (WNS +0.001 ns, 169.6 k LUTs); net_vx_check bit-exact on 3 cases.
  - Exit test rerun (a busier PC: CPU idle 29.5 W): board 0.40 / 0.78 ms per trajectory against split_gpu's
    0.41 / 0.76 and split_cpu's 1.21 / 5.00, at the same accuracy. Energy 3.3 / 6.5 mJ per trajectory (PL rails,
    gross) against the GPU's 28 / 53 mJ.
- 2026-12-19: **W6 exit test passed; ensembles and the supervisor's route on the board** (voxel_lane.md §6).
  - Image img_vx4x16x16_net: the 4 voxel lanes plus the 10G block, 200 MHz (WNS +0.032 ns), 165.7 k LUTs (76 %),
    426 BRAM tiles.
  - The ARM job server loops trajectories on the voxel lanes (ssajob.c op 11; ssafpga/board_vx.py). The model is
    set up once; each trajectory gets fresh slot streams; the jobs' streams carry on. Bit-exact on 3 cases
    (stage3/net_vx_check.py): every record of every trajectory, and the moments to 10⁻¹².
  - Exit test (study/w6_board_check.py), the 4³ harness at the same trajectory counts. All three engines have
    split_cpu's accuracy (z rms 0.93–1.02).

    | Copies | Engine | ms / trajectory | mJ / trajectory, gross (meter) |
    |---|---|---|---|
    | 10³ | split_cpu | 1.07 | 140 (RAPL package) |
    | 10³ | split_gpu | 0.39 | 25.4 (NVML) |
    | 10³ | board | 0.51 | 3.9 (PL rails; PS unmetered) |
    | 10⁵ | split_cpu | 4.44 | 476 |
    | 10⁵ | split_gpu | 0.74 | 49.4 |
    | 10⁵ | board | 0.89 | 7.1 |

  - The board is slower than the GPU because of about 0.5 ms per trajectory round of ARM slot reloads. A
    LOAD_SLOT that keeps the RNG would remove most of it (level with the GPU).
  - engines.BoardVx (`board_vx`): the supervisor plans it with split_cpu's bias prior and runs it end to end.
- 2026-12-19: **W6, R2 on voxel lanes: growth and division** (voxel_lane.md §5).
  - Growth needs no RTL. [ssafpga/lane_vx.py](../ssafpga/lane_vx.py) compiles a lattice IR model onto one
    voxel lane:
    - diffusion barriers at equal steps of τ = ∫(V/V0)^(−2/D) dt, so every half step has hop exposure
      k h0/2 and the leave tables stay fixed;
    - reactions in W5's volume windows.
  - Division is a barrier of its own kind:
    - the diffusion unit's thin pass (BIN(n, 1/2) per voxel and divided species, the leavers dropped);
    - a per-window barrier-kind table;
    - up to 4 masks of divided species.
    It is in the specification (diffuse.thin, voxel.simulate), the RTL (diffuse_unit `thin`, voxel_lane)
    and the register bus (VX_CFG target 6, VX_SET STG_V[127:64]).
  - XSIM through ssa_top: bit-exact on 4 lanes at once. Cases: two divisions with C kept; one division in
    two thin passes; exponential growth; the old corner case.
  - Board: growth bit-exact on the previous image (grow1e3, grow1e5, growlin); division bit-exact on a rebuilt image (same ID 0x55A10410, WNS +0.048 ns, 160.2 k LUTs = 73 %, 347 BRAM tiles; divide,
    dividelin, grow1e5, growlin and the four earlier cases, 2026-12-19).
  - Accuracy against exact RSSA (study/w6_growth_check.py, z rms of the means): the lane matches split_cpu
    on every case. Growth: 4³ exponential at 10³ and 10⁵, 1.08 / 0.96 (split_cpu 0.94 / 0.96). 8×8 linear
    from a crowded voxel, 23.9 vs 24.4; that is splitting error, 17.4 at constant volume; leaving the growth
    out of the hops gives 218. Division: 4³ with C kept, 0.95 (split_cpu 1.03).
    8×8 from a crowded voxel dividing twice: 8.09 vs 8.14; growth left out of the hops gives 58.4.
- 2026-12-19: **W6, voxel-slot lanes bit-exact on the board** (stage3/README.md, voxel_lane.md §4.1–4.2).
  - Register bus for the unit (STG_V, VX_CFG, VX_SET, VX_* reads; host.load_voxel / read_voxel), checked in
    XSIM through ssa_top (stage2/sim_vtop.py).
  - Image img_vx4x16x16: 4 voxel lanes, 200 MHz (WNS +0.036 ns), 39.4 k LUTs and 78.5 BRAM tiles per lane,
    74 % of the LUTs in all.
  - stage3/run_vboard.py: corner, 10³, 10⁵ and a line of 7, one per lane. Every record, RNG state and
    barrier count is bit-exact against voxel.py.
  - Two Vivado 2026.1 mis-syntheses showed only on the board. Each was fixed and now has a guard:
    - a table read folded away (check_sampler_synth.tcl);
    - a DSP cascade misaligned (mulp keep_hierarchy; the unit's gate-level run, minutes).
    Commit 756d073 carried the first.
  - Left in W6: ensembles on the board and the S3 exit test (accuracy and energy against split_cpu and
    split_gpu on the 4³ harness).
  - Still not on the board:
    - R2 on lattices: the hop tables are fixed per h, so a growing volume would need table sets per window.
      *Superseded the same day (next entry): barriers at equal steps of τ keep the tables fixed.*
    - R3: by decision, CPU and GPU only.

- 2026-12-18: **W6, CPU and GPU parts done; board sized in C** (checks: [study/w6_check.py](../study/w6_check.py) →
  study/w6_check.jsonl; tests/test_w6_lattice.py).
  - Lattices in the IR: [compiler/lattice.py](../compiler/lattice.py) `on_lattice` (and `Model.on_lattice`). The
    expansion of a plain network equals study/spatial.compartmentalize's (species, counts, constants). Growth gives
    hops the scale V^(−2/D); programs read the voxel's counts and V/nv; event triggers and observables read totals,
    assignments act per voxel; kept species stay in every voxel at division. The `ssair` text gains optional `hops`
    and `voxels` lines. Feature `lattice`: lane_c and the board refuse it; every other engine runs it.
  - split_cpu on the IR: hybrid.c mode 3 (Strang splitting; RSSA per voxel). 4³ binding harness: identical events,
    hops and draws to spatial_os.c at 10³ copies; against exact RSSA on the expanded network, z rms 0.97 (10³) and
    0.96 (10⁵). A 2³ lattice with growth, division, a Hill law in V, a dose event, an observable and (second case)
    a state event: z rms 0.89 and 1.02 against exact. Speed: 1.06 and 4.4 ms per trajectory (exact: 1.23 and 75).
  - GPU: ssa_ir.cu gains splitting (`SSA_IR_SPLIT=dt`; a block per trajectory and a thread per voxel when every
    reaction stays in one voxel and there are no state events and ≥ 32 voxels, else a thread per trajectory) and
    tau-leaping (`SSA_IR_TAU`, hybrid.c mode 2 line for line). The supervisor's split_gpu and tauleap_gpu.
    split_gpu on the 4³ harness: 0.39 and 0.74 ms per trajectory (2.7× and 6.0× split_cpu), z rms 0.98 and 0.93;
    against split_cpu at 64,000 trajectories on the 2³ feature lattice, z rms 0.84–0.90 on both GPU paths.
    tauleap_gpu against tauleap_cpu on tauleap_bench's models at eps 0.03 (same accuracy against exact RSSA, z rms
    0.67–1.23): dimerisation_big 1.5×, multistate 1.5×, multisite2 1.3×, egfr_net 2.2× (but exact RSSA is still
    faster than tau-leaping on multisite2 and egfr_net, as on the CPU).
  - Supervisor: analysis of an 832-reaction lattice took 339 s, 316 of them compiling jump_cpu's 832 closures;
    jump_ir.jl now puts plain mass action into one MassActionJump (results unchanged against rssa_cpu: z rms
    0.71–1.01 on a lattice, a plain model and Vilar with growth): 35 s.
  - Board (S3), C model first: [study/voxel_lane.c](../study/voxel_lane.c), sized by
    [voxel_lane_check.py](../study/voxel_lane_check.py); details in supervisor_scope.md §5 tier 2 item 7. Slot =
    voxel (4³ per lane); a diffusion unit with S samplers (CDF tables for n ≤ 16, geometric skips to a mean of 10,
    a table normal above). Accurate against exact at 10³ and 10⁵ copies (z rms 0.92–1.04). Per trajectory and lane
    at 200 MHz with 4 samplers: 1.50 ms (10³) and 2.94 ms (10⁵); 4 lanes tie split_gpu, 8 beat it 2×. The check
    caught a half-bin bias in the first normal table (z rms 1.58 against spatial_os.c).
  - Diffusion unit in RTL ([docs/voxel_lane.md](voxel_lane.md)). The arithmetic is now an integer specification
    ([stage1/ssa_model/diffuse.py](../stage1/ssa_model/diffuse.py)). Each job (voxel, species) has its own
    xoroshiro128** stream, so the result does not depend on the sampler count. The binomial uses chunked alias
    draws below max(17, 10/p), else one table normal (1,025 bin-edge entries, interpolated).
    voxel_lane.c's SPEC mode is a bit-exact copy (tests/test_w6_lattice.py). The specification at ensemble scale:
    z rms 0.90 / 0.95 against exact at 10³ / 10⁵; variance errors 1.2 % / 3.4 % = spatial_os.c's 1.4 % / 3.5 %.
    [stage2/rtl/diffuse_unit.sv](../stage2/rtl/diffuse_unit.sv): S samplers, 24 contexts each, one 18-stage
    sampling pipeline, six flow banks, and a merge of min(N, S) species per cycle.
    [stage2/sim_diffuse.py](../stage2/sim_diffuse.py): XSIM bit-exact on 5 lattices at S = 2, 4 and 8 (counts,
    every RNG state, draw counts). voxel_lane.c's cycle count now follows the RTL, within 3 % of XSIM.
    Out of context at S = 4 (64 voxels, 3 species, 32 tables): 200 MHz met (WNS +0.07 ns), 14.1 k LUTs, 9.6 k FFs,
    84 BRAM tiles (the alias tables, 19 RAMB36 per sampler copy), 40 DSPs.
    Per trajectory and lane: 1.43 ms (10³) and 2.98 ms (10⁵).
  - Joined to lane_a ([stage2/rtl/voxel_lane.sv](../stage2/rtl/voxel_lane.sv); docs/voxel_lane.md §4).
    - How a barrier works:
      - lane_a runs in timeline mode with a pause at every step boundary, and the slots' PAUSE records
        feed the unit;
      - when all 64 slots have paused, the unit runs 1 half step (first and last barrier) or 2;
      - a new bulk RESUME in lane_a reloads every slot within one round, without the ARM.
    - Reference [stage1/ssa_model/voxel.py](../stage1/ssa_model/voxel.py). lane_a.simulate_tl now drives a
      per-slot generator (tl_slot); its tests pass unchanged.
    - XSIM ([stage2/sim_voxel.py](../stage2/sim_voxel.py)): bit-exact on every GRID and FINAL record of
      every slot, every diffusion RNG state and the barrier count. 6 cases, including the full harness
      (4³, T = 1, 257 barriers) at 10³ and 10⁵ copies, on 4- and 16-species lanes. lane_a's own checks still
      pass.
    - Per trajectory and lane at 200 MHz: 1.17 ms (10³) and 2.49 ms (10⁵) with 256 steps, within 2–4 % of the
      C model per step. At the GPU harness's 320 steps that is 1.46 and 3.11 ms, so 4 lanes tie split_gpu.
    - Changes to the unit on the way:
      - only hopping species are jobs (j = v·H + rank), so lane width costs nothing;
      - job memories are sized by HM = 4 hopping species;
      - samplers share alias-table RAMs in pairs;
      - the merge has two more stages, and the return stage keeps rem − acc.
    - Out of context, implemented (lane_a 16 × 16 × 64 slots + the unit, S = 4): 200 MHz met (WNS +0.160 ns);
      36.3 k LUTs, 73.5 BRAM tiles and 93 DSPs per voxel lane. So 4 lanes take about 66 % of the LUTs.
      *Void (2026-12-19): synthesis had removed the samplers' tables from that netlist; see the next entry.*
      Closing timing took three steps: the merge split into more stages, rem − acc kept in the context,
      and the context-only return logic computed earlier.
  - Left in W6: the unit's configuration on the register bus (lane_slice ops), an image with voxel lanes,
    and a board check. R2, R3 on lattices: through the IR on the CPU and GPU (as everywhere); not on the board
    (R2 growth would ride on W5's windows; R3 stays off the board by decision).

- 2026-12-18: **W5 done** (board tier 1; design [board_tier1.md](board_tier1.md)). Each slot of a lane keeps,
  besides its event clock, a grid clock, a window (constants of every reaction per window in block RAM, 512
  windows) and a paused bit; a step that would cross the next grid time, window end or T stops there instead
  (records GRID / PAUSE / FINAL). The ARM job server answers PAUSE records (division: binomial by popcounts;
  event assignments: whitelisted programs) and sends RESUME with the new counts, and folds grid and final records
  into moments per grid time. The compiler [ssafpga/lane_w5.py](../ssafpga/lane_w5.py) turns an IR model into
  windows (≤ 1 % volume change, constants with the window-average volume factor per reaction order), time
  events and parameter steps (boundaries), and the grid; lane_c and the board run it. Specification
  stage1/ssa_model/lane_a.py `simulate_tl`, C copy LANE_A 4, both shared with the ARM through include/ssa_w5.h.
  Checks:
  - XSIM (stage2/sim_tl.py, through ssa_top with the DMA): 4 timeline cases bit-exact record by record against the
    C copy (6,960 records, 576 pauses); the old mode still bit-exact (per-model, configurable, multi-lane refill).
  - Board (stage3/net_tl_check.py), every rebuilt image: 4/4 cases — every record bit-exact (with up to 512 pauses
    answered by the ARM) and moments per grid time equal to the C copy's to 2 × 10⁻¹³; old-mode moment drain still exact
    (Vilar, 9.8 × 10⁸ events/s on 5 × 32×16, as before).
  - Statistics through the supervisor, two-sample against rssa_cpu (hybrid.c's exact mode), study/w3_check.py
    `--ref rssa_cpu`: board 6/6 and lane_c 6/6 (growth exponential and linear, growth with division, Vilar with
    growth and division and kept genes, time events on a parameter and a species); max|Z| ≤ 2.34. The other 8
    cases are refused by capability (rational, order 3, time-dependent law, state event, observables).
  - Images (10G, 200 MHz): **9 × 16×16** (was 10: the 10-lane build no longer places; 193 k LUT, 99.4 % slices,
    WNS +0.086 ns), **7 × 24×16** (202 k LUT, WNS +0.079 ns), **5 × 32×16** (180 k LUT, WNS +0.038 ns). Per lane
    (16 × 16, out of context): 19.6 k LUT (+9 %), 25.5 BRAM tiles (+6), DSP unchanged.
  - R3 cost (board_tier1 §6): stage2/rtl/rat_unit.sv, c·xⁿ/(Kⁿ + xⁿ) for n ≤ 4 in the lane's formats, max relative
    error 2.0 × 10⁻⁷ in XSIM: 951 LUT, 14 DSP, 2 BRAM tiles, 272 MHz. One unit costs about one reaction slot's
    LUTs and a quarter of a 16 × 16 lane's DSPs; two per lane would cost about one lane per image. Not designed
    into the lane (no specification or C copy yet): a decision for the user.
  - Not on the board after W5: R3, R4 continuous forcing, R5, R6 (space), R9, observables, volume laws given as
    programs, non-uniform grids.

- 2026-12-18: **W4 done.** dm_gpu runs the model IR v2 on the GPU: stage0/cuda/ssa_ir.cu reads the same `ssair 1`
  text as hybrid.c (growth and division incl. kept species, mass action of any order with scales, rate-law
  programs, time and state events with the exact crossing search and cascades, random draws, observables, the
  output grid). One thread per trajectory; the direct method with exact thinning: propensities that read t or a
  varying volume carry interval-arithmetic bounds over windows (≤ 1 % volume change, ≤ T/100, ending at grid
  times, time events and divisions), the others their exact value; only reactions reading a changed species are
  recomputed. Double precision. Plain models at one time keep ssa_dm.cu (unchanged). Checks: w3_check 14/14 on
  dm_gpu (all five CPU/GPU engines: 69/70, 1 known = the tau growth lag); SBML suite 1–100: 100/100
  (study/w3_suite_gpu.jsonl); vs COPASI 76/80 + 1 known: dm_gpu failed suite 34–36 against COPASI (one model
  written three ways, so one seed's ensemble: |Z| 3.75), and at 100,000 trajectories passes 30–36 against the
  suite's reference (max |Z| 2.6); a multisite2 species off by |Z| 3.3 at 16,384 trajectories against
  ssa_dm_f32 agreed at 65,536 with rssa_cpu, ssa_dm_f32 and ssa_dm (max |Z| ≤ 2.4 over 64 species). Rate
  against ssa_dm_f32 (float32 sums) on mass-action models, same trajectories: multistate 1.72×, Vilar 1.82×,
  multisite2 1.60×, egfr (T 0.5) 1.58× slower — within the 2× of the plan. Found: this GPU (RTX 4060 Ti) runs
  double at 1/64 of the float rate, so a flat double selection scan cost M/2 slow additions per event
  (multisite2 2.42×); group sums of 16 reactions (above 32 reactions) cut it to about M/32 + 8; storing
  propensities as float was slower (conversions), not faster. Stops (grid, time events, divisions) are handled
  only at window ends. egfr stays a CPU model (ssa_dm_f32 19 min for 2,048 trajectories to T = 10; the CPU is
  about 30× faster), as the planner already decides.
- 2026-12-18: **W3 done** (second part). Clocks: a parameter with a constant rate rule r becomes p = q + r·t
  (the importer warns; assigning p := e sets q := e − r·t); non-constant rate rules stay unsupported, named.
  Random draws: an IR `draw` op (12 SBML distrib families, optional truncation by rejection, both bounds
  inclusive as the suite's means require) in event assignments, in compiler/ir.py, hybrid.c and jump_ir.jl.
  Triggers that read t or a growing V (`continuous_trigger`) are found by an exact crossing search (interval
  subdivision to 1e-13 relative, earliest half first) in ir_ref, hybrid.c and jump_ir.jl; event cascades
  (up to 1000 rounds, trigger re-read after the assignments); species no reaction touches keep real values.
  jump_cpu on the IR (ssafpga/jump_ir.jl): constant-rate jumps, bounded variable-rate jumps (urate/lrate/
  rateinterval from the same interval bounds) under Coevolve, one DiscreteCallback for events, division and
  the grid. Two traps: JumpProcesses orders constant-rate jumps before variable-rate ones, so the dependency
  graph must use that order (the reaction order gave X means 1.3–3.7× too high on every model that mixes
  both; found by w3_check, |Z| up to 2743); deepcopy of a Coevolve problem breaks its FunctionWrappers
  (access violation), so each thread builds its own. tauleap_cpu on the IR is hybrid.c mode 2: Cao 2006
  (critical reactions, exact steps below 10/a0, halving on negatives), g_i from mass-action orders or
  finite-difference elasticities, step caps from volume change, time windows and trigger crossings; exact
  steps thinned against bounds over the step (holding propensities fixed biased them 0.03–0.05 SD), leaps
  at the midpoint. Plain models keep tauleap.c; the new hybrid.exe gives identical events and moments on
  plain, growth+division and Vilar models (same seeds). Checks:
  study/w3_check.py, 14 cases × 4 engines: **55/56 pass, 1 known**: tauleap_cpu on the large-count growing
  Hill model, bias 0.70 SD at eps 0.03 (0.25 at 0.01; plain model: same as tauleap.c), explicit leaps lag
  a target that grows with V. jump_cpu passes every case incl. Vilar with growth, division and kept genes
  (|Z| 2.15). SBML Test Suite stochastic 1–100 (n = 10,000, whole grids): **100/100 on rssa_cpu and
  jump_cpu** (study/w3_suite*.jsonl); tauleap_cpu 97/100: cases 5 and 23 (10⁴ molecules) carry leap bias
  −0.20/+0.93 SD at eps 0.03, −0.07/+0.29 at 0.01, −0.02/+0.04 at 0.003 (both tauleap.c and mode 2); case 35
  failed at n = 10,000 (|Z| 3.7) and passes at 40,000 (|Z| 1.6). Suite case 61's reference is rounded
  (SD 0.9801 vs exact 0.97736). **COPASI** (python-copasi 4.49 / basico 0.93; was installed all along: the
  earlier "not installed" was wrong), study/w3_copasi.py (results study/w3_copasi.jsonl), 10,000 COPASI trajectories per
  case, whole grids, 19 SBML files (suite 1, 23, 28–30, 32–36 on COPASI's direct method; suite draws 40, 43,
  45, 47, 53, 57, 58, 69 and four generated models — exponential and linear growth, a Hill law reading a
  growing V, sin(t) forcing — on its hybrid RK-45 method, all reactions stochastic) × rssa_cpu, jump_cpu,
  tauleap_cpu: **59/60 pass, 1 known** (tauleap_cpu, suite 23: the leap bias above); COPASI refuses 58 and 69
  (load_model returns None). Where the engines and COPASI disagree, COPASI is off the reference and the
  engines are on it: (a) count-form dimerisation laws k·P(P−1)/2 (suite 30, 32, 33): COPASI's known reading
  k·(P−1)²/2 (compiler/README.md), off the suite by |Z| 5–10; imported with convention="copasi" the engines
  agree with COPASI (|Z| ≤ 2.6), so the events agree too; (b) exponential, Bernoulli and binomial draws (43,
  53, 57): COPASI's hybrid method returns the distribution's mean as a constant (variance 0); normal, gamma
  and Poisson draws agree; (c) sin(t) forcing: COPASI's hybrid method is off the closed form by |Z| 4.7–6.3
  (0.7 % of the mean), the engines are within 2.4. Growth (both laws) and the Hill law on a growing V agree
  with COPASI, and COPASI with the closed forms. Division is not compared (SBML halves deterministically).
- 2026-12-18: **W3 core done** (first part). study/hybrid.c reads the model IR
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
  COPASI comparisons not run (all closed in the entry above; COPASI was in fact installed).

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
