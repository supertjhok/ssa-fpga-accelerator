# Study: approximation methods, and networks larger than a lane

**Question.** The lanes on the board run exact SSA (the direct method, every propensity recomputed
every event) for networks of up to 32 reactions × 16 species. Two directions remain:
1. **Larger networks:** egfr_net, BCR and fceri_gamma2 have 10³–6 × 10⁴ reactions.
2. **Approximation methods:** tau-leaping, Langevin, MLMC. These pay off when many events happen
   while the propensities hardly change.

[docs/design_space.md](../docs/design_space.md) §4–5 and [docs/model_interface.md](../docs/model_interface.md)
§5 framed both, and left questions to settle in software before any RTL. This study measures them.

**Method.** Two instrumented C simulators, in double precision and not bit-exact. Both run under
OpenMP and read the same model files as the rest of the repository.

| Tool | What it does |
|---|---|
| [netstat.c](netstat.c), [run_netstat.py](run_netstat.py) | Exact RSSA, with fluctuation intervals optionally **shared by K trajectories** that advance round-robin, one candidate each, as lane slots would (K = 1 is plain RSSA). It counts acceptance, quick acceptance, interval exits, bound recomputations, the propensity updates a direct method would make, per-reaction firings, and, at sample times, the CGP tau-leap step (expected events per leap) and the copy-number profile. |
| [hybrid.c](hybrid.c), [run_hybrid.py](run_hybrid.py) | HRSSA-style hybrid: exact RSSA for slow reactions and the CLE (or ODE) for fast ones, adaptive partition. With θ = 0 it is exact RSSA. Since W3 (2026-12-18) it also reads the model IR v2 (`ssair 1`, compiler/ir.py `to_text`): volume laws and division, laws of any order, rational and time-dependent laws (RSSA bounds by interval arithmetic), time and state events (incl. triggers on t or V, cascades), random draws in event assignments, observables and an output grid; the supervisor's rssa_cpu and hybrid_cpu, and (mode 2, tau-leaping on the IR) tauleap_cpu for non-plain models. See [hybrid.md](hybrid.md); checks: [w3_check.py](w3_check.py), [w3_suite.py](w3_suite.py), [w3_copasi.py](w3_copasi.py) (COPASI via basico on the same SBML files). |
| [spatial.py](spatial.py), [spatial_os.c](spatial_os.c) | Compartment and voxel networks from any model; an operator-splitting RDME simulator. See [spatial.md](spatial.md). |
| [w6_check.py](w6_check.py) | W6: IR lattices (compiler/lattice.py) on split_cpu (hybrid.c mode 3) and split_gpu, every IR feature inside the voxels, and tau-leaping on the GPU, against exact ensembles; results in w6_check.jsonl. |
| [voxel_lane.c](voxel_lane.c), [voxel_lane_check.py](voxel_lane_check.py) | C model of the board's voxel-slot lane (one voxel per slot, a diffusion unit with S binomial samplers): accuracy of the hardware sampler and cycles per trajectory on the 4³ harness, to size the image before RTL. Results: results/voxel_lane_check.json. |
| [tauleap.c](tauleap.c), [run_tauleap.py](run_tauleap.py) | Adaptive explicit tau-leaping (Cao, Gillespie, Petzold 2006): critical reactions, exact-step fallback, retry on negative counts. Adds an optional stiffness cap `τ ≤ STAB/λ`, where λ is the largest per-molecule consumption rate. Reports means and variances at T, steps, firings per step and Poisson draws. |

Build: `gcc -O2 -fopenmp -o study/netstat.exe study/netstat.c -lm` (and the same for `tauleap`, `hybrid`, `spatial_os`; gcc from MSYS2 mingw64, `ssafpga config`).
Run: `python study/run_netstat.py MODEL T [--K 16] [--E 20] [--delta 0.1] [--wmin 4]` and
`python study/run_tauleap.py MODEL T EPS [--stab 0.02] [--n 20000]`. Results go to `study/results/`.

## Validation

**netstat (exact RSSA):**
- Matches the exact stationary answers at 10⁵ trajectories:
  - dimerisation: mean A 26.363 and 26.373 against 26.361 (z = 0.2, 1.1);
  - birth–death: z = 1.5 at K = 1 and −0.8 with 16 trajectories sharing intervals;
  - two-stage and isomerisation: |z| ≤ 1.1.
- Event counts match stage 0's independent engines: multistate T = 50, 70,130 per trajectory
  against 70,100; Vilar T = 1000, 2.7210 × 10⁶ against 2.72 × 10⁶.

**tauleap at ε = 0** (exact steps only) passes the same tests (|z| ≤ 1.0).


## Mass fluctuation kinetics as a first estimate

[mfk.py](mfk.py) evolves the means and covariances of the counts as one ODE system, closed by
setting third central moments to zero (Gómez-Uribe & Verghese 2007). For the canonical propensities
of order ≤ 2:

- dμ/dt = Σⱼ νⱼ E[aⱼ], with E[aⱼ] = aⱼ(μ) + ½ Σ Hⱼ:C;
- dC/dt = J C + C Jᵀ + Σⱼ νⱼνⱼᵀ E[aⱼ], with J = Σⱼ νⱼ ∇aⱼ(μ)ᵀ.

Three modes are offered: `full` (dense C), `diag` (variances only) and `lna` (mass-action mean,
linear-noise covariance).

**Why it is useful here.** One solve, possibly on the ARM before a run, gives four things a run
otherwise has to guess:
1. **Formats:** count range as mean + 4 sd over time, so the count width is chosen before the image
   is.
2. **Work:** expected events per trajectory, ∫ Σ E[aⱼ] dt, for refill and run-time planning.
3. **RSSA interval widths** from σᵢ(t) instead of a fixed relative δ.
4. **Method choice per species:** exact where the coefficient of variation is large, leap or
   Langevin where it is small.

When the closure holds, it is also the answer itself (model_interface.md §5, the bottom rung of the
method ladder).

**Exact test models.** MFK matches the exact stationary means and variances:
- exactly for the linear networks (birth–death, isomerisation, two-stage, telegraph);
- within 0.2 % for both dimerisation models, where the LNA alone is off by 0.5 % in the mean.

**Benchmark networks** ([mfk_bench.py](mfk_bench.py), results in `results/mfk_bench.json` and
`results/mfk_selfcheck.json`). References are SSA ensembles from netstat:
- multistate T = 50, 2000 trajectories;
- Vilar T = 1000, 400 trajectories;
- multisite2 T = 10, 1000 trajectories;
- egfr_net T = 10, 200 trajectories.

Errors are over species with mean > 10. Host times are Python/SciPy on one core.

| Network | Mode | Unknowns | RHS evals | Host s | Events / SSA | Mean err median / max | Var err median / max |
|---|---|---:|---:|---:|---:|---|---|
| multistate | full | 90 | 1,352 | 0.26 | 0.9998 | 0.06 % / 0.12 % | 3.2 % / 5.1 % |
| multistate | diag | 18 | 617 | 0.10 | 0.9998 | 0.01 % / 0.22 % | 61 % / 2,356 % |
| multisite2 | full | 4,422 | 45,177 | 24 | 1.0000 | 0.31 % / 1.0 % | 3.1 % / 6.9 % |
| multisite2 | diag | 132 | 1,848 | 0.49 | 1.0000 | 0.32 % / 1.0 % | 6.2 % / 304 % |
| egfr_net | full (RK45) | 127,092 | 1,262 | 6.5 | 1.0002 | 0.39 % / 5.5 % | 7.3 % / 39 % |
| egfr_net | diag | 712 | 3,904 | 8.9 | 1.0001 | 0.39 % / 5.5 % | 7.5 % / 14,059 % |
| Vilar | full | 90 | 570,784 | 95 | 1.089 | **70 % / 197 %** | 72 % / 141 % |

Findings:
- **Event counts are predicted to 0.02 %** on every network where MFK holds, in every mode, even
  `diag`, which costs a fraction of a second. That alone gives refill and run-time planning a sound
  basis.
- **Count range is predicted safely.** Mean + 4 sd over time came out at 5,364 / 5,364 / 1.20 × 10⁶
  against observed maxima of 4,055 / 4,333 / 1.09–1.17 × 10⁶: never under, and the same number of
  bits (13, 13, 21).
- **Means hold to 1 % typically.** The worst species, in egfr_net, are off by 5.5 % (3.8 SE).
  Variances need the full covariance: median 3–7 %, worst 39 %. Variance-only `diag` mode gets
  variances wrong by up to 140×, since it drops the cross-covariances that the A + B propensities
  feed on, so use it only for means, events and range.
- **Vilar, an oscillator, defeats the closure**, as expected: means off by 70 %. The solver also
  needs 400× the evaluations, a symptom of the failure in its own right.

**A self-check that needs no SSA run.** Compare the full closure with the LNA (the same equations
with fluctuations not fed back into the means):
- Where MFK holds, the two means agree within 0.5 %: 0.11 %, 0.07 %, 0.01 % and 0.50 % for
  multistate, multisite2, egfr_net and dimerisation, all under 0.04 sd. On Vilar they differ by
  ≈ 100 %.
- The largest coefficient of variation separates the same cases: ≤ 0.32 against 1.0.
- So does the evaluation count.

The check flags gross failure only: egfr_net's 5.5 % species passes it. Five models are a small
sample, so the thresholds are provisional.

**Proposed use in the flow:**
1. The ARM, or the host, runs `full` MFK, or `diag` for networks too large for N² unknowns, plus the
   self-check.
2. The solve sets the count width, the time format and the refill budget, and per species the
   choice between exact and leap.
3. If the self-check passes and the user needs only means to about 1 %, the solve is the answer.
4. Otherwise the lanes run exact SSA, and the MFK estimate serves as a sanity check on the result.

**Cost on the ARM (measured).** [mfk_arm/](mfk_arm/) ports the solver to C:
- dense covariance, Dormand–Prince 5(4), and the LNA check in the same pass;
- the model is compiled in from a header generated by `gen_model.py`;
- it builds for the host and as a standalone app on core 0
  (`python study/mfk_arm/run_arm.py MODEL T`), timed with the A9 global timer; the PL is left as it
  is;
- the ARM results match the host build to ≤ 4 × 10⁻⁸;
- results in `results/mfk_arm.jsonl`.

| Model (species/reactions) | RHS evals | Host | **Cortex-A9, 800 MHz** | ARM / host |
|---|---:|---:|---:|---:|
| isomerisation, telegraph, dimerisation (2/2) | 175–193 | 6–8 µs | **200–226 µs** | 28–37× |
| two_stage (2/4) | 325 | 13 µs | **360 µs** | 28× |
| chain15 (15/32: a full 32 × 16 lane) | 439 | 0.38 ms | **18.8 ms** | 49× |
| multistate (9/18, stiff) | 8,113 | 4.3 ms | **183 ms** | 42× |
| Vilar (9/16) | cap of 2 × 10⁶ | 0.6 s | **31 s, reports failure** | 53× |

- A full-size lane network costs about 20 ms on the A9 when the problem is not stiff.
- The explicit integrator spends 6× LSODA's evaluations on stiff multistate. An implicit
  (Rosenbrock) step would bring that to about 30 ms. Worth doing before production use.
- Hitting the evaluation cap doubles as a failure flag, alongside the LNA check.

## RSSA on large networks: interval width (design_space.md §4, question 2)

[results/rssa_wmin_delta_sweep.json](results/rssa_wmin_delta_sweep.json). Plain RSSA (K = 1) with
interval half-width max(δx, WMIN):

| Network (T) | Acceptance at WMIN 0 / 4 (δ = 0.1) | Exits per event (WMIN 0) | Bound updates per event (WMIN 0) | DM updates per event |
|---|---|---:|---:|---:|
| multistate (50) | 0.84 / 0.74 | 0.10 | 0.30 | 7.4 |
| Vilar (100) | 0.76 / 0.14 | 0.33 | 0.87 | 4.1 |
| multisite2 (10) | 0.86 / 0.63 | 0.14 | 1.3 | 56 |
| egfr_net (10) | 0.87 / 0.85 | 0.020 | 0.26 | 59 |
| BCR (0.1) | 0.82 / 0.29 | 0.0011 | 0.13 | 213 |
| fceri_gamma2 (10) | **0.63 / 0.0002** | 1.2 | 160–890 | 1,700–1,900 |

- **The minimum width must be 0**, so a species at count 0 gets the interval [0, 0].
  - Any floor gives every reaction of an absent species a phantom upper bound.
  - fceri_gamma2's 58k reactions are mostly of complexes not yet formed, so its acceptance fell to
    2 × 10⁻⁴: the stalled first run.
- **δ trades acceptance against exits:**
  - δ = 0.05 gives acceptance 0.80–0.93 and about twice the exits of δ = 0.2.
  - δ = 0.1 is a reasonable default.
- **RSSA's case is strongest on the big networks:**
  - a direct method recomputes 59–213 propensities per event on egfr_net and BCR, and 1,800 on
    fceri_gamma2;
  - RSSA recomputes 0.1–0.3 bounds per event on egfr_net and BCR.
- **fceri_gamma2 is the exception:**
  - nearly every event moves a species at count 0 or 1 out of its interval;
  - each exit then rebuilds the bounds of up to 4,131 reactions on a hub species;
  - RSSA saves only 2–10× over the direct method.

## Shared intervals across a lane's slots (SRSSA, question 1)

[results/srssa_K_sweep.jsonl](results/srssa_K_sweep.jsonl), `results/srssa_K_sweep_part1.txt`.

**Set-up:**
- K trajectories share one set of intervals and bounds, and advance round-robin, one candidate each,
  as a lane's slots would.
- On an exit, the interval is rebuilt to cover every live trajectory's count.
- WMIN = 0.

| Network | δ | Acceptance K = 1 → 4 → 16 → 64 → 256 | Bound updates per event K = 1 → 64 |
|---|---|---|---|
| egfr_net | 0.1 | 0.87 → 0.82 → 0.80 → **0.78** → 0.77 | 0.26 → **0.001** |
| BCR | 0.1 | 0.82 → 0.81 → 0.81 → **0.81** → 0.80 | 0.13 → **0.002** |
| multistate | 0.1 | 0.84 → 0.63 → 0.59 → 0.56 → 0.54 | 0.30 → 0.0001 |
| multisite2 | 0.1 | 0.86 → 0.52 → 0.43 → 0.37 → 0.32 | 1.3 → 0.002 |
| Vilar (T = 100) | 0.1 | 0.76 → **0.0006** → 0.0005 | – |
| fceri_gamma2 | 0.1 | 0.63 → **0.007** → 0.004 → 0.0025 | 370 → 0.6 |

**The feared update storm does not happen.** design_space §4 estimated about 15 BRAM operations per
event at 256 trajectories. But shared intervals are wider than any one trajectory's, so exits get
*rarer* as K grows: bound updates fall 100–1000× by K = 64.

**What K costs is acceptance, and it depends on the network:**
- **High copy numbers (egfr_net, BCR):** acceptance barely moves, 0.78–0.81 at K = 64. That is
  1.24–1.28 candidates per event, with the slow path nearly idle at about 10⁻⁵ exits per event.
  These are the networks Design B is for.
- **Moderate copy numbers (multistate, multisite2):** acceptance falls to 0.37–0.56, i.e. 2–3
  candidates per event. That still works, but these fit Design A lanes anyway, or nearly do.
- **Low copy numbers or oscillating (Vilar, fceri_gamma2):** shared intervals collapse at K = 4.
  - Trajectories in different gene states, or with different complexes formed, force every interval
    to span the whole ensemble.
  - Vilar fits a Design A lane, which needs no bounds at all.
  - fceri_gamma2 fits neither.

**Where the slow path lives (question 4).**
- Rate: at K = 64, egfr_net exits about 6 × 10⁻⁵ times per event, about 9,000 times per second at
  1.5 × 10⁸ events/s, each rebuilding a few to a few hundred bounds. An ARM core can carry that.
- Only the exiting slot has to wait: the other slots' counts lie inside their old intervals, so the
  old bounds remain valid for them. The swap to new bounds must re-check slots that moved meanwhile.
- Question 3 (counts-memory ports) is a hardware question the software model cannot answer. It stays
  open.

## Tau-leaping on the benchmarks (S2)

[results/tauleap_bench.json](results/tauleap_bench.json): tau-leaping against exact ensembles (z
values are in combined standard errors).

| Network | ε, cap | Steps saved | z mean max (rms) | Var err median / max | Poisson draws per exact event |
|---|---|---:|---|---|---:|
| multistate | 0.1, 0.02 | 3.1× | 1.8 (0.84) | 0.3 % / 3.8 % | 1.3 |
| multisite2 | 0.1, 0.02 | 1.5× | 1.7 (0.96) | 3.2 % / 14 % (reference noise ±6 %) | – |
| egfr_net | 0.03, 0.02 | 72× | 2.9 (1.04) | 6.5 % / 30 % (reference noise ±10 %) | **18** |
| egfr_net | 0.1, 0.02 | 94× | 2.9 (1.02) | 7.1 % / 25 % | **15** |
| dimerisation_big | 0.03, 0.02 | 21× | 0.4 | **+5.9 %** against exact (z ≈ 3.7) | 0.06 |
| isomerisation_big | 0.03, 0.02 | 1,331× | 0.3 | 0.6 % | 0.001 |

- **Accuracy:**
  - Means are indistinguishable from exact everywhere.
  - Variances carry a bias of a few percent on second-order networks (dimerisation_big +3–6 %).
  - Without the stiffness cap, variances blow up: 29× on isomerisation_big.
- **Work:**
  - Leaping pays only where each *reaction* fires many times per step, as in the two-reaction "big"
    test models.
  - On egfr_net a step covers 72 events, but spread over about 1,400 active reactions. Nearly every
    Poisson draw returns 0, so the leap does **15–18 draws per exact event**.
  - SRSSA does 1.28 candidates per event.
  - A Poisson sampler is not cheaper in hardware than an RSSA candidate. On realistic rule-based
    networks leaping does more work, not less.
- **Verdict on Design C:**
  - A hardware leap or MLMC engine is not justified by these networks.
  - Tau-leaping stays a host-side option for small high-copy networks: dimerisation_big-like systems,
    21–1,300× fewer steps.

## Other approximation methods

Tau-leaping is one family among several. [approximation_methods.md](approximation_methods.md) covers
the others:
- the chemical Langevin equation (CLE), LNA and moment closures;
- finite state projection (FSP) and tensor-train master-equation solvers;
- slow-scale SSA, nested SSA and stochastic QSSA;
- the Haseltine–Rawlings, HRSSA, PDMP and jump-diffusion hybrids;
- network-free simulation and learned surrogates.

It also measures the benchmark networks' flux structure. Main findings:
- **BCR:** 97 % of events touch only species at ≥ 1,000 copies, and fast reversible churn leaves
  2–4 % net events. An **HRSSA-style hybrid on the Design B lane** (RSSA bounds absorbing
  ODE-integrated species) could simulate a few percent of BCR's events exactly.
- **fceri_gamma2:** 4–10× of its events are churn, but at low copy numbers.
- **egfr_net:** only 2–3× to gain.

## Hybrid prototype, growing volumes, and space (December 2026)

**HRSSA-style hybrid**: [hybrid.md](hybrid.md), with [hybrid.c](hybrid.c). Exact RSSA for the slow reactions; the CLE
for fast reactions among species with at least θ copies; an adaptive, incremental partition.
- **BCR**: θ = 100 simulates **1,481× fewer exact events** (2,078 per trajectory) at mean z ≤ 2.1 and variance errors at
  the noise floor. It is **40× faster than exact RSSA on the CPU** (0.61 s against 24.5 s for 1,000 trajectories).
- **egfr_net**: only 2–4× fewer events, and 4–6× *slower*, because every slow candidate forces a continuous step.
- **ODE in place of the CLE** loses the continuous species' variance (−44% on BCR).
- **A coarse Euler–Maruyama step** biases means by 5σ.

**Growing and dividing compartments**: in hybrid.c (exact tRSSA-style windows; binomial division). Validated against
Poisson theory and an independent reference; +10% cost.

**Spatial dependence**: [spatial.md](spatial.md), with [spatial.py](spatial.py) and [spatial_os.c](spatial_os.c).
- Compartments and lattices are ordinary CMEs, so every tool here runs on them.
- On a lattice, 96–99.85% of events are diffusion hops.
- Operator splitting with per-link hop probabilities is accurate at k·dt ≤ 0.05. It is 18× faster than exact at about
  840 molecules per voxel, and wins whenever voxels hold more than about 40 molecules per species.
- It maps onto the lane as "voxels as slots" plus a diffusion stencil with a binomial sampler. No FPGA RDME has been
  published.

## Recommendation

1. **MFK first, on the ARM, for every run** (done in software, measured on the board).
   - About 20 ms for a full lane-sized network.
   - It sets the count width, time format and refill budget (events to 0.02 %) and gives
     per-species CVs.
   - Its two failure flags, LNA disagreement and the evaluation cap, say when the result can't be
     used as an answer.
   - Next: an implicit step for stiff models, and wiring it into `ssafpga` / `run_board.py`.
2. **Design B = SRSSA lanes, K = 64 shared intervals, WMIN = 0, δ ≈ 0.1, slow path on the ARM**, for
   large networks with high copy numbers (egfr_net, BCR).
   - Measured fast-path load: 1.24–1.28 candidates per event, about 10⁻⁵ exits per event.
   - Estimate (from design_space §4's memory sizing, not built):
     - egfr_net: 12 lanes in 16.2 Mb of BRAM with 32-bit counts, or 16 with the 21-bit counts MFK
       says suffice;
     - each lane at 0.78 events per clock, or half that if the counts port limits (question 3);
     - so 0.9–2.5 × 10⁹ events/s, against the CPU's 1.5 × 10⁸ (6–16×);
     - BCR fits 2 lanes, about 3 × 10⁸ events/s (3×).
     - Energy per event, if a Design B lane draws what a Design A lane does (2.6 nJ/event net
       measured), would be 50–100× below the CPU's 305–370 nJ.
   - Next: a bit-accurate C model of the SRSSA lane (as stage 1 did for Design A), including the
     counts-port schedule, then RTL.
3. **Pick the engine with a pilot**:
   - a few seconds of netstat on the host at K = 1 and K = 16;
   - fits a 32 × 16 lane → Design A;
   - K = 16 acceptance ≥ 0.5 → Design B;
   - otherwise → CPU RSSA-CR.
4. **Low-copy large networks (fceri_gamma2 class) stay on the CPU.**
   - Shared intervals collapse.
   - Per-trajectory bounds need about 4.7 Mb per slot.
   - The slow path runs on nearly every event.
   - If this class matters, the next thing to study is a species-level method (partial-propensity
     SSA, whose cost scales with N, not M) rather than RSSA.
5. **BCR-class networks (a net share of a few percent at high copy numbers): the hybrid**, first in software on the host
   (40× measured), and in hardware only with a CLE unit beside a Design B lane ([hybrid.md](hybrid.md)).
6. **Spatial models**:
   - compartments and growth through the compiler, with per-(compartment, order) scale registers;
   - lattices through a voxels-as-slots operator-splitting lane, prototyped in a C model first ([spatial.md](spatial.md) §4).
7. **No tau-leap or MLMC hardware.**
   - On these networks a leap does 15–18 Poisson draws per exact event.
   - It also biases variances by a few percent.

**Caveats:**
- fceri_gamma2 and BCR were measured over short windows (T = 10 and T = 0.1), not the stage-0 T =
  1,000. The early transient may differ from the long-run behaviour.
- The design-B throughput and energy figures are estimates.
- The MFK failure thresholds rest on five models.
