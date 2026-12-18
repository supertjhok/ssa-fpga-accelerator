# HRSSA-style hybrid: software prototype

Study note, 2026-12-16. This is the prototype that [approximation_methods.md](approximation_methods.md) §3 item 2 asked
for. Code:
- [hybrid.c](hybrid.c) and [run_hybrid.py](run_hybrid.py);
- benchmark [hybrid_bench.py](hybrid_bench.py), with results in `results/hybrid_bench.json` and `.log`;
- growth checks [growth_check.py](growth_check.py) and [growth_ref.c](growth_ref.c), with results in
  `results/growth_check.json`.

## Method

The idea follows HRSSA (Marchetti, Priami & Thanh 2016): exact rejection-based SSA for the slow part, with species bounds
that absorb the drift of the continuous part.

- **Partition.** Every T/NPART, a reaction is *fast* when every species it touches has at least θ molecules and its
  propensity is at least FMIN per T/100. That is a rate test, independent of NPART. Species changed by a fast reaction
  are *continuous*.
  - Repartitions start at T·10⁻⁵ and double up to T/NPART, so the initial transient is partitioned too.
  - A repartition is incremental. Only the intervals of species whose role changed, and the bounds of the reactions
    that read them, are rebuilt. On BCR this is one full rebuild (24,388 bounds) per trajectory, not one per partition.
- **Fast part.** The chemical Langevin equation (or the ODE, with the noise off) is integrated by Euler–Maruyama. The
  step is limited by:
  - a relative change EPSC per species;
  - STAB/λ, where λ is the largest per-molecule consumption rate;
  - the next slow candidate.
- **Slow part.** RSSA thinning over the slow reactions only. Candidates come at rate Σ a_hi, the reaction is drawn in
  proportion to a_hi, and it is accepted with probability a(x(t))/a_hi. The bounds hold while every species stays in its
  interval [x(1−δ), x(1+δ)].
  - Continuous species drift inside their intervals for free.
  - An exit, whether from drift or from a slow event, rebuilds the bounds of the reactions that read that species.
- **Exactness.** With θ = 0 the code is exact RSSA. The test models give |z| ≤ 1.7 against exact means and variances.

## Results (1,000 trajectories each, 20 threads, against exact RSSA ensembles of the same size)

Accuracy is over species with exact mean > 10. With n = 1,000, a variance ratio's own standard error is about 6%, so a
median |variance error| of 4% is at the noise floor.

| Network | Setting | Exact events / traj | Slow events / traj | Reduction | Mean z max | Species with \|z\| > 3 | Variance error (median / p90) | Wall time against exact |
|---|---|---|---|---|---|---|---|---|
| BCR, T = 1 | θ 1000, CLE | 3.08 × 10⁶ | 1.04 × 10⁵ | 30× | 2.3 | 0 | 4.0% / 10.6% | 3.5 s against 24.5 s (6.9×) |
| | θ 1000, ODE | | 1.04 × 10⁵ | 30× | 2.6 | 0 | **−44% bias** (continuous variances lost) | 1.3 s |
| | **θ 100, CLE** | | **2,078** | **1,481×** | 2.1 | 0 | 3.8% / 8.6% | **0.61 s (40×)** |
| | θ 100, coarse step (EPSC 0.02, STAB 0.05) | | 2,033 | 1,513× | **5.1** | **23%** | 5.1% / 9.0% | 0.53 s |
| egfr_net, T = 10 | θ 1000, CLE | 2.57 × 10⁶ | 1.15 × 10⁶ | 2.2× | 2.6 | 0 | 4.2% / 9.7% | 95.7 s against 21.3 s (**4.5× slower**) |
| | θ 1000, ODE | | 1.15 × 10⁶ | 2.2× | 2.6 | 0 | −8% bias | 20.4 s (1.0×) |
| | θ 100, CLE | | 6.4 × 10⁵ | 4.0× | 3.6 | 1.1% | 5.2% / 11% | 135 s (6.3× slower) |
| multistate, T = 50 | θ 1000 | 7.0 × 10⁴ | 6.8 × 10⁴ | 1.0× (nothing fast) | 1.6 | 0 | 0.9% | 1.4 s against 1.8 s |
| | θ 100, CLE | | 2.5 × 10⁴ | 2.9× | 3.6 | 1 of 7 | 0.5% | 1.7 s |

Default steps are EPSC 0.005 and STAB 0.01 unless noted. Low-copy species (exact mean 1–10) stay within |z| ≤ 2.6
everywhere.

## What it shows

1. **BCR is the hybrid's case.**
   - About 11 reversible reactions among high-copy species carry 99.9% of the events.
   - The CLE takes them in about 5,600 steps per trajectory, and about 2,000 events remain exact.
   - Accuracy is at the noise floor of a 1,000-trajectory comparison.
   - On the CPU alone this is **40× faster than exact RSSA**, more than the 3× estimated for an exact 2-lane Design B
     ([README.md](README.md), recommendation 2).
2. **The CLE, not the ODE, is required.**
   - The ODE gives the right means but removes the variance of every continuous species: −44% on BCR's compared species.
   - This is the classical Haseltine–Rawlings / PDMP trade-off.
   - Euler–Maruyama must be fine enough: the coarse step biased BCR means by 5σ.
3. **egfr_net does not pay.**
   - Its fast set takes only 55–75% of the events.
   - The 0.6–1.2 × 10⁶ slow candidates per trajectory each force a continuous step over 20–50 fast reactions with fresh
     Gaussian noise, so a step costs about 20 exact events.
   - This matches the flux measurement (egfr_net net share 38–45%, approximation_methods.md §2). Exact Design B stays its
     path.
4. **Partition details matter as much as θ.**
   - A fast test tied to the repartition interval made finer partitions *less* hybrid (343k slow events at NPART = 1000).
   - Without a warm-up, the whole first window ran exact; that silently hid the coarse step's bias.
   - Both are fixed in the code. They are the kind of detail an RTL partitioner must get right.

## Volume growth and division

Implemented in the same code (env HYBRID_GROWTH, HYBRID_DIVIDE; `run_hybrid.run(growth=, divide=)`); see
[spatial.md](spatial.md) §3.2 for the method and the hardware mapping.
- **Validation:**
  - Birth–death with growing production is exactly Poisson: z = −1.5 and +0.7; var/mean 1.011 and 1.005 (se 0.007),
    without and with division.
  - Dimerisation against an independent thinning reference: |z| ≤ 1.8 in exact and hybrid modes, with and without
    division. Variance errors are within 2.4 standard errors.
- **Cost on BCR:** +10% wall time. The 70 bound windows per trajectory rebuild every non-first-order bound.

## The model IR v2 (W3, 2026-12-18)

hybrid.c also reads the `ssair 1` text of compiler/ir.py (`to_text`); the supervisor's rssa_cpu (θ = 0) and
hybrid_cpu (θ = 100) use it for every model that is not plain mass action at one time (plain models keep the
old format, and their runs are unchanged: same events, moments equal to 1e-15, as from run to run).
- Compartments: constant, exponential or linear volume; division at a volume with binomial partition, or
  kept (replicated) species. Mass action of any order with volume and parameter scales.
- Rate laws as stack programs (rational, general, time-dependent). Their RSSA bounds come from **interval
  arithmetic** over the species' fluctuation intervals, the window's volume range and, for laws that read t,
  the window's time range (windows ≤ T/100), so thinning stays exact without any closed-form bound. The same
  evaluator is in Python (compiler/ir.py `run_interval`) for ir_ref.
- Time events (window boundaries), state events (after every slow event and window end), observables, and an
  output grid: moments at every grid time from one ensemble.
- Events: triggers that read t or a growing V are located by an exact crossing search (interval subdivision,
  earliest half first, to 1e-13 relative); cascades up to 1000 rounds. Event assignments may draw random
  numbers (`draw`: 12 SBML distrib families, optional truncation). Species no reaction touches keep real values.
- **Mode 2: tau-leaping on the IR** (the supervisor's tauleap_cpu for non-plain models; args
  `T n seed 0 0 1 2 0.1 eps 0 threads`). Cao, Gillespie & Petzold 2006: critical reactions (fewer than 10
  firings to exhaustion), exact steps when τ < 10/a0, halving on negative counts. g_i from mass-action orders,
  finite-difference elasticities for programs. τ is also capped by the volume change (eps), by the time window
  for laws that read t, and by the next trigger crossing. Exact steps are thinned against interval bounds over
  the step (holding propensities fixed biased them 0.03–0.05 SD with growth and forcing); leaps evaluate
  time-dependent laws at the midpoint. Output adds `leaps`, `ssa_steps`, `retries`. Known: explicit leaps lag a
  target that grows with V (large-count growing Hill model: 0.70 SD at eps 0.03, 0.25 at 0.01), and carry the
  usual eps bias at 10⁴ molecules (SBML suite 5, 23: up to 0.93 SD at eps 0.03, 0.04 at 0.003); the
  supervisor's bias check measures it on every run.
- **Mode 3: operator splitting on IR lattices** (W6; the supervisor's split_cpu; args
  `T n seed 0 100 100 3 0.1 dt 0 threads`). The IR comes from compiler/lattice.py `on_lattice` (one compartment
  expanded into voxels; the hops are first-order mass action marked by an optional `hops` line; a `voxels` line
  gives each species' voxel). Strang steps D(h/2) R(h) D(h/2) with h ≤ dt: R is the exact RSSA path (θ = 0)
  on every non-hop reaction, so the voxels keep growth and division, rational and time-dependent laws, events,
  observables and the grid; D moves molecules per source species by binomials (leavers ~ Bin(n, Σ q_l),
  q_l = 1 − exp(−k_l h), then sequential binomials over the links; spatial_os.c's sampler). Steps end at grid
  times, time events, divisions and T; at a boundary the previous step's second half runs first, then state
  events, divisions, events and records, then the next step's first half. Output adds `hops_per_traj`,
  `binomial_draws_per_traj`, `normal_approx_draws`. On spatial_os.c's 4³ binding harness it agrees with
  spatial_os.c (events, hops and draws identical at 10³ copies; two-sample z rms 0.99) and with exact RSSA on
  the expanded network ([w6_check.py](w6_check.py)).
- Checks ([w3_check.py](w3_check.py)): every feature on rssa_cpu, hybrid_cpu, jump_cpu and tauleap_cpu against
  an exact reference (CME, Poisson closed forms) or ir_ref; the SBML Test Suite's stochastic cases 1–100 on
  their full grids ([w3_suite.py](w3_suite.py)); COPASI on the same SBML files ([w3_copasi.py](w3_copasi.py)).

## For the hardware

A Design B lane plus a hybrid needs a **CLE unit** next to the lane: about 11 fast reactions with a Gaussian source for
BCR, stepping about 2.7 times per slow event. The ARM cannot keep up.
- An A9 step of 11 reactions with Box–Muller is about 1 µs, so about 6 ms per BCR trajectory.
- The lane's 2,000 exact events take about 20 µs.

Since software alone gains 40× on BCR, the cheaper first step is the hybrid on the host CPU, or on the ARM for small
ensembles, before any CLE RTL. The decision rule from the flux measurement holds:
- net share of a few percent at high copy numbers (BCR) → hybrid;
- net share ≥ 30% (egfr_net, multistate) → exact Design B.

Caveats:
- One time window per model (BCR T = 1, egfr T = 10).
- Accuracy is from moments over 1,000 trajectories, not distributions.
- θ and FMIN were not tuned per model beyond the two values shown.
