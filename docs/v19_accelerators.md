# Where system v19 can use the GPU and FPGA

**Recommendation.** Keep the stopping decision, bias test and fallback
policy in the supervisor. First allow a single exact CUDA engine to supply
a large reference or production batch. Prototype the hybrid on CUDA only
for models with reusable fast transitions. On the ZC706, start with
bounded final-time ensembles on the existing 10G interface. Defer a
general MFK datapath.

These are feasibility checks against the existing builds, with no changes
to production routing. The [supervisor](../ssafpga/supervise.py) currently
selects CPU engines for both v19 options. The [study](../study/v19_ports.py)
calls the engines and protocol directly, then applies the production
`StopRule.observe` and `_bias_check` methods on the host.

## Exact trajectories for production, validation or fallback

The [competition model](../study/v19_supervisor.py) has a fast conversion
and a competing pair reaction. The larger initial population increases
the fast workload while keeping the initial slow hazard similar.
The CPU used 20 threads on a Core Ultra 7 265K. The RTX 4060 Ti ran
the double-precision CUDA IR direct method. Each entry is a median of
three elapsed times for the exact engine, including its process startup,
transfers and result collection. A timing repeat uses the same seed and
does not add independent evidence. Timings exclude planning and hybrid
production.

| Initial A | Trajectories | Output times | CPU RSSA | CUDA SSA | ZC706 W7 v21 |
|---:|---:|---|---:|---:|---:|
| 128 | 1,000 | 1 | 12.6 ms | 138.3 ms | 132.0 ms |
| 100,000 | 1,000 | 1 | 211.3 ms | 319.1 ms | 1,270.9 ms |
| 128 | 1,000 | 0.4, 1 | 13.0 ms | 138.8 ms | unavailable |
| 128 | 2,048 | 0.4, 1 | 13.2 ms | 137.3 ms | unavailable |
| 100,000 | 1,000 | 0.4, 1 | 220.4 ms | 315.4 ms | unavailable |
| 100,000 | 2,048 | 0.4, 1 | 450.8 ms | 320.6 ms | unavailable |
| 100,000 | 8,192 | 0.4, 1 | 1,764.4 ms | 460.4 ms | unavailable |

The board used the idle, already configured W7 v21 image `55C10101`,
with one 10G job per group of up to 16 paths. The table includes UDP
and host moment reduction. The one-time upload took 2.3–2.5 ms per
competition model and is separate. These tiny networks would normally
route to a direct-lane image. The probe deliberately used the installed
DDR image to test its interface. No other board build was timed.

For the larger two-time problem, CUDA beat the 20-thread CPU by 1.41×
at 2,048 paths and 3.83× at 8,192. CPU won at the default 1,000-path
reference size. The [earlier v19 comparison](mfk_hybrid.md#supervisor-decisions-and-cost)
used a single CPU worker. The much faster exact alternatives here change
the decision for this workload. Prefer exact execution when it already
beats the hybrid including its independent reference. Do not hard-code a
trajectory threshold from two models.

**Bias decisions.** The reference comparisons used 1,000 exact trajectories
(seed 49) against 2,048 CPU hybrid trajectories (seed 23), checking means
and variances with the study's deliberately loose 0.4 tolerance. Both
CPU and CUDA references passed on both grids for each initial population.
The terminal-only W7 reference passed at 100,000. At 128 the maximum
relative variance gap was 0.199, with a simultaneous upper endpoint of
0.423. That is **unresolved**. Preserve this outcome and use the normal
fallback policy. Bit-level agreement with C tests implementation fidelity.
It does not establish statistical equivalence or remove quantization error.

## Statistical stopping

For eight molecules decaying at unit rate, the known terminal mean is
`8/e`. All engines' intervals covered that value. Each experiment used
one backend throughout. Times below are single calls to the measurement
loop, including the launches and reductions for all three looks.

| Tolerance, cap | Decision on all three | CPU | CUDA | W7 over 10G |
|---|---|---:|---:|---:|
| 0.3, 8,192 | reached at 1,024 after 256, 512, 1,024 | 35 ms | 383 ms | 193 ms |
| 0.001, 75 | unresolved after 32, 64, 75 | 33 ms | 392 ms | 10 ms |

- **CUDA.** [SSA IR](../stage0/cuda/ssa_ir.cu) already returns the
  required group moments and uses Philox by trajectory. Use a distinct
  seed per look or a persistent worker with a validated global stream
  offset. Use the same double IR path for terminal-only validation.
  The ordinary single-time dispatch can select a separate float32 kernel.
  Process and context startup dominate small batches. Keep CPU routing
  for cheap looks. A persistent CUDA process, resident model and device
  reduction are the first latency improvements to test.
- **W7 DDR.** [The 10G command](../ssafpga/ddr.py) accepts 1–16 slots.
  The 75-path trial finished with 11 slots, and 1,000 paths finished
  with eight. [BoardB](../ssafpga/engines.py) currently requests 16 every
  time. A stopping adapter can send the remainder and advance `first` by
  the consumed stream count. It must reject invalid counts, overflow,
  partial results and unconfirmed replays. No RTL change is required for
  that path. For large species sets, consider returning count, mean and
  M2 for selected outputs from the ARM instead of all populations.
- **Direct lanes.** [Design A timeline mode](board_tier1.md) already
  returns grouped grid moments. It starts 64 slots per active lane and
  the current 10G wrapper requests at least one refill per lane, so the
  smallest job returns 65 paths per lane. Predeclare an achievable schedule and verify per-time
  counts, flags and stream accounting. Reject incompatible caps or
  select another backend before sampling. A W7 terminal sample cannot
  fill a missing time point. Approximate splitting and tau leaps cannot
  supply exact checks.

In production, require guaranteed trajectory support for [stopping](stopping.md).
The intervals address Monte Carlo error for the simulated process. Before
advertising nominal coverage on accelerators, repeat known-distribution
and rare-event coverage tests across independent seeds, including W7
shared-bound updates. Check finite-precision effects separately. The
two stopping trials on the board demonstrate the control path only.

## Adaptive hybrid execution

The [CPU hybrid](../ssafpga/mfk_hybrid.py) selects fast linear channels
per trajectory, predicts slow hazards using conditional covariance, halves
steps if needed, samples integer transitions and reclassifies. A fixed
split kernel cannot implement all of these steps without changes.

1. **CUDA prototype.** Keep transition matrix construction on the CPU
   initially. In the two-time tests only four matrix exponentials served
   14,246 and 18,432 fast steps respectively. The smaller case repartitioned
   1,981 times. The larger had zero repartitions. Measure reuse on more
   networks before assuming this pattern holds. Cache transitions by
   actual partition and step size. Keep populations and RNG state on the
   device, group paths sharing a transition, and use direct SSA for
   unsupported partitions. Preserve the output grid and independent
   stream identity as paths move between groups.
2. **Reduce per-path storage.** If `Q` is the surviving-species part
   of the transition matrix, the CPU formula gives
   `C[i,j] = (i == j) * mean[i] − sum_k Q[i,k] Q[j,k] x[k]`.
   Compute only the entries used by slow pair hazards. A full 64 × 64
   double covariance costs 32 KiB per trajectory. Sample Poisson arrivals
   and multinomial transfers with a validated discrete sampler. The
   existing spatial CUDA `binom_s` uses a normal approximation for large
   means. Reusing it would change the transition law.
3. **FPGA.** The current W7 lane accelerates individual proposals,
   acceptance and bound repair. A general adaptive flow would need a
   new state transition and sampling engine, partition control and
   support for intermediate observations. The [routed image](w7_ddr_quad.md)
   uses 507.5 of 545 BRAM tiles and has 0.140 ns setup slack. Avoid a
   full port until a workload shows a benefit over exact CUDA and CPU.
   A separate image for repeated fixed linear transitions is the narrower
   option if measurements later justify it.

## Reproduction

From the repository root with the CPU and CUDA tools built, run the first
command. The second requires an idle W7 v21 DDR server already on 10G and
the lane B C reference. It stages synthetic models in volatile memory.
It does not program the board or control its power.

```powershell
$env:OPENBLAS_NUM_THREADS = "1"
python -m study.v19_ports
python -m study.v19_ports --board
```

[Host and GPU data](../study/results/v19_ports_host.json) include all
timing repeats and transition counts. [Board data](../study/results/v19_ports_board.json)
cover 447 jobs and 7,099 returned trajectories including timing repeats.
Every terminal population and accepted-event total matched the fixed-point
C model for the same streams and group widths. No UDP retries or
recalibrations were recorded. The study measured latency only.
