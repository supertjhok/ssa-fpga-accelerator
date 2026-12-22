# Adaptive MFK–SSA on CUDA

**Use the hybrid for large ensembles when the accuracy check is affordable.**
On the two-reaction competition model at 32,768 paths, a checked run took
225 ms at tolerance 0.40 and 534 ms at 0.10 with a larger predeclared
reference sample. Persistent exact CUDA took 1.21 s. At 0.05, exact CUDA
was faster and used less energy.

## Running it

Build [both CUDA workers](../stage0/cuda/build.bat) with the VS 2022
Build Tools and CUDA toolkit. The checked-in command targets `sm_89`.
CPU remains the default hybrid. The following command selects the GPU
for production and restricts the independent reference to exact CUDA.

```powershell
.\stage0\cuda\build.bat
python -m ssafpga supervise study/v19_competition.net 1 --mfk-ssa --mfk-device gpu --devices gpu --accuracy .1 --check-power .95 --order 2 -n 32768
```

```python
from ssafpga import Preferences, Session

prefs = Preferences(mfk_ssa=True, mfk_device="gpu", devices=("gpu",),
                    accuracy=.1, check_power=.95, order=2, n=32768)
with Session("study/v19_competition.net", 1., prefs) as session:
    result = session.run(101)
    print(result.bias_check["status"], result.bias_check.get("fallback_used", False))
    print(result.provenance["engines"])
    print(result.profile["mfk_ssa"])
```

A session retains separate hybrid and exact workers. Production and checking
are sequential. The supervisor uses independent random streams, excludes
validation paths from a passing hybrid result and retains the existing
[exact fallback policy](v19_execution.md). Always inspect the decision.
An unresolved check can return an unverified approximation if fallback
is disabled or exceeds the configured cost limit. `persistent_cuda`
controls the exact worker only. Include CPU or board in `devices` to
allow other eligible references.

## Fixed-size measurements

The [measurement script](../study/cuda_mfk_measure.py) ran
[the same model](../study/v19_competition.net) to time 1, starting from
100,000 A, with one terminal observation. Exact runs used a single
predeclared look at the full count. This replaces the three separate ensemble
requests in the [earlier stopping study](v19_execution.md).
Hybrid runs in this table used an accuracy limit of 0.40 and checked
the three means and variances with 1,000 independent exact trajectories
on the production device. All passed. This deliberately loose setting
shows the cost of the minimum reference budget.

| Paths | Method | First call | Warm end to end | M firings/s | Gross nJ/firing |
|---:|---|---:|---:|---:|---:|
| 4,096 | CPU RSSA, 20 threads | 832 ms | 863 ms | 300.1 | 487.8 |
| 4,096 | CPU hybrid, checked | 3,532 ms | 3,311 ms | 78.2 | 482.1 |
| 4,096 | W7 v21 exact over 10G | 5,890 ms | 6,227 ms | 41.6 | 361.3 |
| 4,096 | Persistent exact CUDA | 382 ms | 229 ms | 1,132 | 46.34 |
| 4,096 | CUDA hybrid, checked | 651 ms | 218 ms | 1,188 | 31.94 |
| 32,768 | Persistent exact CUDA | 1,375 ms | 1,210 ms | 1,712 | 38.61 |
| 32,768 | CUDA hybrid, checked | 451 ms | 225 ms | 9,223 | 4.25 |

The Core Ultra 7 265K runs the Python/SciPy hybrid on one thread and its
compiled RSSA reference on 20 threads. The GPU is a GeForce RTX 4060 Ti.
First calls include model loading, session creation, any pilot, worker
startup and JSON serialization in an already running Python process.
The W7 image was already serving with the model staged. Warm calls include
planning, execution, transfers, reduction, any checks and fallback,
logging and serialization. Medians are computed separately over three
windows. Each window contains one or more calls with different seeds.
The small GPU timing advantage at 4,096 applies to a warm session only.

**Counting work.** Every A → B contributes one B and every 2A → C
contributes one C. The sum of B+C over returned paths counts represented
reaction firings. We check A+B+2C conservation and match event counters
where available. Validation and discarded paths cost time and energy
but contribute zero returned firings. Hybrid throughput measures equivalent
physical firings. One integer draw can represent thousands of reactions.

**Production alone.** At 4,096 paths, the direct GPU hybrid returned
moments in 2.03 ms including summary serialization, equivalent to 127.8
billion firings/s at 0.273 nJ/firing. Each window averaged 1,536 calls.
The direct CPU hybrid took 3.12 s, 83.0 million firings/s and 361 nJ/firing.
These figures exclude supervisor validation. In the checked GPU path,
the exact check alone took 200 ms at both ensemble sizes. A single batch
of 1,000 exact trajectories still pays for a long sequential chain per
trajectory. At 32,768 the hybrid production step took only 8.16 ms.

**Meter boundaries.** [CPU and GPU windows](../study/results/cuda_mfk.json)
use gross RAPL package and NVML card counters respectively.
[ZC706 windows](../study/results/cuda_mfk_board.json) integrate the
GPP-3323 CH1 DC input to the entire board including ARM and memory.
The accelerator figures exclude the host. Including RAPL alongside NVML
at 32,768 gives 50.79 nJ/firing for exact and 6.49 for checked CUDA at 0.40.
These are separate measurement domains. None measures wall-plug power.

## Tolerance and reference cost

Mean tolerance is measured in reference standard deviations and variance
tolerance is relative. The supervisor uses approximate simultaneous
99% intervals. The [tighter runs](../study/results/cuda_mfk_tighter.json)
and [power-planned runs](../study/results/cuda_mfk_powered.json) set
`fallback_max=1e6` for benchmarking so every unresolved case pays for
an exact result. The normal default of 5 blocked a top-up in a preliminary
0.10 run. A power target is a sample-size planning assumption at zero bias.

| 32,768 paths | Exact check size | Warm exact fallbacks | End to end | M firings/s | nJ/firing |
|---|---:|---:|---:|---:|---:|
| 0.40 | 1,000 | 0/36 | 225 ms | 9,223 | 4.25 |
| 0.10 | 4,133 | 24/30 | 1,172 ms | 1,768 | 35.38 |
| 0.10 with `check_power=.95` | 9,555 | 1/30 | 534 ms | 3,876 | 14.22 |
| 0.05 | 26,590 | 7/9 | 1,431 ms | 1,447 | 43.39 |

The two 0.10 runs used the same production seeds. A larger initial check
avoided most exact top-ups. At 0.05 the check already consumes 81% of
a full exact ensemble. Prefer exact CUDA here.

A [separate comparison](../study/results/cuda_mfk_check.json) used 131,072
paths per method, independent seeds and times 0.4 and 1. Both initial
populations passed at 0.05. For 100,000 A the worst upper limits were
0.0291 SD for means and 3.44% for variances. For 128 A they were 0.0323 SD
and 3.74%, with 126,956 repartitions. Passing with this many samples
is compatible with unresolved checks on smaller ensembles. These tests
cover two models and two moments. They do not establish general accuracy.

## Why the FPGA trails CUDA here

The [live 10G probe](../study/results/cuda_mfk_board.json) read image
`0x55c10101`. Its [DDR scheduler](../stage2/rtl/lane_b_ddr.sv) runs
one selection pipeline at 200 MHz, interleaving 16 stochastic streams.
The [four-way search](w7_ddr_quad.md) accelerates a cold block lookup
within that pipeline. Both reactions fit in a hot block.

1. **Throughput ceiling.** Previous updates must become visible before
   the next dependent draw retires. The RTL schedules at most 16 proposals
   per 50 cycles, or 64 million proposals/s. Of 37,521,769 candidates,
   32,365,770 fired (86.26%). That predicts at most 55.2 million accepted
   events/s at this acceptance rate. The board measured 54.7 million/s
   during active runs. All candidates hit, with zero cold cycles and zero
   descriptor reads. The issue state, including padding, occupied 99.6%
   of counted cycles.
2. **Job overhead.** A 4,096-path call required 256 jobs. About 4.735 s
   of the median 6.227 s was board run time. The remaining 1.49 s includes
   host work, job setup, polling, 10G round trips and reductions. There
   were no retries or recalibrations. Even eliminating all this overhead
   would leave the single pipeline far behind thousands of independent
   CUDA trajectories.
3. **Standing power.** The loaded board drew 14.72 W over a separate
   six-second idle window and 15.02 W during the run. Its low power is
   spread over relatively few events. Exact CUDA drew 52.45 W but
   delivered 27.2 times the end-to-end throughput, using 87% less gross
   energy per firing. W7 still used about 26% less gross energy
   per firing than CPU RSSA in these domains.

For small networks, prioritize a resident multi-lane exact implementation
and larger on-board job queues. Increasing cold-search width has little
leverage on an all-hit workload. Keep W7 DDR for networks that need its
capacity. A hybrid FPGA design would also need a tested integer transition
sampler and independent validation.

## Algorithm and scope

The [kernel](../stage0/cuda/ssa_mfk.cu) assigns one Philox stream to each
trajectory. The seed uses a separate high-bit domain from supervisor
exact runs. Stream offsets survive chunking. Each window repeats the
[CPU selection and hazard tests](mfk_hybrid.md) with an additional
independence constraint. In reaction order, the fast set accepts one
exit per source, no fast destination feeding a fast source, and allows
shared sinks. Conflicting reactions remain in SSA. This avoids a dense
matrix exponential on each GPU thread and can change the CPU partition.

For conversion or death, the jump count is binomial with probability
`1-exp(-k h)`. Immigration uses a Poisson draw of mean `k h`. For
independent jumps J and stoichiometry S, the predicted population has
mean `x + S E[J]` and covariance `S Var[J] Sᵀ`. Only entries needed by
slow propensities are computed, including factorial corrections for dimers.
The integer sampler uses a flat envelope about the mode and geometric
tails bounded by successive probability ratios. It evaluates acceptance
in log space with double precision and 32-bit open uniform draws.
Mixed windows use SSA for half a step on either side of the fast draw.
The error test can halve a window or switch to up to eight exact events.

The prototype accepts plain nonspatial mass action through order two,
up to 16 species, 32 reactions, 128 observation times and counts through
100 million. It rejects unsupported models. Numerical, sampler and work
limits abort the batch, if a trajectory requires more than one
million SSA events or 100,000 windows. CPU remains useful for coupled fast chains and
larger species counts. The [Python adapter](../ssafpga/cuda_mfk.py) shares
the worker protocol and returns the same grouped moments and diagnostics.

```powershell
python -m pytest tests/test_cuda_mfk.py tests/test_cuda_worker.py -q
python -m study.cuda_mfk_check
python -m study.cuda_mfk_measure
python -m study.cuda_mfk_measure --tighter
python -m study.cuda_mfk_measure --powered
python -m study.cuda_mfk_measure --board
```

The board command needs an idle W7 v21 server and GPP-3323 CH1. It stages
the model over 10G and leaves the image and supply settings unchanged.
