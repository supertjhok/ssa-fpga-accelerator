# System v19 on CPU, CUDA and ZC706

The supervisor now routes exact batches for [statistical stopping](stopping.md)
and [MFK–SSA validation](mfk_hybrid.md) to CPU RSSA, double-precision CUDA
SSA or a compatible ZC706 image running over 10G. Hybrid production defaults to CPU. A
[CUDA prototype](cuda_mfk.md) is available for small networks. The host makes stopping, validation
and fallback decisions.

## Measured throughput and energy

The [metered study](../study/v19_measure.py) ran the same
[competition network](../study/v19_competition.net) on a Core Ultra 7
265K with 20 threads, a GeForce RTX 4060 Ti and the physical ZC706.
The board used the existing W7 v21 image `55C10101` and ARM server 21,
with no image switch. All engines reached the requested precision at
4,096 trajectories after three looks. Each call processed approximately
259 million accepted events.

| Engine | First file to JSON | Warm execution | Warm end to end | Million events/s | Gross nJ/event | Mean power in window |
|---|---:|---:|---:|---:|---:|---:|
| CPU RSSA | 0.859 s | 0.867 s | 0.876 s | 295.5 | 515.8 | 152.4 W |
| CUDA one-shot | 1.470 s | 1.390 s | 1.399 s | 185.0 | 185.5 | 34.1 W |
| CUDA persistent | 0.778 s | 0.606 s | 0.615 s | 421.1 | 93.7 | 39.4 W |
| W7 DDR over 10G | 7.178 s | 6.383 s | 6.391 s | 40.5 | 369.3 | 15.0 W |

Persistent CUDA increased warm throughput **2.28×** and reduced GPU
energy per event **49.5%** relative to one-shot CUDA. The GPU spent
less time initializing and more time computing. For this high-activity,
two-reaction model the board drew the least power and the GPU used the
least measured device energy per event. The workload exercises the DDR
interface on a problem small enough for direct lanes. These results do
not establish a ranking for larger networks or other FPGA images.

**Measurement boundaries**

- First call starts before loading the file into a new `Session` in an
  already running Python process. It includes planning, device preparation,
  execution, statistics, logging and JSON serialization. Libraries and
  hardware may already be warm. Tool builds, device programming, opening
  the external meter and process shutdown are outside the window.
- Warm execution is `Result.wall_s`, including the exact calls and interim
  decisions. Warm end-to-end measurements use the same session and include
  planning, preparation, execution, result construction, logging and JSON.
  Throughput and energy use this full warm window. Each column is the
  median of three windows. CPU and GPU windows contain four calls each.
  Board windows contain one call each. The three warm window starting
  seeds are 101, 105 and 109. CPU and GPU calls increment within a window.
- Energy is gross with no idle subtraction. CPU uses the Windows RAPL
  package counter. GPU uses the NVML card counter. FPGA uses the GPP-3323
  CH1 DC input to the entire ZC706, including the ARM and memory. These
  domains differ. Host orchestration power is excluded for accelerators.
  No whole-PC or wall-plug efficiency is inferred.
- [Raw windows](../study/results/v19_metered.json) retain counter readings,
  CH1 timestamps, volts, amps, watts and all per-call metrics. The three
  warm board windows had maximum sample gaps below 127 ms and no UDP
  retries or recalibrations. Voltage and current limits were unchanged.

**Correctness checks**

The model starts at `(A,B,C) = (100000,0,0)` with `A → B` and `2A → C`.
The terminal time is 1. The 95% simultaneous mean tolerance is 500
counts, chosen to exercise repeated looks, with a first batch of 1,024
and a cap of 8,192. This absolute target is loose for rare C. No separate
relative precision claim is made for it. All runs conserved `A+B+2C` and
satisfied `events = sum(B+C)` over trajectories. The C RSSA executable
now reports an integer accepted-event total to avoid rounding a printed
per-trajectory average. Every warm CUDA request had the same counts,
means, variances and decisions with and without worker reuse. A separate
C replay of FPGA seed 101 checked all 256 groups, matching the aggregate
means, variances and 258,920,540 accepted events. Replay time and power
are outside the measurement.

## Selecting exact work

The [cost model](../ssafpga/v19_cost.py) ranks compatible engines before
sampling. It accounts for startup, warm devices, CPU thread count, CUDA
occupancy, the grid, W7 job size and compatible logged rates. Prior
estimates come from the [feasibility measurements](v19_accelerators.md).
Estimated energy uses the supervisor's power model and compatible measured
busy power where available. Predictions are planning estimates. They can
differ materially from device counter measurements. The speed versus
energy weight and predicted feasibility affect ranking. If every estimate
misses a limit the plan records this and still runs the best available
choice. The stopping trajectory cap is enforced independently.

- Stopping prices the full predeclared schedule. One backend executes
  the entire ensemble without pilots, padding or a change of estimator.
  See `result.profile["exact_costs"]` for estimates and candidate order.
- Hybrid production requires the selected CPU or GPU in `devices`. Its exact check uses the
  predeclared validation budget and looks. If fallback is needed, the
  supervisor compares adding paths on that backend with starting an
  independent full ensemble elsewhere. Switching discards the reference
  from the returned moments. Work and time are retained in the report.
  The configured fallback cost limit still applies.
- A GPU worker keeps the model and context across calls. Use a context
  manager to bound its lifetime. With the exact worker unavailable, the exact solver
  can use the one-shot double IR executable. A failed submitted batch
  propagates an error. The [10G adapter](v19_board.md) requires an idle supported server and
  terminal counts. Its image policy accounts for the cost of switching releases.

The [live routing study](../study/v19_routing.py) used time-only scoring
and seed 23. [Recorded decisions](../study/results/v19_routing.json) show
the following outcomes.

| Hybrid paths | Tolerance | Exact reference | Decision | Returned ensemble |
|---:|---:|---|---|---|
| 4,096 | 0.20 | 1,183 CPU | unresolved | 4,096 fresh CUDA paths |
| 2,048 | 0.11 | 2,048 CUDA | unresolved | reused all 2,048 exact CUDA paths |
| 2,048 | 0.40 | 1,000 W7, forced | pass | 2,048 hybrid paths |

In the first case the remaining 2,913 CPU paths were estimated at 0.626 s
versus 0.340 s for a fresh GPU ensemble. The separate board cap test
returned unresolved at exactly 75 trajectories, with batches of 32, 32
and 11 starting at stream offsets 0, 32 and 64.

## Running the studies

Build [the CUDA worker](cuda_worker.md), the CPU RSSA tool and the
lane B C reference. For the metered run use the Windows host with both
energy counters, USB CH1 and an idle W7 v21 server. The scripts submit
synthetic models over 10G and overwrite their corresponding study JSON.

```powershell
gcc -O3 -fopenmp study/hybrid.c -o study/hybrid.exe -lm
$env:OPENBLAS_NUM_THREADS = "1"
python -m study.v19_measure
python -m study.v19_routing
```

To run one unmetered session from the CLI, substitute `cpu`, `gpu` or
`board` for the device, or omit `--devices gpu` for automatic selection.
Use `--no-persistent-cuda` for the one-shot comparison.

```powershell
ssafpga supervise study/v19_competition.net 1 --devices gpu --stop-atol 500 --stop-batch 1024 -n 8192 --order 2 --metering off
```
