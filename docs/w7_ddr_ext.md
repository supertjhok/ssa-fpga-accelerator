# Programmable W7 v27 on large networks

The v27 image (`55C70101`, server 27) runs the same rejection SSA as
[v26](w7_ddr_guard.md). A 10G job supplies the reactions, rates, initial
counts, time horizon, seeds, dependency graph and cache placement. The
model is never an input to synthesis. The image has one selector with
16 interleaved trajectories, five resident subtrees, 128 possible pages,
61,440 reaction addresses and 4,096 global species addresses. Each reaction
can reference up to four distinct species across its factors and changes,
with total order up to four. Populations are unsigned 24-bit values.
These limits apply independently. Old DDR releases still reject inputs
above 2,048 species, including cache hits.

## Results on the ZC706 over 10G

The same 200 MHz image ran all three networks, including the complete
58,276-reaction FcεRI model. On the two networks that fit both images,
the gain came from servicing the FPGA more efficiently. PL-only rates
fell slightly, from 48.38 to 48.25 M accepted events/s on EGFR and
from 51.19 to 51.16 M/s on BCR.

The table gives medians of five warm measurement windows, or three for
FcεRI at T=100. First-call
time is one separate file-to-JSON measurement. A window can contain
several complete calls. Each metric is summarized independently.

| Network (T) | Image | Trajectories/call | M accepted/s | Warm s/call | First s | VCCINT nJ/event | Board nJ/event |
|---|---|---:|---:|---:|---:|---:|---:|
| EGFR (1) | v26 | 256 | 40.224 | 1.316 | 2.099 | 90.13 | 361.15 |
| EGFR (1) | v27 | 256 | 45.402 | 1.166 | 2.018 | 87.45 | 330.70 |
| BCR (0.1) | v26 | 256 | 40.205 | 1.762 | 3.303 | 89.78 | 360.93 |
| BCR (0.1) | v27 | 256 | 45.200 | 1.567 | 3.183 | 88.05 | 331.97 |
| FcεRI γ2 (10) | v27 | 16 | 0.0503 | 3.049 | 8.425 | 80,205 | 315,951 |
| FcεRI γ2 (100) | v27 | 16 | 0.0382 | 142.539 | 353.362 | 107,406 | 424,398 |

EGFR has 3,749 reactions and 356 species, BCR has 24,388 and 1,122,
and FcεRI γ2 has 58,276 and 3,744. v26 cannot address the last network.
For the first three workloads on each supported image, two 16-slot comparisons against
the native C implementation checked every final population, event and
proposal totals, repair counters and page selections. EGFR and BCR
also matched across releases on accepted events and byte hashes of
all means and variances for 10 and 6 common call seeds respectively.

For FcεRI at T=100 the first call used seed 8011. Matches against C
included 5,346,870 accepted events, 1,856,934,909 proposals and all
3,744 means and sample variances (absolute and relative tolerance
1e-12). The first call included a thermal discard and replay. The
successful PL run took 174.273 s. Median warm acceptance was 0.291%.
The first warm call had 52% resident hits after feedback versus 24%
on the initial call. The seeds also differed. One warm window included
a recalibration. Pooled warm throughput was 38,022 events/s with
107.83 µJ/event on VCCINT and 426.26 µJ/event at the board input.
v27 permits up to 360 s per PL launch, versus 120 s in v26.

See the [machine-readable results](../study/results/w7_ext_report.json)
and [raw measurements](../study/results/w7_ext_raw.zip). The archive
includes the 10G job summaries, reference checks, supply samples, ARM
rail logs, image manifests, dispatch trials and implementation report
extracts. After extracting into an empty directory, run the report
tool on the subdirectories in order `v26 v27 single fc10 fc100`.
It recomputes the DC integrals and rail means, checks event denominators
and compares matched outputs. Energy figures cover warm windows only.

**Recalibration matters.** The first warm v27 EGFR call included a
PL DRAM recalibration and took 1.919 s. It remains in the data. Pooling
all warm seconds and joules, including this call, gives the following
comparison. The median gain on EGFR overstates the benefit when the
system recalibrates this frequently.

| Network | Pooled M/s v26 → v27 | VCCINT nJ/event | Board nJ/event |
|---|---:|---:|---:|
| EGFR | 40.24 → 42.41 | 90.17 → 93.47 | 361.55 → 356.95 |
| BCR | 40.22 → 45.42 | 89.83 → 87.69 | 361.85 → 329.99 |

**Gross versus incremental power.** Active VCCINT rose from about
3.62 W to 3.97 W. Subtracting the average of each run's idle brackets
gives median incremental VCCINT costs of 6.43 → 7.94 nJ/event on
EGFR and 5.76 → 7.25 on BCR. Incremental board costs were 6.91 →
9.66 and 7.69 → 8.30 nJ/event respectively. The differences between
active and idle power are small. These measurements support a reduction
in median gross energy per completed event, with no evidence of a
reduction in incremental switching energy. The rails are measured
directly, without scaling a board reading by FPGA utilization.

### How much the ARM contributes

With compression enabled but ARM batching disabled, the same v27
image delivered 41.38 M/s on EGFR and 42.37 M/s on BCR. Batching added
9.7% and 6.7% respectively. One host submission now executes all 16
groups of a 256-trajectory call in these cases. Median result data
excluding the batch framing fell from 367,232 to 105,140 bytes on EGFR
and 1,152,256 to 57,272 bytes on BCR relative to v26. Median time
outside the PL run fell from 222 to 69 ms and from 378 to 183 ms.
Core 0 is useful for coordinating launches and encoding sparse rows.
This experiment did not move the supervisor's statistical estimators
to ARM or measure ARM power separately.

### Scheduling and capacity

The 512-trajectory holdout used standalone warm probes to plan and
shuffled the execution order of the three alternatives. Times include
moment reduction and JSON serialization. The v26 runs overlapped the
v27 build, so compare alternatives within a row. The v27 trials ran
after Vivado exited.

| Network | Image | Repeats | JumpProcesses CPU s | CPU + W7 s | W7 s | Chosen |
|---|---|---:|---:|---:|---:|---|
| EGFR | v26 | 3 | 0.421 | 0.465 | 2.650 | CPU |
| BCR | v26 | 3 | 0.639 | 0.762 | 3.620 | CPU |
| EGFR | v27 | 5 | 0.381 | 0.368 | 2.340 | CPU |
| BCR | v27 | 5 | 0.563 | 0.588 | 3.203 | CPU |

All runs returned exactly 512 trajectories. The revised policy picked
the fastest median in three of four cases. It was conservative on v27
EGFR, where a 480 CPU + 32 W7 split saved 13 ms. A per-image co-run
calibration is a better next step than applying the v26 discount
universally.

On FcεRI at T=100, the initial full-horizon MFK placement pass took
1,152 s and formed 79 pages. The bounded pilot plus global addressing
took 2.37 s to plan 15 pages on the same host. Both are individual
observations during implementation. The pilot covered only 0.151 time
units and projected 56,428 firings per trajectory, versus roughly
334,000 in the C runs. It is unsuitable as an accuracy or runtime
estimate. At T=10 the actual board accepted only 0.376% of proposals
in the median window. The dominant opportunity is reducing rejections
and cold lookups on sparse networks, not additional readback compression.

### Implementation checks

Vivado 2026.1 reported setup slack +0.116 ns, hold slack +0.022 ns,
zero routing errors, six passing bus-skew checks and no always-writing
ports among the 466 RAM instances checked. The routed image uses
115,590 LUTs (52.88%), 82,606 registers, 534 of 545 BRAM tiles and
86 DSPs. XSim replayed firmware commands for FcεRI at T=1 with all
59,904 final counts matching C. The board boundary test exercised
4,096 species, 61,440 channels, 245,760 dependency edges, all 128
pages and seven outstanding reads. Forced PL DRAM recalibration and
restore passed. The release archive contains the bitstream, PS init,
ARM ELF, server version, image ID and integrity manifest.

## What changed

* **Placement.** The table loader, count banks, upper bounds, repair
  rows, deduplication bitmap, error snapshot and readback use 12-bit
  species addresses. The 128-bit proposal descriptor still fits a single
  half-line. Four addresses occupy bits 0–47, four signed byte changes
  48–79, factor selectors 80–91, repeat flags 92–95 and the unchanged
  coefficient 96–127. A repeated reactant must immediately follow its
  previous copy. The decoder reconstructs falling-factorial offsets
  from the run length. Repair records use 12 address bits, a repeat
  flag and a presence flag per factor. Compact coefficients move from
  block RAM into distributed RAM.
* **Host.** Larger models use global population addresses instead of the
  512-species ceiling of the local selectors. For these models a diagonal
  MFK pilot stops after at most 64 accepted RK45 steps. Its extrapolated
  activity only ranks partitions and initial residency. Observed proposal
  histograms refine residency. The full requested horizon, propensities
  and reaction list still go to W7. Reordering changes the mapping of
  uniform deviates to reaction identities, so a same-seed reference must
  use the same order. The [bounded layout pilot](w7_layout.md) now
  also limits work on smaller networks and counts rejected step attempts
  toward a derivative evaluation budget.
* **ARM.** A batch contains up to 16 independent 16-stream launch records
  for the same ticket and horizon. Core 0 starts the next group after
  readout, without a host round trip. The FPGA retains proposal generation,
  acceptance, random draws and bound repair. Each frame carries its
  counters and elapsed ticks. The ARM emits a nonzero mask per 32
  populations followed by those values, or packs all populations into 24
  bits each when dense. A complete 4,096 × 16 frame fits the 59,392-word
  reply area. A batch ends early when another worst-case frame would not
  fit. The host advances only by acknowledged complete groups. A thermal
  discard invalidates the entire reply and permits one identical replay
  after recalibration. Other failures propagate. The host retains sample
  grouping, statistics, uncertainty estimation and stopping decisions.
  Sending sums alone would discard information required by these APIs.
* **Supervisor.** The concurrent CPU and DDR cost model reserves host
  cores and charges a 0.65 board rate multiplier plus one service round
  for startup uncertainty. That calibration comes from v26 co-runs on this
  host at 256 and 1,024 trajectories. It is machine dependent. The
  scheduler compares adjacent whole DDR rounds, reserves integer quotas
  for two-engine execution and leaves the remainder to the CPU. Mixed
  board rates no longer overwrite standalone throughput estimates.
  The fixed-size board-only study bypasses automatic engine selection.

## Measurement protocol

The model files come from the [Catalyst PLOS Computational Biology benchmark collection](https://github.com/SciML/Catalyst_PLOS_COMPBIO_2023/tree/b850e1336a8f0fc672311d913287d2b90749f2d2/Benchmarks/Data).
The benchmark checks each file against the local manifest created by
[the source downloader](../stage0/fetch_third_party.py). It checks a conserved
component count for the statistical range and uses one terminal look,
second-order statistics and a fixed sample size. No model is truncated,
replicated or replaced with a synthetic workload. The address-limit
self-test is a separate functional test.

Each file-to-JSON time starts with empty host caches and an already
configured board. It includes model loading, planning, staging, execution,
statistics and JSON serialization. Warm windows last at least 1.45 s and
contain whole calls. Throughput divides accepted events by the complete
window, including 10G traffic. PL rate uses only accumulated run ticks.
The remainder includes setup, readback and host work. It is not an ARM
CPU-time measurement.

The GPP-3323 samples the 12 V board input. During the same calls ARM
core 1 logs the UCD90120A rails every 20 ms, bracketed with the board's
global timer. Gross VCCINT includes the PL core, BRAM and infrastructure.
It excludes other FPGA rails, including auxiliary and transceiver power.
Board input includes the PS, memories, regulators and other loads. Neither
number includes the host PC. Idle brackets allow a separate incremental
estimate. Small differences in gross energy need to be interpreted in
light of the idle level and sampling variability. The logger and image
use the debug interface for setup. All model transfers, simulation
requests, counters and population readback use the physical 10G link.

## Reproduction

Use the normal [v26 tool and board environment](w7_ddr_guard.md).
Build in a fresh `stage3/build/img_w7_ddr_ext_net` directory using the same
configurable package as v26, with `build_image.tcl -tclargs 1 2 1 61440 0 18`.
Run the v26 measurements before loading v27. Keep the raw traces for each
configuration in a separate folder.

```powershell
.\stage3\arm\build_ssab.ps1 -Ext
python stage2/sim_w7_ddr.py --ext --activity third_party/catalyst_models/fceri_gamma2.net --horizon 1 --no-saif
python study/w7_ext.py 26 stage3/build/control egfr_net BCR --check
python study/w7_dispatch.py 26 stage3/build/control --repeat 3
python stage3/run_w7_ddr.py --ext --load --archive --check-capacity --slots 16 --repeats 1 --output stage3/build/bringup27.json
python study/w7_ext.py 27 stage3/build/batched egfr_net BCR --check
python study/w7_ext.py 27 stage3/build/fc10 fceri_gamma2 --n 16 --horizon 10 --check
python study/w7_ext.py 27 stage3/build/single egfr_net BCR --single --check
python study/w7_dispatch.py 27 stage3/build/batched
python study/w7_ext.py 27 stage3/build/fc100 fceri_gamma2 --n 16 --horizon 100 --audit-first --repeat 3
python study/w7_ext_report.py stage3/build/control stage3/build/batched stage3/build/single stage3/build/fc10 stage3/build/fc100
```
