# W7 v17 continuous scheduling and supervisor latency

The ZC706 image `55BD0101` uses server 17. It keeps the [v16 memory
hierarchy](w7_ddr_pipe.md), including five resident blocks, four outstanding
reads, 40,960 reaction slots, 2,048 species and 16 independent streams.
The earlier image remains available for comparisons and rollback.

## How rounds overlap

On v16, after visiting the last slot the [scheduler](../stage2/rtl/lane_b_ddr.sv)
waits 98 cycles plus state transitions before starting the next round.
With 16 active slots and all descriptors resident this costs 116 cycles per
round. Only a fraction of the proposals become accepted events.

On v17 an uninterrupted round starts every **50 clocks**. Each active
slot gets at most one turn per round, in the original order. Even a
partial round after repair observes the spacing. The scheduler uses
the gap to overlap the next random draws and tree searches with evaluations
and writebacks that are still in flight. At 200 MHz the upper limit with
16 slots is 64 million **proposals** per second. This is a single lane.

| Clock from first issue | Action for the same slot |
|---:|---|
| 0 | Start the first draw |
| 45 | Commit its stream and time, account for a completed proposal or terminal draw |
| 50 | Start the next draw and selection speculatively |
| 92 | The preceding population update and bound exit are known |
| 95 | Allow the second draw to commit only if its slot is still clean |

The [draw pipeline](../stage2/rtl/lane_b.sv) delays RNG state, future time
and the terminal flag together. When the retiring slot has crossed its
bound, the scheduler drops that turn and every younger turn. It preserves
the cursor for repair. Only committed proposals enter the population
pipeline or count towards selections. A missed descriptor stops overlap
at the end of the round. The lane drains older work and completes ordered
DRAM replay before resuming. These barriers preserve the shared bounds,
random streams and repair order used by the deferred C implementation.

GP0 words 138–141 count issue (including spacing), drain/check,
cold search/replay and bound service cycles respectively. The server
returns them at offsets 23–26 of a 27-word header. The counters are
disjoint, reset per launch, exclude model setup and final readout,
and wrap individually at 2³² cycles (21.47 s at 200 MHz). Read
`scheduler_cycles` in a direct result or in each `chunks[].w7.dram[]`
entry returned by the supervisor.

## Supervisor changes

* The supervisor computes model properties once per execution. Plain
  BioNetGen files can skip IR construction on the board-only path.
  Reusing the rate key requires the mutable network to match the cached
  template. Direct engine probes still see in-place IR edits.
* [Session](python_api.md#repeated-ensembles) keeps a private snapshot
  and compiled W7 model across seeds. It reuses successful MFK estimates
  and replans with the current rates and available hardware. Its serial
  asynchronous API lets a caller process previous results concurrently.
* Host idle power is sampled once every 60 seconds on demand. Each
  measured run reads fresh cumulative counters. A fresh baseline per run
  and disabling host energy metering are both explicit options. Board
  energy continues to use an estimate.

## Measurement protocol

The first trial starts a new process with an empty private program cache.
Timing starts at file load and ends after result encoding. Process startup,
image programming and C validation are outside the timers. The direct
path forces one upload and encodes mean and sample variance. The public
supervisor includes analysis, planning, any metering delay, production,
standard errors and full JSON serialization. It may reuse a model already
present on the board. `--session` includes creating the snapshot on the
first call and omits file loading on repeats.

Staged throughput divides accepted events by median host wall time for
the direct board call, including setup and 10G transfers with a model
already staged. The FPGA timer covers the simulation command. First
times are single observations. Repeat times are medians.

## ZC706 results over 10G

Measured on the same physical board on 2026-12-21. BCR used 24,388
reactions, 1,122 species, T = 0.1, 16 streams and seed 73. Both images
accepted 4,428,967 of 5,473,684 proposals. The adaptive policy kept
blocks 0, 8, 3 and 6 resident and incurred zero misses on each image.
All rates below count accepted events.

| BCR metric | v16 | v17 | Speedup |
|---|---:|---:|---:|
| FPGA simulation | 200.63 ms | 87.35 ms | 2.30× |
| FPGA events/s | 22.08 M | 50.70 M | 2.30× |
| Staged 10G events/s | 20.61 M | 43.80 M | 2.13× |
| Direct file to JSON, 12 repeats | [290.11 ms](../study/results/w7_flow_16_bcr.json) | [172.17 ms](../study/results/w7_flow_17_bcr.json) | 1.69× |
| Public supervisor file to JSON, 6 repeats | [2,257.95 ms](../study/results/w7_flow_16_supervisor.json) | [210.06 ms](../study/results/w7_flow_17_supervisor.json) | 10.75× |

The four v17 cycle counters explain 87.35 ms of board time. Issue and
spacing took 85.91 ms, drain and checks took 0.089 ms, cold selection
took zero and service took 1.353 ms. The earlier image spent the same
1.353 ms on repairs. Most of the FPGA gain comes from overlapping rounds.

### Host controls

The [v17 supervisor on the v16 board](../study/results/w7_flow_16_host_supervisor.json)
reduced median repeated BCR execution from 2,258 to 325 ms. Reusing idle
power removed about 1.5 s. Repeated analysis fell from 443 to 66 ms.
Changing the hardware then reduced 325 to 210 ms. Default supervisor
end-to-end throughput rose from 1.96 to 21.08 M events/s. These gains
require repeated calls in the same process during the 60 s cache lifetime.

| Optimized Python on both releases | v16 repeat | v17 repeat | Repeats |
|---|---:|---:|---:|
| Reuse the session and power baseline | [238.10 ms](../study/results/w7_flow_16_host_session.json) | [117.27 ms](../study/results/w7_flow_17_session.json) | 6 |
| Load file each time, sample fresh idle power | [1,840.35 ms](../study/results/w7_flow_16_host_fresh.json) | [1,810.95 ms](../study/results/w7_flow_17_fresh.json) | 4 |
| Load file each time, disable host metering | [324.11 ms](../study/results/w7_flow_16_host_off.json) | [206.42 ms](../study/results/w7_flow_17_off.json) | 6 |

A v17 session sustained 37.77 M events/s through full result serialization.
Sampling fresh idle power dominates a short run. The four v17 fresh
observations ranged from 1.695 to 1.918 s, including two production calls
that took about 0.2 s longer than the other two. We kept all trials.

**First calls** vary with host and board state. The direct path took
4.691 s on v16 and 2.075 s on v17, with 4.205 and 1.731 s respectively
spent compiling and planning. The public supervisor took 5.304 and
3.765 s. Its first v16 call required thermal recalibration and table
restoration. Its first v17 call reused warm tables. First-call differences
therefore cannot be attributed to scheduling alone. With metering off,
the optimized first supervisor calls took 2.387 s on v16 and 2.177 s
on v17. Bring-up of v17 took a separate 61.83 s, followed by 3.88 s
of initial checks.

### Residency and workload sensitivity

These are direct board calls. The first two columns of measurements
show median staged throughput and repeated file-to-JSON time. For
multisite2 and egfr_net we forced the DDR path with eight streams to
isolate scheduling. The resident five-lane image is a separate option.

| Case | v16 → v17 staged (M events/s) | v16 → v17 repeat (ms) | First (s) | Repeats |
|---|---:|---:|---:|---:|
| BCR, zero pins | [5.310](../study/results/w7_flow_16_none.json) → [5.292](../study/results/w7_flow_17_none.json) | 908.05 → 908.57 | 2.953 → 2.840 | 4 |
| BCR, one pin | [17.012](../study/results/w7_flow_16_one.json) → [22.668](../study/results/w7_flow_17_one.json) | 335.07 → 266.54 | 2.454 → 2.215 | 8 |
| BCR, two pins | [20.196](../study/results/w7_flow_16_two.json) → [40.575](../study/results/w7_flow_17_two.json) | 295.03 → 179.77 | 2.390 → 2.140 | 8 |
| multisite2 | [8.467](../study/results/w7_flow_16_multi.json) → [16.307](../study/results/w7_flow_17_multi.json) | 67.85 → 41.50 | 0.701 → 0.612 | 4 |
| egfr_net | [9.978](../study/results/w7_flow_16_egfr.json) → [19.020](../study/results/w7_flow_17_egfr.json) | 50.37 → 35.06 | 0.792 → 0.718 | 4 |
| Synthetic decay | [8.878](../study/results/w7_flow_16_repair.json) → [11.984](../study/results/w7_flow_17_repair.json) | 77.43 → 66.64 | 1.032 → 0.968 | 6 |
| Synthetic five-block sources | [26.177](../study/results/w7_flow_16_five.json) → [53.705](../study/results/w7_flow_17_five.json) | 107.63 → 73.45 | 1.067 → 1.000 | 6 |

With zero pins every proposal missed. Cold lookup and replay consumed
about 685 of 827 ms on v17 and no rounds could overlap. Staged throughput
fell 0.34%. The one- and two-pin cases had 178,768 and 11,055 misses
respectively. Hiding cold lookup latency across round boundaries is
the next opportunity for those workloads.

### Implementation and checks

* Vivado met 200 MHz with +0.077 ns setup and +0.027 ns hold slack.
  All 92,062 routable nets, six bus skew checks and 447 W7 RAM checks
  passed. The route uses 46,278 LUTs, 49,654 registers, 510.5 of 545
  BRAM tiles and 86 DSPs. Timing margin remains small and the MIG
  reference clock placement warning (Place 30-575) remains.
* XSim passed 12,984 transactions, observed 50-clock slot reuse, exercised
  four outstanding reads and rejected both injected memory faults.
  The v12–v16 DDR variants also passed their existing simulations.
* The [board checks and tested file hashes](../study/results/w7_ddr_flow_bcr16.json)
  cover maximum capacity, stale command rejection, two additional BCR
  seeds and a forced recalibration in 719 ms. The archived bundle is
  `img_w7_ddr_flow_net`. Programming and ARM startup were separate.
  Model uploads, commands, temperature readings and results used 10G UDP.
* All [45 pin-change stress runs](../study/results/w7_flow_17_stress.json)
  matched C for 300,240 final counts. A natural 3.076 °C drift led to
  one discarded attempt, a 722 ms reset and successful replay.
  The [v16](../study/results/w7_flow_16_slots.json) and
  [v17](../study/results/w7_flow_17_slots.json) sweeps covered every slot
  count from 1 through 16 with alternating stream offsets 16 and 32.
  All 152,592 final counts per release matched C.
* For every matched direct trial, both releases agreed on selections,
  events, proposals, hits, misses, scans, updates and barriers. The public
  supervisor agreed with C to within 3.46 × 10⁻⁹ absolute error in means
  and variances. Separate 32-trajectory asynchronous tests on
  [v16](../study/results/w7_flow_16_async.json) and
  [v17](../study/results/w7_flow_17_async.json) also matched after staging
  another model between calls and returning to the original seed.

## Reproduction

Use the [v16 setup](w7_ddr_pipe.md#reproduction) in a new directory
`stage3/build/img_w7_ddr_flow_net`. Pass `1 2 1 40960 0 8` to
`stage3/synth/build_image.tcl`. Check timing, route status, bus skew and
the W7 RAM audit before loading a newly built image. From the repository
root run the following commands.

```powershell
python stage2/sim_w7_ddr.py --flow
./stage3/arm/build_ssab.ps1 -Flow
python stage3/run_w7_ddr.py --flow --slots 16 --repeats 4 --audit-seeds 79 89 --check-capacity --load --output board.json
python stage3/w7_memory_cases.py --flow --verify stress.json
python stage3/w7_memory_cases.py --flow --sweep --verify slots.json
```

After validating and archiving the matching release, run the comparisons.

```powershell
python stage3/bench_w7_ddr.py --flow --repeats 12 --output bcr.json
python stage3/bench_w7_ddr.py --flow --supervisor --repeats 6 --output supervisor.json
python stage3/bench_w7_ddr.py --flow --pin-count 0 --output none.json
python stage3/bench_w7_ddr.py --flow --pin-count 1 --repeats 8 --output one.json
python stage3/bench_w7_ddr.py --flow --pin-count 2 --repeats 8 --output two.json
python stage3/bench_w7_ddr.py --flow --model multisite2 --T 1 --slots 8 --capacity 64 --output multi.json
python stage3/bench_w7_ddr.py --flow --model egfr_net --T .1 --slots 8 --capacity 256 --output egfr.json
python stage3/bench_w7_ddr.py --flow --model stage3/build/w7_memory_cases/repair.net --fixed --repeats 6 --output repair.json
python stage3/bench_w7_ddr.py --flow --model stage3/build/w7_memory_cases/five.net --T .5 --fixed --repeats 6 --output five.json
python stage3/bench_w7_ddr.py --flow --session --repeats 6 --output session.json
python stage3/bench_w7_ddr.py --flow --supervisor --metering fresh --repeats 4 --output fresh.json
python stage3/bench_w7_ddr.py --flow --supervisor --metering off --repeats 6 --output off.json
python stage3/w7_memory_cases.py --flow --session --verify async.json
```

For v16, replace `--flow` with `--pipe` on the benchmark and board
scripts and omit `--flow` on `w7_memory_cases.py`. The original Python
baseline uses commit `d0409fa`. The session and metering options require
the new Python code on either board image.
