# W7 v19 concurrent repair reads

Image `55BF0101` and server 19 keep the [v18 memory layout](w7_ddr_wide.md#storage)
and 200 MHz lane. Capacity remains 61,440 reactions, 2,048 species, 128
blocks and 16 streams. The first 24,576 repair records and all mutable
masses stay on chip. Models that fit this prefix have no external repair
records to prefetch.

## How the repair pipeline works

The FPGA updates a bound by walking a row of dependency indices, then
recomputing the mass of each affected reaction. Each PL DDR3 payload
holds 16 indices or two immutable repair records. On v18 a repair
record fetch had to wait for the dependency reads to finish. Only one
repair record line could be outstanding.

The [v19 RTL](../stage2/rtl/lane_b_ddr_repair.sv) starts a second cursor
during the population scan. It can examine up to eight dependency entries
ahead of the next update. This range always fits in the existing two
16-index buffers. The current buffer remains reserved until its final
update issues. The second cursor stops at the end of the row.

1. Each decoded index adds a two-bit entry to an eight-entry FIFO. One
   bit selects the lower or upper record. The other says whether this
   update consumes a new DDR reply. Consecutive external indices that
   share a line reuse the last consumed pair.
2. A four-entry FIFO tracks the reply type for every issued DDR read.
   Dependency and repair reads share four credits. A dependency request
   wins when both are ready. The bridge checks each returned line before
   the data can affect a successful job.
3. An eight-line FIFO holds repair data in request order. Every new line
   already has an entry reserved in the first FIFO, so it cannot overrun
   the receiver. The update cursor advances in the original dependency
   order and retains the six-clock minimum spacing between mass updates.

The proposal engine, random streams, residency policy and thermal recovery
use the v18 design. During a fault the lane remains busy until outstanding
reads drain. The next launch clears the queues and the saved pair.

## Counters

The reply extends the v18 header from 30 to 33 words. The fields below
appear in the direct result and in each public `chunks[].w7.dram[]` entry.

| GP0 word | Reply offset | Python field | Meaning |
|---:|---:|---|---|
| 145 | 30 | `peak_metadata_reads` | Maximum simultaneous external repair line reads, from 0 to 4 |
| 146 | 31 | `mixed_reads` | Dependency or repair reads started with a read of the other type outstanding |
| 147 | 32 | `metadata_stall_cycles` | Cycles when an update was due and its decoded entry needed a reply that had yet to arrive |

Stall cycles count a subset of service time. They exclude the normal
spacing between updates, time before an index is decoded and the time
spent draining the pipeline. Divide by 200 million for seconds. These
32-bit counters reset on each launch.

## ZC706 results over 10G

Measured 2026-12-22 on the same ZC706 with Vivado idle. Each pair is
**v18 / v19**. Both versions ran the same compiled layouts, seeds,
horizons, stream counts and pins. The direct runs matched the deferred C
reference for all final counts, selections, candidates, events, scans,
updates and barriers. Both images made the same number of dependency,
repair and descriptor reads. The improvement comes from overlapping
traffic.

The repair timer covers bound service, including the population scan and
drain. The FPGA column includes repair. Staged throughput counts accepted
events per second over a direct host call including setup and transfers,
with the model already uploaded. First and repeat times run through JSON
serialization. Each case starts with a private empty host cache. Direct
tests force an upload on the first call. The public tests reused a staged
model. Session repeats skip file loading. Python startup, programming and
C validation are outside the timers. First calls are single observations.
Every other column uses repeat medians. One UDP retry on v19 adaptive
BCR was retained.

| Workload | Repeats | Repair ms | FPGA ms | Staged M/s | First s | Repeat ms |
|---|---:|---:|---:|---:|---:|---:|
| bcr | 12 | 1.357 / 1.358 | 87.356 / 87.358 | 43.817 / 42.880 | 2.081 / 2.408 | 168.57 / 176.31 |
| supervisor | 8 | 1.357 / 1.358 | 87.356 / 87.358 | — | 3.770 / 4.016 | 203.35 / 206.14 |
| session | 8 | 1.357 / 1.358 | 87.356 / 87.358 | — | 3.784 / 3.775 | 114.94 / 117.29 |
| none | 6 | 1.357 / 1.359 | 681.432 / 681.336 | 6.388 / 6.406 | 2.681 / 2.747 | 762.59 / 761.74 |
| one | 8 | 1.357 / 1.359 | 163.527 / 163.525 | 25.270 / 25.077 | 2.204 / 2.177 | 245.58 / 247.07 |
| two | 8 | 1.357 / 1.358 | 93.876 / 93.877 | 41.299 / 41.353 | 2.075 / 2.099 | 174.78 / 177.29 |
| egfr | 6 | 0.138 / 0.139 | 10.779 / 10.779 | 19.220 / 18.783 | 0.705 / 0.731 | 35.60 / 36.21 |
| multi | 6 | 2.320 / 2.334 | 23.290 / 23.304 | 15.795 / 16.048 | 0.579 / 0.598 | 42.68 / 42.99 |
| five | 8 | 0.000 / 0.000 | 25.707 / 25.707 | 56.632 / 59.172 | 0.962 / 0.985 | 71.62 / 69.99 |
| four | 8 | 0.000 / 0.000 | 153.308 / 153.299 | 10.503 / 10.424 | 1.103 / 1.127 | 197.92 / 201.31 |
| repair | 8 | 15.256 / 15.257 | 20.882 / 20.882 | 12.370 / 11.652 | 0.945 / 0.948 | 61.20 / 64.17 |
| mixed | 12 | 3.548 / 1.977 | 11.814 / 10.243 | 3.066 / 3.372 | 1.311 / 1.360 | 85.76 / 85.17 |
| decay40 | 12 | 8.429 / 3.713 | 51.531 / 46.813 | 3.640 / 3.929 | 1.535 / 1.546 | 139.42 / 136.80 |
| repair60 | 12 | 27.002 / 9.309 | 32.367 / 14.674 | 8.348 / 16.341 | 1.965 / 2.008 | 142.82 / 129.88 |
| stride60 | 12 | 69.017 / 22.697 | 80.292 / 33.971 | 0.436 / 0.905 | 2.658 / 2.624 | 210.05 / 168.03 |
| decay60 | 12 | 27.001 / 9.310 | 100.108 / 82.415 | 2.698 / 3.235 | 2.051 / 2.092 | 223.93 / 210.34 |
| supervisor60 | 8 | 27.002 / 9.311 | 100.108 / 82.416 | — | 5.753 / 5.708 | 2263.21 / 2198.78 |
| session60 | 8 | 27.001 / 9.314 | 100.108 / 82.418 | — | 5.597 / 5.718 | 124.22 / 104.33 |

The first six rows use BCR at T = 0.1 with 16 streams and seed 73.
`none`, `one` and `two` force pin counts. The first three use adaptive
residency, which served all 5,473,684 proposals from four blocks and
accepted 4,428,967 events. BCR fits below the 24,576-record threshold.
Its FPGA time was essentially flat. Its staged rate fell 2.1% in this
comparison. The fully local `repair` control also had unchanged FPGA
time and a 5.8% lower staged rate. Small host differences should be
interpreted cautiously given the short repeat series.

### Where prefetch helps

The [synthetic inputs](../stage3/w7_memory_cases.py) separate repair
traffic from descriptor misses. All three full-width models below have
61,440 reactions. Each result uses 16 streams and seed 73.

* [repair60](../study/results/w7_prefetch_19_repair60.json) concentrates
  the decay rate in one resident block. The remaining zero-rate channels
  still need repair. There were no descriptor misses. Repair time fell
  from 27.002 to 9.309 ms and staged throughput rose **1.96×**. With
  307,200 updates spaced six clocks apart the issue time alone is
  9.216 ms at 200 MHz.
* [decay60](../study/results/w7_prefetch_19_decay60.json) spreads that
  rate over all 15 blocks. It also had 294,427 events, 307,200 updates and
  92,160 external repair reads. The first repeat spent another 60.32 ms
  on cold selection for 227,186 descriptor misses. Staged throughput rose
  **19.9%** and repeat file-to-JSON time fell from 223.93 to 210.34 ms.
  The first file-to-JSON call took slightly longer on v19.
* [stride60](../study/results/w7_prefetch_19_stride60.json) alternates
  two second-order reactions. The common reactant visits every record,
  while the two other rows use opposite halves of each pair. Fetching
  258,048 lines for 675,840 updates exercised the four-credit limit.
  Service fell from 69.017 to 22.697 ms, a **3.04×** speedup. Staged
  throughput rose **2.07×** and repeat latency fell 20.0%. This is a
  stress case. Results will vary with dependency patterns.

### Separate supervisor measurement

On the full-width decay test, the supervisor spent a median 2.029 s
in analysis for a v19 board run lasting 82.416 ms. The process was
starting a new advisory MFK solve even when the logged rate for the
same model, image and width already determined the plan.

The [supervisor](../ssafpga/supervise.py) now uses a finite, nonnegative
measured event count when the DDR engine is the sole eligible engine and
the single-lane log entry matches. Cold planning and multi-engine
comparisons keep the existing MFK path. Session estimates and MFK
partitioning are unchanged. The profile identifies the source with
`event_hint_source` when it provides an event hint.

The paired `supervisor60` row above used the earlier host behavior on both
images. The benchmark option `--repeat-mfk` reproduces that control.
On the same v19 image the [updated host](../study/results/w7_prefetch_19_host60.json)
took 5.637 s on the first call. The median of eight repeats was
**268.78 ms**, compared with [2,198.78 ms](../study/results/w7_prefetch_19_supervisor60.json)
before the change. Analysis fell to 101.22 ms. This **8.18×** host
speedup is separate from the FPGA comparison. The reusable session
remained fastest at 104.33 ms on v19.

### Verification

* Vivado 2026.1 routed all 93,948 nets with 0.060 ns setup and 0.017 ns
  hold slack. All six bus skew checks and the 439-RAM write-enable audit
  passed. The network MMCM still uses the inherited clock routing override
  with warning `Place 30-575`. The implementation uses 47,461 LUTs and
  50,461 registers, up 772 LUTs and 127 registers from v18. Utilization
  remains 500 of 545 block RAM tiles and 86 DSPs.
* XSim passed 18,673 transactions and rejected four corrupted reads,
  including an external record with later requests outstanding. The
  long-row test checked the decoded records against the original memory
  and exercised all four credits. The seven older DDR variants also passed.
* [Board checks and tested hashes](../study/results/w7_ddr_prefetch_bcr16.json)
  cover all 128 blocks, 245,760 dependency entries, all 64,512 protected
  lines and 2,048 species. Programming and ARM startup took 65.12 s.
  Simulation, model transfers, telemetry and readback used 10G UDP.
  Forced recalibration took 734 ms. The archive is `img_w7_ddr_prefetch_net`.
* [v18](../study/results/w7_prefetch_18_stress.json) and
  [v19](../study/results/w7_prefetch_19_stress.json) each passed 90 runs
  across six models, three seeds and five residency choices. All 301,920
  final counts matched C on each release. A 3.076 °C drift on v19 triggered
  an automatic recalibration before launch. The [slot sweep](../study/results/w7_prefetch_19_slots.json)
  checked another 152,592 counts per release across all 16 stream counts.
  The [asynchronous session](../study/results/w7_prefetch_19_async.json)
  recovered from staging a different model between calls. The maximum
  absolute mean or variance error across public tests was below 4.83 × 10⁻⁹.


## Reproduction

Follow the [v16 tool and IP setup](w7_ddr_pipe.md#reproduction) in a new
`stage3/build/img_w7_ddr_prefetch_net` directory. Pass
`-tclargs 1 2 1 61440 0 10` to `stage3/synth/build_image.tcl`. Check
the final setup, hold, skew, routing and W7 RAM reports before loading
a new image. Build the ARM server from the repository root.

```powershell
python stage2/sim_w7_ddr.py --prefetch
./stage3/arm/build_ssab.ps1 -Prefetch
```

With the verified v18 release serving over 10G, collect the baseline
before switching images. The measurement script launches each case in
a separate process and generates synthetic inputs outside the timers.
Use a fresh output folder to keep the recorded results intact.

```powershell
$out = "stage3/build/v19_comparison"
python study/w7_prefetch.py $out --measure 18
python stage3/run_w7_ddr.py --prefetch --slots 16 --repeats 4 --audit-seeds 79 89 --check-capacity --load --output "$out/board.json"
python stage3/w7_memory_cases.py --prefetch --verify "$out/stress.json"
python stage3/w7_memory_cases.py --prefetch --sweep --verify "$out/slots.json"
```

After archiving the tested bitstream with its matching ELF, run

```powershell
python stage3/w7_memory_cases.py --prefetch --session --verify "$out/async.json"
python study/w7_prefetch.py $out --measure 19
python study/w7_prefetch.py $out
```

The stress, slot and asynchronous checks also accept `--wide` on v18.
Run `python study/w7_prefetch.py` without arguments to compare the
saved results in `study/results`. The [comparison script](../study/w7_prefetch.py)
checks matching workload settings, events, proposals, residency,
dependency reads and repair traffic before displaying the paired timings.
