# W7 v18 concurrent cold selection and larger networks

The ZC706 image `55BE0101` and ARM server 18 run one 200 MHz lane with
16 independent trajectories. The model limit increases by **50%** from
40,960 to **61,440 reactions**. The limits of 2,048 species, 128 blocks,
4,096 reactions per block and five resident blocks are unchanged.

## How a miss overlaps the next round

The [v17 scheduler](w7_ddr_flow.md#how-rounds-overlap) could start a new
round every 50 clocks when all selections hit. One cold selection stopped
the next round at the boundary. On v18, the [scheduler](../stage2/rtl/lane_b_ddr.sv)
can retire the next round's clean prefix up to the first unresolved or
dirty slot. For example, a miss in slot 7 lets slots 0 through 6 advance
once more if clean. A miss in slot 0 still stops the next round at the
boundary. Speculative draws cannot change the random stream before retirement.

The [cold selector](../stage2/rtl/lane_b_ddr_hp.sv) starts searching during
issue. Once it identifies a group of 64 leaves, it can search another
group while the leaf stage reads the prior group's masses. A credit
covers the entire interval from starting a search through replay. With
four credits the selector can never overrun the four-entry queue holding
slot IDs, descriptor halves and acceptance masses.

The [bridge](../stage3/rtl/ssa_mig_bridge.sv) holds checked replies until
the last hot proposal has cleared the population read port. It retires
one reply at most every four clocks to protect the counts banks. All
replays finish before repair can change the shared bounds.

## Storage

Every mutable 64-bit upper mass stays in one of fifteen 4,096-entry BRAM
banks. The first six banks also hold the associated immutable repair
records (reactants, rate and tree position). For packed indices 24,576
through 61,439 the [repair unit](../stage2/rtl/lane_b_ddr_repair.sv) reads
those records from PL DDR3. This boundary follows the packed model order
and is independent of the MFK-selected descriptor pins. Moving a block into
a hot bank avoids descriptor misses. It does not relocate its repair data.

| PL DDR3 lines, inclusive | Payload per line | Maximum entries |
|---|---|---:|
| 0–30,719 | Two 128-bit reaction descriptors | 61,440 |
| 30,720–46,079 | Sixteen 16-bit dependency indices | 245,760 |
| 46,080–64,511 | Two 107-bit repair records in 128-bit fields | 36,864 |

Each 64-byte line includes a 32-byte payload and an address-tagged,
rotated, inverted copy. Full allocation uses **3.9375 MiB**. The repair
unit waits for outstanding dependency prefetches before requesting an
external record. It retains the returned pair for reuse. Adjacent
indices can share a fetch, but a scattered dependency row can require
one read per update. PS DDR retains the source tables across thermal
recalibration. The [ARM server](../stage3/arm/ssab_proposals.h) skips
the immutable copies on a warm launch.

## Counters

The 30-word reply keeps the four v17 scheduler cycle counts at offsets
23–26. Three additional 32-bit counters reset on every launch. Read them
in the direct result or in `chunks[].w7.dram[]` in supervisor output.

| GP0 word | Reply offset | Python field | Counts |
|---:|---:|---|---|
| 142 | 27 | `metadata_reads` | External repair lines requested |
| 143 | 28 | `early_searches` | Cold searches started during issue |
| 144 | 29 | `overlap_rounds` | Retirements of slot zero with a prior miss pending |

These are activity counts. Overlapped search work already falls within
the scheduler cycle totals.

## ZC706 results over 10G

Measured on 2026-12-21 on the same physical board. Each pair is **v17 / v18**.
The [comparison script](../study/w7_wide_compare.py) checks that both
versions did the same work. All rates count accepted events. The FPGA
column measures simulation only. Staged rate divides events by median
host wall time for a direct call, including setup and 10G transfers with
the model already uploaded.

First and repeat times cover file load through JSON encoding, excluding
process startup, image programming and the C reference check. Each case
starts with an empty private host cache. Direct tests force one upload.
The public supervisor reused the board model on its first call on both
images. Session creation included an upload on both. Session repeats
reuse a private snapshot and omit file loading. Both public tests use
the default idle power baseline cache. First calls are single samples.
The other columns use repeat medians. Three UDP retries on v17, including
one 320 ms staged BCR call, are retained. The v18 direct trials had none.

| Workload | Repeats | FPGA ms | Staged M/s | First s | Repeat ms |
|---|---:|---:|---:|---:|---:|
| Adaptive BCR | 12 | 87.353 / 87.356 | 43.925 / 43.749 | 2.109 / 2.118 | 173.24 / 171.54 |
| BCR supervisor | 6 | 87.353 / 87.356 | — | 4.006 / 3.776 | 203.86 / 203.57 |
| BCR session | 6 | 87.353 / 87.356 | — | 3.880 / 3.872 | 117.69 / 117.61 |
| BCR, two pins | 8 | 95.211 / 93.876 | 40.801 / 41.446 | 2.103 / 2.135 | 178.23 / 177.36 |
| BCR, one pin | 8 | 182.016 / 163.527 | 22.936 / 25.084 | 2.223 / 2.211 | 262.33 / 247.81 |
| BCR, zero pins | 4 | 827.024 / 681.439 | 5.276 / 6.395 | 2.848 / 2.692 | 911.29 / 761.89 |
| multisite2 | 4 | 23.260 / 23.289 | 15.868 / 15.924 | 0.618 / 0.587 | 42.47 / 43.00 |
| egfr_net | 4 | 10.780 / 10.779 | 18.870 / 18.734 | 0.706 / 0.712 | 34.64 / 35.82 |
| Five blocks, five pins | 6 | 25.707 / 25.707 | 59.187 / 54.712 | 0.983 / 1.004 | 69.19 / 71.86 |
| Five blocks, four pins | 6 | 208.062 / 153.307 | 7.728 / 10.358 | 1.168 / 1.125 | 255.35 / 201.20 |
| Local repair | 6 | 20.882 / 20.882 | 12.137 / 11.313 | 0.957 / 0.955 | 66.50 / 70.37 |
| Decay, 40,960 | 4 | 64.671 / 51.533 | 2.978 / 3.460 | 1.562 / 1.701 | 156.66 / 144.42 |
| Decay, 61,440 | 4 | — / 100.110 | — / 2.716 | — / 2.130 | — / 236.08 |

### When overlap helps

* BCR at T = 0.1, seed 73 and 16 streams accepted 4,428,967 of 5,473,684
  proposals. Adaptive residency selected blocks 0, 8, 3 and 6. There were
  no misses and FPGA throughput stayed at 50.7 M/s. The short fully
  resident five-block and local repair controls also had unchanged FPGA
  times, but their staged rates fell 7.6% and 6.8% in this run.
* With [one pin](../study/results/w7_wide_18_one.json), 175,748 of
  178,768 cold searches started during issue. Slot zero retired 112,338
  times while a miss was pending. The cold state fell from 72.14 to
  33.44 ms, partly offset by additional time classified as issue.
  With [zero pins](../study/results/w7_wide_18_none.json), staged throughput
  increased 21.2% over [v17](../study/results/w7_wide_17_none.json).
  The [four-pin synthetic test](../study/results/w7_wide_18_four.json)
  incurred 327,685 misses and improved staged throughput by 34.0%.
* On the [40,960-reaction decay](../study/results/w7_wide_18_decay40.json)
  24,576 external record reads increased repair time from 3.69 to
  8.44 ms. Cold waits fell from 54.52 to 33.87 ms, more than covering
  the extra repair time. The first call was slower. Repeat throughput
  including file load increased 8.5%.
* The [61,440-reaction test](../study/results/w7_wide_18_decay60.json)
  used 15 full blocks of first-order decay reactions at T = 0.02.
  It accepted 294,427 events and made 307,200 mass updates. The first
  repeat spent 60.32 ms in cold selection and 27.00 ms in service,
  including 92,160 external repair reads. End-to-end repeat throughput
  was 1.247 M/s. This model exceeds v17 capacity.

### Verification

* Vivado 2026.1 routed all 93,346 nets at 200 MHz with 0.091 ns setup
  and 0.034 ns hold slack. All six skew checks passed, as did the
  439-RAM write-enable audit. Utilization was 46,689 LUTs, 50,334
  registers, 500 of 545 block RAM tiles and 86 DSPs. The inherited
  `CLOCK_DEDICATED_ROUTE FALSE` override for the network MMCM still
  produces the `Place 30-575` warning.
* XSim passed 14,697 transactions, exercised four outstanding reads
  and rejected injected corruption in descriptor, dependency and
  external repair lines. All six previous DDR variants also passed.
* [Board validation and file hashes](../study/results/w7_ddr_wide_bcr16.json)
  include all 128 blocks, 2,048 species, 245,760 dependency entries and
  64,512 protected lines. Programming and ARM startup took 60.04 s.
  Model uploads, simulation, thermal control and readback used 10G UDP.
  The archived bundle is `img_w7_ddr_wide_net`.
* [75 stress runs](../study/results/w7_wide_18_stress.json) changed
  residency across five models and three seeds. All 301,200 final
  counts matched C. A 3.076 °C drift caused one discarded attempt,
  a 722 ms recalibration and successful replay. A separate forced
  recalibration and restore passed. Every slot count from 1 to 16
  matched C on [v17](../study/results/w7_wide_17_slots.json) and
  [v18](../study/results/w7_wide_18_slots.json), 152,592 counts each.
* The public supervisor and [asynchronous session](../study/results/w7_wide_18_async.json)
  matched reference means and variances to within 4.83 × 10⁻⁹ absolute
  error. The asynchronous test changed the staged model between calls,
  recovered it and repeated the original seed.

## Reproduction

Follow the [v16 build setup](w7_ddr_pipe.md#reproduction) using a separate
`stage3/build/img_w7_ddr_wide_net` directory and the Vivado arguments
`-tclargs 1 2 1 61440 0 9`. Check setup, hold, bus skew, route status and
the W7 RAM audit before loading. From the repository root run

```powershell
python stage2/sim_w7_ddr.py --wide
./stage3/arm/build_ssab.ps1 -Wide
python stage3/run_w7_ddr.py --wide --slots 16 --repeats 4 --audit-seeds 79 89 --check-capacity --load --output board.json
python stage3/w7_memory_cases.py --wide --verify stress.json
python stage3/w7_memory_cases.py --wide --sweep --verify slots.json
```

Archive the verified image with its matching server. Follow the
[v17 benchmark commands](w7_ddr_flow.md#reproduction) with `--wide` in
place of `--flow` for v18. Omit the two metering controls and add

```powershell
python stage3/bench_w7_ddr.py --wide --model stage3/build/w7_memory_cases/five.net --T .5 --pin-count 4 --repeats 6 --output four.json
python stage3/bench_w7_ddr.py --wide --model stage3/build/w7_memory_cases/decay40.net --T .02 --fixed --repeats 4 --output decay40.json
python stage3/bench_w7_ddr.py --wide --model stage3/build/w7_memory_cases/decay60.net --T .02 --fixed --repeats 4 --output decay60.json
```

Repeat with `--flow` on v17, excluding `decay60` which exceeds its capacity.
Name the outputs `w7_wide_17_NAME.json` and `w7_wide_18_NAME.json` using
the case names in [the comparison script](../study/w7_wide_compare.py).
Run `python study/w7_wide_compare.py FOLDER` to check the work and print
the paired table. Omit the folder to read the recorded results.
