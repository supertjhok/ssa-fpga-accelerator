# W7 autonomous DDR repair and repeated runs

The v13 release `img_w7_ddr_auto_net` uses image ID `55B90101`. It keeps the
[v12 proposal pipeline](w7_design_b.md#ddr-proposal-engine) and adds a
[hardware repair controller](../stage2/rtl/lane_b_ddr_repair.sv). The board
still uses PS DDR for the complete uploaded network and the cold subtrees.
All job transfers, polling and results use 10G UDP.

## ZC706 measurements

These measurements used the physical ZC706 at 200 MHz with Vivado builds
stopped. Each cell shows a single first run or the median of four subsequent
runs with the image already serving. BCR used T = 0.1, 16 streams, seed 73,
24,388 reactions, 1,122 species and 4,428,967 accepted events. Rates below
count accepted events. The four BCR blocks were 0, 8, 3 and 6.

| BCR measurement | v12 | v13 | Throughput gain |
|---|---:|---:|---:|
| FPGA simulation including repairs | 208.718 ms | 200.618 ms | 4.0% |
| Repeated host job over 10G, model staged | 254.827 ms | 231.796 ms | 9.9% |
| First direct run from file to JSON | 3.236 s | 3.336 s | −3.0% |
| Repeated direct run from file to JSON | 2.677 s | 0.611 s | **4.38×** |
| First full supervisor run | 8.157 s | 5.388 s | 1.51× |
| Repeated full supervisor run | 6.218 s | 2.516 s | **2.47×** |

See the direct [v12](../study/results/w7_e2e_idle_12_bcr.json) and
[v13](../study/results/w7_e2e_idle_13_bcr.json) trials and the supervisor
[v12](../study/results/w7_e2e_idle_12_supervisor.json) and
[v13](../study/results/w7_e2e_idle_13_supervisor.json) trials.
The supervisor includes a 1.5 s idle power baseline on this workstation.
Its first-run cost varies with process discovery and imports, and the first
run is only one observation. The supervisor now checks a matching v13
server before enumerating Windows programming tools.

Median v13 throughput reached 22.077 M/s in simulation, 19.107 M/s at
the host for staged jobs, 7.254 M/s for repeated direct runs and 1.760 M/s
through the supervisor. Most of the direct gain came from reducing compilation
and layout time from 2.067 s to 87 ms and eliminating a repeated upload.
Reading the BCR file still took 284 ms. Median initial table setup within
repeated jobs fell from 36.1 to 18.8 ms. Loading the full dependency index
on the first job costs more than v12. No UDP retries occurred in these
direct trials. All final counts matched C. Supervisor means and variances
differed from C by at most 3.46e-9 across all 1,122 species.

The [archived image reload](../study/results/w7_ddr_auto_reload.json)
took 101.07 s, or 102.67 s including server and capacity checks. This
one-time switch is separate from the table. A [new Python process](../study/results/w7_ddr_auto_resume.json)
reused the disk cache and staged board payload without an upload. Streams
16–31 at seed 79 and 32–47 at seed 89 each matched all 17,952 reference
counts. Returning to seed 73 and streams 0–15 reproduced the original run.

### Smaller controls

These eight-stream tests force smaller blocks to exercise DDR. The supervisor
normally routes both networks to the five-lane v10 array.

| Network | Horizon | Capacity | Pins on v13 | v12 repeated direct | v13 repeated direct | Gain |
|---|---:|---:|---:|---:|---:|---:|
| egfr_net | 0.1 | 256 | 1 | [235.6 ms](../study/results/w7_e2e_idle_12_egfr.json) | [96.3 ms](../study/results/w7_e2e_idle_13_egfr.json) | 2.45× |
| multisite2 | 1 | 64 | 4 | [157.2 ms](../study/results/w7_e2e_idle_12_multi.json) | [110.7 ms](../study/results/w7_e2e_idle_13_multi.json) | 1.42× |

In a separate v13 comparison the EGFR [one-block policy](../study/results/w7_e2e_13_egfr.json)
accepted 131 misses to reduce first-job time from 41.7 to 35.7 ms relative to
[four fixed blocks](../study/results/w7_e2e_13_egfr_fixed.json). Median repeated
job time fell from 29.7 to 28.3 ms. For BCR the policy retained the same
four blocks as the [fixed control](../study/results/w7_e2e_13_fixed.json).
The main BCR gain comes from caching and repair offload.

## What persists

| Location | Reused information | Invalidation |
|---|---|---|
| Host disk | Compiled channel words, quantization, MFK plan, packed order and block sizes | Changed counts, reactions, rates, horizon, capacity or relevant implementation files |
| Host disk, per slot count | Last successful adaptive run's block selection histogram | A different program key or slot count starts with the MFK prediction |
| PS DDR | Uploaded program | Any replacement upload or board reset. The server checks length, ticket and a 128-bit content tag before starting streams. |
| FPGA | Dependency edges, repair descriptors and unchanged masses and resident trees | Reload changed blocks and changed pin assignments. A failed launch or replacement upload prevents reuse of partial state. |

All runs reinitialize populations, bounds, random streams, clocks and global
left sums. The cache holds no trajectory results. Firmware rejection 43 means
the model is absent or different. Only this pre-execution rejection permits
automatic restaging. A timeout never triggers a retry of the ensemble.

Use `SSA_MODEL_CACHE` to choose a host cache directory. The default is
`.ssa_cache/ddr` in the checkout. Set it to `off` to disable disk caching.
The packed data is length checked and checksummed, stored with JSON metadata
and atomically replaced. Use a trusted writable directory. The tag identifies
the model and does not authenticate the sender. Use an isolated board link.

## Adaptive residency

For an initial run, estimate activity with the diagonal mass fluctuation kinetics
pilot. Use the topology ranking if the pilot fails. For long runs, preserve
the four highest ranked blocks when projected replay cost exceeds the combined
fill cost by a factor of 100. This guards against MFK underpredicting proposals
for low-activity reactions. Subsequent adaptive runs use the most recent proposal
histogram, including rejected proposals, for that model and slot count.

The [host policy](../ssafpga/ddr_cache.py) estimates a fill at 1,500 µs per
subtree plus 0.8 µs per descriptor and a replay at 2.1 µs. These are estimates
from the v12 controls. It ranks blocks by the saved replay time less the fill
time, with a minimum of one and a maximum of four. When the previous
job required no cold refreshes, it also charges 0.70 µs per reaction to
change an assignment. On BCR, dropping block 6 produced just 22 misses,
but it forced a cold refresh and raised the next load from 18.8 to 35.8 ms.
Keeping all four reduced the host job time from 249.5 to 231.0 ms
([before](../study/results/w7_e2e_13_bcr_before_reuse.json) and
[after](../study/results/w7_e2e_13_bcr.json)). File parsing and scheduling
varied across the two sets, so the change was measured at the job boundary.
Explicit pin lists in
`ddr.run` bypass learning for controlled comparisons. Residency never changes
the channel order, selection residual, RNG consumption or acceptance test.

## Autonomous repair

On revisiting a dirty slot, the drained lane reads the exit logs from the
cursor in wraparound order. It ignores duplicate species, scans each live
population and applies the same 10% bounds and 24-bit saturation as C.
All 131,072 dependency addresses and all 32,768 upper masses can reside in
the fabric. The controller issues one dependent reaction every six clocks,
updates the flat mass and global tree, and patches the resident subtree when
present. It drains the rate and patch pipeline before advancing to the next
species. Arithmetic faults abort the job.

Patching a cold reaction sets a stale bit. On the first subsequent miss in
that block the ARM reads current leaf masses and rebuilds its PS DDR subtree.
It resumes the saved proposal with the original residual and acceptance draw.
There is no ARM participation in a bound repair. A workload with frequent
changes and misses in a large cold block can pay substantial synchronization
cost. The per-job counters expose that cost.

| GP0 word | Write | Read |
|---|---|---|
| 5–7 | v12 table loads | Barriers, distinct scans and dependency visits |
| 12–13 | Cold replay and species selector | Changed masses and service cycles |
| 22 | Species row with two 18-bit CSR endpoints | |
| 23 | 17-bit edge address and 15-bit reaction ID | |
| 24 | Flat reaction descriptor, location and mass | |
| 25 | Select flat reaction for cold refresh | |
| 26–27 | Acknowledge refreshed block or restore initial mass | Low and high mass words |
| 28–31 | | Stale block bitmap |

The v13 upload inserts four little-endian SHA-256 prefix words after the
offset. A launch includes the same words after the horizon. Output words
12–15 give the table reuse flag, repair cycles, number of cold subtree
refreshes and flat masses initialized. The block histogram starts at word 16.

## Reproduce

Use the [v12 build prerequisites](w7_design_b.md#reproduce-the-proposal-comparison).
The v13 build goes into a separate directory. Loading a different bundle
requires JTAG for bootstrap. Verify the old board is idle first.

```powershell
python stage2/sim_w7_ddr.py --auto
New-Item -ItemType Directory stage3/build/img_w7_ddr_auto_net
Copy-Item stage2/build/w7_ddr_auto_sim/lane_model_pkg.sv stage3/build/img_w7_ddr_auto_net
Push-Location stage3/build/img_w7_ddr_auto_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 32768 0 4
Pop-Location
./stage3/arm/build_ssab.ps1 -Autonomous
python stage3/run_w7_ddr.py --auto --slots 16 --repeats 4 --audit-seeds 79 89 --check-capacity --load --archive --output study/results/w7_ddr_auto_bcr16.json
python stage3/bench_w7_ddr.py --output study/results/w7_e2e_idle_13_bcr.json
python stage3/bench_w7_ddr.py --model egfr_net --slots 8 --capacity 256 --output study/results/w7_e2e_idle_13_egfr.json
python stage3/bench_w7_ddr.py --model multisite2 --T 1 --slots 8 --capacity 64 --output study/results/w7_e2e_idle_13_multi.json
python stage3/bench_w7_ddr.py --supervisor --output study/results/w7_e2e_idle_13_supervisor.json
```

For the v12 baseline, run the four benchmark commands with `--v12` before
switching images and use separate output files. Run the supervisor after
a different model so the first launch includes the upload. The direct benchmark forces
a first upload. Its timer spans model parsing, compilation or cache lookup,
residency selection, any upload, job execution, readback, mean and sample
variance calculation and JSON serialization. The supervisor benchmark includes
eligibility, planning, idle power measurement, scheduling, aggregation and
full result serialization. Both start in a running Python interpreter.
The timers exclude independent C checks and the optional image switch.
Each run uses seed 73. Comparing repeated timings of the same
streams isolates overhead and gives no additional independent samples.

## Implementation checks

The 200 MHz bitstream used 28,996 LUTs, 33,461 flip-flops, 484.5 of 545 BRAM
tiles and 86 DSPs. Setup slack was +0.030 ns and hold slack +0.042 ns.
All 62,362 routable nets were routed and 420 memory write-enable checks
passed. The increase from 258.5 BRAM tiles on v12 leaves 60.5 tiles free.

The XSim comparison for 1, 5 and 16 slots passed 2,864 register transactions,
364 cold replays and 20 cold subtree refreshes. The changing cold reaction
was stored at flat index 32,767 and the final CSR endpoint reached 131,072.
The legacy DDR simulation passed 4,737 transactions and 167 cold replays.

The [physical capacity check](../study/results/w7_ddr_auto_bcr16.json)
exercised 32,768 reactions, 2,048 species, 16 streams, 128 blocks and
131,072 dependency edges. The board matched C for forced cold and resident
lookups. The first upload loaded 24,388 BCR descriptors. Repeated runs
restored 8,645 masses in changed blocks. All four v13 execution modes
matched the C model for 17,952 final counts, 5,473,684 proposals, 4,428,967
accepted events, 312 barriers, 324 scans and 38,431 dependency visits.
The FPGA spent 1.340 ms repairing bounds. Two additional seed checks
(79 and 89) also matched C, including the second check's 5,901 cold lookups.

With only block 0 pinned, BCR required 178,768 replays and 120 cold subtree
refreshes. Mean 10G throughput fell from 7.218 M/s on v12 to 5.511 M/s on
v13. With four blocks the corresponding rates rose from 17.414 to 18.510 M/s
over four alternating-order runs. These include both changed and reused
assignments. See the [v12 protocol](w7_design_b.md#ddr-proposal-measurements)
for the comparison. Reducing the number of GP0 reads needed to synchronize
a cold block remains important for high-miss workloads.
