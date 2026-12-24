# W7 v39 incremental selector and population restoration

On the ZC706 over 10G, the largest model, FcεRI Gamma 2 (58,276
reactions), ran a two-rate trial in **0.9689 s versus 0.9918 s** on
v38. This is a **2.36%** increase in end-to-end throughput. Repeating
the unchanged model was essentially flat. The largest gains were on
Lu and Jia, where setup accounts for a much larger fraction of each
short trajectory group.

v39 is an opt-in general-purpose image. The same hardware ran all five
[published models](w7_volume.md). No network-specific logic was added.

## End-to-end results for prepared models

Each entry gives **mean seconds / million accepted events per second**
across four passes. Each version used the same seeds and rate vectors.
None of these repeat or rate-edit observations involved thermal recovery.

| Model | Repeat v38 | Repeat v39 | Two rates v38 | Two rates v39 |
|---|---:|---:|---:|---:|
| EGFR | 0.5517 / 30.4626 | 0.5574 / 30.1526 | 0.5603 / 29.9924 | 0.5548 / 30.2878 |
| FcεRI Gamma 2 | 0.9187 / 0.9704 | 0.9180 / 0.9712 | 0.9918 / 0.9282 | 0.9689 / 0.9501 |
| ST | 2.7416 / 9.1038 | 2.7333 / 9.1316 | 2.7427 / 9.1015 | 2.7357 / 9.1247 |
| Lu | 0.2265 / 9.0904 | 0.1753 / 11.7464 | 0.2285 / 9.0082 | 0.1763 / 11.6774 |
| Jia | 0.1068 / 0.6237 | 0.0575 / 1.1580 | 0.1072 / 0.6212 | 0.0545 / 1.2208 |

Two-rate throughput improved 0.98% on EGFR, 2.36% on FcεRI, 0.25% on
ST, 29.63% on Lu and 96.52% on Jia. Repeat throughput fell 1.02% on
EGFR. Its median time moved from 0.5524 to 0.5529 s. Four observations
per mode cannot establish a consistent advantage for small differences.

### Where the time went

These are measured **repeat** totals per ensemble, v38 → v39.
The setup command column is HP0 command traffic from PS DDR.
Population writes are individual species-slot values. A repair mass
write restores the upper propensity of one packed reaction.

| Model | Setup (ms) | HP0 commands (MB) | Population writes | Repair mass writes |
|---|---:|---:|---:|---:|
| EGFR | 5.84 → 5.52 | 2.76 → 1.68 | 34,176 → 8,125 | 22,494 → 21,423 |
| FcεRI Gamma 2 | 42.22 → 40.98 | 20.04 → 12.22 | 359,424 → 1,412 | 270,336 → 237,440 |
| ST | 106.45 → 96.62 | 11.00 → 8.62 | 7,488 → 7,488 | 67,968 → 67,968 |
| Lu | 56.51 → 4.49 | 26.35 → 0.47 | 12,288 → 6,954 | 1,280 → 1,280 |
| Jia | 56.51 → 4.36 | 26.35 → 0.44 | 12,288 → 6,199 | 1,024 → 1,024 |

FcεRI population writes fell 99.61%, but most 64-leaf groups still
needed restoration. The FPGA spent about 787 ms executing the repeat
ensemble on both versions. Saving 1.24 ms of setup made little
difference. For two-rate trials FcεRI setup fell from 64.58 to
41.10 ms. The savings accounted for almost all of the 22.86 ms
end-to-end reduction.

An initial implementation rebuilt every changed group's commands on the
ARM. On four FcεRI repeats setup took 84.40, 84.33, 84.24 and 84.22 ms.
Caching the commands brought that mean down from 84.30 to 40.98 ms.
Only the final cached firmware is included in the comparison tables.

ST already preserved population counts between time intervals. It
benefited from avoiding redundant hot descriptor writes. The main
savings on Lu and Jia came from skipping the unused portions of
4,096-leaf selector banks across 256 groups per ensemble.

### Switching to a parked model

The first two columns include **all** recovery time. The medians
show how strongly a single recovery affects four-pass averages.

| Model | Switch v38 (s / M events/s) | Switch v39 (s / M events/s) | Median seconds v38 → v39 |
|---|---:|---:|---:|
| EGFR | 0.7595 / 22.1279 | 0.5595 / 30.0382 | 0.5616 → 0.5605 |
| FcεRI Gamma 2 | 1.0183 / 0.8755 | 1.0228 / 0.8717 | 1.0193 → 1.0180 |
| ST | 2.7443 / 9.0950 | 3.3503 / 7.4499 | 2.7430 → 2.7465 |
| Lu | 0.2276 / 9.0486 | 0.3603 / 5.7155 | 0.2278 → 0.1754 |
| Jia | 0.1058 / 0.6296 | 0.0669 / 0.9959 | 0.1054 → 0.0544 |

PL DRAM recalibrated on one v38 EGFR switch (1.3547 s) and one v39
Lu switch (0.9163 s). One v39 ST switch discarded and replayed work
after thermal drift (5.1738 s). These events dominate the differences
in the corresponding means. No timed job reported a UDP retry.

## Measurement protocol

The [10G runner](../study/w7_restore_board.py) uses the same five
[published model inputs and volume laws](w7_volume.md) and the
[same edits](w7_resident.md) as the v38 study. Each image runs four
passes. v38 uses forward, reverse, reverse, forward model order.
v39 uses the opposite order on each pass. Before each pass the ARM
stages 16 unrelated parameter vectors to evict all previous targets,
then stages all five original models. No edited vector is already resident.

1. **Switch** selects a different parked model and runs the ensemble.
   This exercises full first-group setup.
2. **Repeat** activates the same model and reruns the ensemble.
3. **Two rates** derives a new version, sends the two rate edits and
   runs the ensemble. The forward passes increase two rates by 2.5%
   and the reverse passes decrease the same rates by 2.5%.

Each signalling ensemble contains six groups of 16 trajectories.
Lu and Jia use 256 groups of 16. ST uses 32 intervals per group.
The other four models use one. For ST each independent group starts
with a full load. Continuations already retain PL populations on v38.
The repeated executions use identical seeds and layouts. They measure
timing variability and do not add independent statistical samples.

The timer starts with a prepared model and includes any rate conversion,
activation or patch, 10G UDP traffic, board setup, simulation, result
readback and endpoint reduction. Image loading, input parsing, initial
plan preparation and staging, and fixed-point C replay are excluded.
The runner records preparation and staging separately. Throughput is
the sum of accepted events divided by summed elapsed time. The device
timer excludes setup and host work. Setup is measured on the ARM.
Thermal replays contribute to elapsed time. Work counters cover the
successful attempt.

The five-plan preparation took 0.86–1.16 s per pass and initial
staging took 0.19–0.32 s. Each version completed 101,760 measured
trajectories with 537,505,838 accepted events. Final populations
matched fixed-point C replay. The audit also checked proposals,
updates, endpoint hashes and the expected number of population writes
from the preceding endpoint. An additional FcεRI run changed the slot
count through 16, 3, 16, 16, 1 and 8. All six write counts matched,
including full initialization of newly enabled slots.

## Implementation and checks

The fully programmable 16-slot engine still supports 61,440 reactions,
4,096 species, 245,760 dependency edges, 128 blocks and five hot banks.
Vivado 2026.1 routed all 159,513 routable nets at 166.67 MHz.
Worst setup and hold slack were +0.092 and +0.015 ns. The routed design
uses 119,465 LUTs (54.65%), 89,564 registers, 537 of 545 block RAM tiles
and 117 DSPs. Relative to v38 that adds 632 LUTs and 78 registers.

XSim replayed the FcεRI workload to 9,060 accepted events and checked
every selector and bound mask word against the actual repair commits.
The native firmware tests compare the commands for sparse restoration
with a full load, including a partial block, changes to the last group,
new slots, bank rotation, cache invalidation and temperature drift.
The [board bring-up record](../study/results/w7_restore_bringup.json)
includes checks for full capacity, PL DRAM recalibration and recovery,
invalid requests and the hashes of the final image and ARM server.

[FPGA change tracking](../stage2/rtl/lane_b_ddr.sv) ·
[ARM restoration](../stage3/arm/ssab_restore.h) ·
[Command cache](../stage3/arm/ssab_restore_cache.h) ·
[Benchmark data](../study/results/w7_restore_board.json)

## How restoration works

The ARM keeps the starting selector and the complete final counts read
from each slot. Before the next launch it reads two FPGA maps.

- Word registers 1024–1279 hold two 32-bit masks per block. One bit
  marks 64 consecutive leaves touched by autonomous mass changes.
  The hardware clears the map over 128 clocks after initialization.
  A patch during clearing forces a conservative whole-block restore.
- Word registers 768–771 track bound updates in regions of 32 species.
  The ARM reloads those bounds on independent warm starts and
  recomputes bounds at changing-volume boundaries.

The ARM merges the dirty groups with groups touched by rate and volume
changes. It restores repair masses, group totals and affected left sums
of the selector tree. A changed right child alone cannot change the left
sum stored at its parent. Each newly assigned cache bank gets all reachable
nodes and descriptors. On a retained bank command 35 replaces the hot
mass alone. An edited descriptor still uses command 7 and the
[v38 addressed PL DDR writer](w7_offset.md).

For an independent warm group the ARM compares each previous final
count with the initial count and writes only differences. Newly enabled
slots always get all their counts. Cold loads and recalibration recovery
rebuild state. A continuing warm interval uses the existing FPGA
populations. Equal block masks can hide different leaf and slot changes,
so v39 replaces the v38 whole-list cache with 2.25 MiB of aligned
command storage in PS DDR. For independent warm launches the ARM
caches complete 64-leaf groups separately. Each contains 192 words
of repair masses plus 384 words of nodes, hot masses and padding
when pinned. Queuing adjacent changed groups as a single HP0 transfer
avoids rebuilding the same commands every time. The population prefix
is always constructed from the latest readback. Edited groups bypass
the cache and invalidate their entries. A bank reassignment, a cold
load or a changing-volume schedule invalidates all cached entries.
The `reused_list` flag on v39 means at least one such group was reused.

The Python result exposes `restored` (repair masses),
`selector_writes` (root and hot internal nodes), `hot_writes`
(hot leaf masses), `bound_writes` and `population_writes`.
Segmented schedules report these per window. The new frame has 48
fixed words and 19 words per window. Pair server 39 with image
`0x55CD0101` and use `variant=images.W7_DDR_RESTORE` in
`w7_envelope.compile_model`. Older images keep their frame formats.

## Reproduction

Use the project's Vivado, Vitis, 10G and C reference environment.
The board runner resumes completed passes under `stage3/build/restore`.
Use a new `--root` directory on all three runner commands for an
independent repeat.

```powershell
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_w7_ddr_restore_net --configurable 16 16
Push-Location stage3/build/img_w7_ddr_restore_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 24
Pop-Location
./stage3/arm/build_ssab.ps1 -Restore
python stage2/sim_w7_ddr.py --restore --activity fceri_gamma2 --horizon 1 --no-saif
python stage3/run_w7_ddr.py --offset --load --slots 16 --repeats 1
python study/w7_restore_board.py --run 38
python stage3/run_w7_ddr.py --restore --load --check-capacity --slots 16 --repeats 1
python study/w7_restore_board.py --run 39
python study/w7_restore_board.py
```
