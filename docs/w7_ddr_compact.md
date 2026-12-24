# W7 v25 compact repair records and wider cold selection

**Experimental.** v25 speeds up large networks with long dependency
rows. Its higher idle power and extra selection stage cost energy on
other networks. One supervisor call also returned an unresolved FPGA
fault. The [DDR fallback order](fpga_images.md#ddr-capacity-and-selection)
places [v24](w7_ddr_window.md) ahead of v25. The v25 bundle is archived separately and can be
selected with `--compact` in the W7 board tools.

## ZC706 measurements over 10G

All pairs are **v24 → v25**. Both images ran on the same board on
2026-12-22 at 200 MHz over 10G UDP. The host used `169.254.73.151`,
the board `169.254.241.2`. Each staged job runs 16 trajectories from
an uploaded model, including ARM setup, communication and readback.
Throughput and gross board energy are medians of three multi-job
intervals from [v24](../study/results/w7_compact_24_energy.json) and
[v25](../study/results/w7_compact_25_energy.json) without the rail logger.
FPGA execution and warm end-to-end times are medians of separate
single-job repeats. End-to-end starts at opening the network and ends
after serializing population moments. The first call also compiles
and uploads the model. Image loading and C validation are timed separately.

| Network and reaction count | Staged M accepted events/s | Board DC µJ/event | FPGA ms | Warm end-to-end ms | First call s |
|---|---:|---:|---:|---:|---:|
| [Strided 61,440](../study/results/w7_compact_25_stride60.json) | 1.612 → 2.047 | 10.549 → 8.569 | 16.476 → 11.495 | 149.25 → 154.31 | 2.577 → 2.709 |
| [Mixed orders 61,440](../study/results/w7_compact_25_escape60.json) | 1.329 → 1.625 | 13.115 → 11.213 | 19.883 → 14.836 | 165.15 → 161.18 | 1.872 → 1.886 |
| [Long repair, resident 61,440](../study/results/w7_compact_25_repair60.json) | 23.942 → 26.313 | 0.690 → 0.628 | 10.026 → 8.440 | 130.75 → 124.43 | 2.065 → 2.137 |
| [Diffuse decay 61,440](../study/results/w7_compact_25_decay60.json) | 6.669 → 7.039 | 2.495 → 2.452 | 36.006 → 33.676 | 159.86 → 159.09 | 2.024 → 2.111 |
| [Local repair 16,384](../study/results/w7_compact_25_repair.json) | 20.095 → 20.032 | 0.808 → 0.858 | 10.725 → 10.725 | 53.71 → 53.41 | 0.952 → 0.960 |
| [BCR 24,388, four blocks](../study/results/w7_compact_25_bcr.json) | 44.929 → 44.984 | 0.350 → 0.361 | 86.594 → 86.596 | 172.86 → 172.15 | 2.122 → 2.084 |
| BCR, one block | 25.529 → 25.517 | 0.619 → 0.640 | 162.724 → 162.931 | 246.05 → 246.69 | 2.162 → 2.173 |
| BCR, all cold | 8.270 → 8.101 | 2.047 → 2.204 | 525.120 → 536.616 | 607.35 → 619.54 | 2.589 → 2.548 |
| [Coupled EGFR 21,593](../study/results/w7_compact_25_egfr5.json) | 39.443 → 39.479 | 0.398 → 0.411 | 61.204 → 61.207 | 139.41 → 140.75 | 1.517 → 1.546 |
| Four of five blocks, 20,480 | 16.993 → 17.162 | 0.949 → 0.973 | 93.357 → 92.479 | 141.22 → 140.50 | 1.074 → 1.084 |

* **Repair traffic explains most of the benefit.** Strided second-order
  repair eliminated 258,048 metadata reads per job. Launch time fell
  from 3.44 to 2.00 clocks per update. Both diffuse and resident decay
  eliminated 92,160 reads each. Mixed order interleaves A+B, A+C, A+A
  and A+C+C. Reads fell from 322,560 to 156,672 and launch time from
  3.31 to 2.22 clocks per update. All edge and descriptor counts matched.
  The four 61,440-reaction cases are synthetic memory tests.
* **Selection depends on depth.** With 4,095-reaction pages and zero
  pins, [diffuse decay](../study/results/w7_compact_25_odd.json) took
  43.888 → 41.203 ms on the FPGA. BCR with no pins slowed 2.2% across
  5,473,684 misses. Its smaller blocks leave fewer group rows to skip.
  The coupled EGFR and resident BCR jobs spend under 1% of execution
  in repair. They showed essentially unchanged FPGA time.
* **The gains narrow at the API.** For 1,024 diffuse decay trajectories
  (18,798,897 events), warm file-to-JSON times were **3.364 → 3.229 s**
  (ranges 3.351–3.371 and 3.225–3.234 s), 5.589 → 5.821 M/s.
  Gross DC energy was 2.944 → 2.922 µJ/event and above-idle energy
  184 → 187 nJ/event. First retained-session calls took 7.311 → 7.092 s,
  then 3.602 → 3.378 s warm. For 16 trajectories, the supervisor took
  221.35 → 224.61 ms warm and retained sessions 61.34 → 61.62 ms.
  In three 40-point [v24](../study/results/w7_compact_24_rates.json) and
  [v25](../study/results/w7_compact_25_rates.json) sweeps, median time
  per rate edit through JSON was 94.41 → 94.28 ms, gross DC energy
  5.108 → 5.265 µJ/event. Small differences are descriptive given
  three windows per image and sequential measurement order.

## FPGA rail and board input

The GPP-3323 measured CH1 at the 12 V board input, including conversion
losses and peripherals, excluding the PC. Mean idle DC power rose
15.422 → 15.904 W. During a separate run the ARM core 1 logger sampled
the UCD90120A every 20 ms alongside the GPP. The table pairs both
meters in the same windows. **VCCINT measures the PL core and BRAM**,
including infrastructure. The five-rail sum includes shared and
off-chip loads. Neither measurement isolates just the solver or covers
the exact Zynq package boundary. See [rail definitions](w7_ddr_window.md#power-boundaries).

| Network | VCCINT W | VCCINT gross µJ/event | VCCINT above idle nJ/event | Five rails gross µJ/event | Simultaneous DC gross µJ/event |
|---|---:|---:|---:|---:|---:|
| Strided | 4.710 → 5.504 | 2.938 → 2.701 | 230.2 → 373.2 | 5.204 → 4.292 | 10.750 → 8.771 |
| Mixed orders | 4.799 → 5.652 | 3.607 → 3.648 | 341.0 → 586.5 | 6.377 → 5.913 | 13.095 → 11.975 |
| Long repair, resident | 4.468 → 4.885 | 0.191 → 0.178 | 5.3 → 5.2 | 0.332 → 0.289 | 0.695 → 0.610 |
| Diffuse decay | 4.507 → 5.145 | 0.678 → 0.736 | 24.4 → 57.1 | 1.196 → 1.221 | 2.503 → 2.511 |
| BCR, four blocks | 4.567 → 4.977 | 0.102 → 0.113 | 4.9 → 5.3 | 0.164 → 0.177 | 0.351 → 0.370 |
| BCR, all cold | 4.547 → 5.222 | 0.550 → 0.647 | 24.4 → 59.3 | 0.984 → 1.095 | 2.061 → 2.226 |
| Coupled EGFR | 4.587 → 4.989 | 0.116 → 0.130 | 6.1 → 6.5 | 0.187 → 0.204 | 0.399 → 0.426 |

Mean idle VCCINT rose **4.345 → 4.743 W**. Each above-idle value
subtracts that image's mean before/after idle watts before converting
to joules per event. Dynamic activity therefore costs more on strided
rows despite lower gross energy per event. For diffuse decay the sign
of the small DC change depends on the pass. The
[v24](../study/results/w7_compact_24_rails.json) and
[v25](../study/results/w7_compact_25_rails.json) traces have zero failed
sweeps and identical work to the main run. Each main staged pass checked
7,144,896 final counts and ran 1,972,373,010 accepted events with no UDP
retries, thermal replays or recalibrations. The board warmed before the
runs. v25 was recalibrated while idle at 50.8 °C.

The [Vivado 2026.1 estimates](../study/results/w7_compact_power.json)
apply XSim activity from the same 294,427-event long-repair job. Modeled
core plus BRAM power rises 3.469 → 3.907 W and W7 dynamic power
2.583 → 3.023 W. Confidence is low. Only 15% → 13% of design nets
matched, and the model uses behavioral memory timing. The measured
rail remains the basis for the table.

## Programmability and memory layout

Both changes run in one 200 MHz design. They use tables populated by the
ARM firmware at runtime. The image accepts up to 61,440 reactions, 2,048
species, 245,760 dependency edges, 128 blocks of up to 4,096 reactions,
five resident subtrees and 16 trajectory slots. The limits apply together.
Reaction order, rates, stoichiometry, blocks and dependency lists come
from the model. The solver retains the existing W7 numeric and reaction
class limits. The workload names below are test inputs.

### Repair records

* Indices 0–24,575 retain the full 107-bit local records. For each of the
  remaining 36,864 indices, v25 stores a 32-bit rate in block RAM and
  31 bits in distributed RAM for two species IDs, order and block ID.
  The address within the block is the difference between the low 12
  bits of the index and the block start, modulo 4,096. The second
  factor has a decrement of one when both reactant IDs match.
* The third factor's valid bit marks a DDR escape for orders three and
  four. The scanner looks up that bit before requesting a 256-bit line.
  The original paired records remain in PL DDR. Inline and escaped
  records can alternate in the same dependency row. The 32-token queue
  preserves order, shares seven read credits with edge fetches and
  retains v23's two-clock minimum issue interval.
* Firmware sends four extra 64-bit commands per record above index
  24,575 on full initialization. A full-width load therefore adds
  147,456 commands (1.125 MiB on HP0). This is local setup traffic.
  The 10G model payload format stays the same. Rate edits also rebuild
  affected compact records and keep the full DDR copies coherent.

### Cold selection

The v24 group table reserves 64 totals per block. In v25, group `g` of
block `b` occupies column `g % 16` of row
`b + floor(first[b]/1024) + floor(g/16)`. Each group covers 64 reactions.
A block of length `n` needs `ceil(n/1024)` rows. Advancing to the next
block adds at least that many rows even for unaligned starts. All live
rows fit in 188 of the 256 physical rows. Each of 16 banks holds one
64-bit column. The table frees BRAM for repair coefficients.

A four-level scan computes 16 inclusive sums, chooses the earliest
prefix greater than the saved residual and passes the remainder to the
eight-way leaf search. Up to four group rows cover a full block, down
from eight. This adds one pipeline stage. Consecutive repairs to a
single group forward the previous sum. No selection arithmetic or
random stream changes. The v24/v25 hardware comparison combines both
changes, so workload-specific counters help distinguish their effects.

## Verification and open issue

The [startup record](../study/results/w7_ddr_compact_bcr16.json) identifies
image `0x55C50101` and server 25. One-time bootstrap took 73.36 s.
The solver ran over 10G. Debug access was used for image bootstrap and
the independent logger's control and trace retrieval. Vivado routed
140,000 nets with zero errors. Setup and hold slack were +0.002 ns and
+0.012 ns after post-route optimization. The setup margin is very small.
All six bus-skew constraints and 462 RAM checks passed. Bank 33 used
bank 34 for DCI. The inherited network clock routing exception remains.
Utilization was 92,092 LUTs (42.13%), 36,042 LUTs as memory, 74,777
registers, 530 of 545 BRAM tiles and 86 DSPs.

* XSim passed 65,536 selector endpoints and 21,715 v25 transactions,
  including mixed DDR and inline rows. Firmware replay of the 61,440
  mixed-order network matched the reference for 36,777 accepted events,
  candidate count and final populations. The long-repair activity window
  took 8.440 ms in XSim and 8.440 ms on hardware.
* On the board the four-factor capacity check filled all 128 blocks,
  61,440 reactions, 2,048 species, 245,760 edges and 16 slots. It
  reached seven outstanding metadata reads. Tests also covered
  [105 stress launches](../study/results/w7_compact_25_stress.json),
  [1–16 slots](../study/results/w7_compact_25_slots.json),
  [stale uploads and async recovery](../study/results/w7_compact_25_async.json)
  and [rate edits](../study/results/w7_compact_25_batches.json).
* **One FPGA fault remains unexplained.** The [initial energy run](../study/results/w7_compact_25_interrupted.json)
  finished the staged section, including one recalibration, then failed
  in the 1,024-trajectory public API section with `(46, 124)`. Firmware
  `wait_pl` observed the PL fault flag. Several sources share this bit.
  There is insufficient evidence to attribute it to temperature, memory
  integrity or the new selector. No result from the failed call was
  accepted. The comparison uses a complete rerun of the energy pass.
  A diagnostic replay completed 448 launches. An additional
  [1,536 launches](../study/results/w7_compact_25_soak.json) across
  seeds 73, 79 and 89 matched the C reference for 24,576 trajectories
  and 451,276,496 events. These checks do not resolve the original fault.

Before promoting v25, latch the first fault source, state, stream and
DDR address in hardware. Repeat the mixed and decay workloads across
thermal transitions. For power, first gate idle coefficient RAM reads
and unused prefix stages. Compare an isolated selector change against
the same repair engine and test an early exit for short blocks.

## Reproduction

Use the [tool prerequisites](w7_ddr_pipe.md#reproduction) and the same
[logger setup](w7_ddr_window.md#reproduction). Core 0 ends below the
logger's `0x01000000` start on both images. v25 ends at `0x00EB2C40`
exclusive. From the repository root, use the following commands to
check the saved results without hardware.

```powershell
python study/w7_pair.py --series compact
python study/w7_rates.py --series compact
python study/w7_rails.py --series compact
```

Build the runtime-configurable image and run the solver checks.

```powershell
$build = "stage3/build/img_w7_ddr_compact_net"
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 $build --configurable 16 16
python stage2/sim_w7_ddr.py --window
python stage2/sim_w7_ddr.py --compact
./stage3/arm/build_ssab.ps1 -Compact
Push-Location $build
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 16
Pop-Location
python stage3/w7_memory_cases.py
$m = "stage3/build/w7_memory_cases"
python stage2/sim_w7_ddr.py --compact --activity "$m/escape60.net" --horizon .04 --no-saif
python stage2/sim_w7_ddr.py --compact --activity "$m/repair60.net" --horizon .02
vivado -mode batch -source stage3/synth/w7_power.tcl -tclargs compact
```

After confirming timing, skew, RAM, routing and DCI, begin with v24
idle. Use a fresh output folder, local 10G address and CH1 meter port.
Allow the logger's debug server to exit before changing images.

```powershell
$env:SSA_NET_LOCAL = "169.254.73.151"
$out = "stage3/build/v25_comparison"
python study/w7_pair.py $out --series compact --measure 24 --board-meter COM4
python study/w7_rates.py $out --series compact --measure 24 --board-meter COM4
python study/w7_rails.py $out --series compact --measure 24 --board-meter COM4
python stage3/run_w7_ddr.py --compact --load --archive --check-capacity --slots 16 --repeats 4 --audit-seeds 79 89 --output "$out/board.json"
python stage3/w7_memory_cases.py --compact --verify "$out/stress.json"
python stage3/w7_memory_cases.py --compact --sweep --verify "$out/slots.json"
python stage3/w7_memory_cases.py --compact --session --verify "$out/async.json"
python study/w7_rates.py $out --series compact --check-batches
python study/w7_pair.py $out --series compact --measure 25 --board-meter COM4
python study/w7_rates.py $out --series compact --measure 25 --board-meter COM4
python study/w7_rails.py $out --series compact --measure 25 --board-meter COM4
python stage3/w7_memory_cases.py --compact --soak --verify "$out/w7_compact_25_soak.json"
python study/w7_pair.py $out --series compact
python study/w7_rates.py $out --series compact
python study/w7_rails.py $out --series compact
python stage3/run_w7_ddr.py --window --load --slots 16 --repeats 1 --output "$out/restored.json"
```
