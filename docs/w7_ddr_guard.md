# W7 v26 fault capture, memory enables and early cold selection

The largest improvement over [v25](w7_ddr_compact.md) was **lower idle
power**. With both images at 200 MHz, measured VCCINT idle power fell
from 4.735 to 3.402 W (28.1%). DC input at idle fell from 15.913 to
14.216 W (10.7%). Gross rail energy fell across all eleven staged tests.
Throughput changes were much smaller. All-cold BCR gained 2.6%, while
resident BCR barely changed.

## Matched ZC706 runs

All pairs are **v25 → v26**. Fresh measurements on 2026-12-22 used the
same board, 10G UDP link (`169.254.73.151` to `169.254.241.2`), network
files, seeds, horizons, layouts and pin lists. Accepted events are the
denominator throughout. The supervisor was restricted to the release
under test. v25 ran first.

| Workload | Staged M events/s | Gross DC µJ/event | FPGA ms | Warm end-to-end ms | First call s |
|---|---:|---:|---:|---:|---:|
| [Diffuse decay, 61,440](../study/results/w7_guard_26_decay60.json) | 6.990 → 7.155 | 2.512 → 2.202 | 33.676 → 33.032 | 159.26 → 158.25 | 2.022 → 2.046 |
| [Strided, 61,440](../study/results/w7_guard_26_stride60.json) | 2.015 → 2.045 | 8.868 → 7.789 | 11.495 → 11.394 | 142.86 → 140.83 | 2.627 → 2.572 |
| [Mixed orders, 61,440](../study/results/w7_guard_26_escape60.json) | 1.620 → 1.643 | 11.415 → 10.167 | 14.836 → 14.730 | 157.59 → 155.62 | 1.932 → 1.857 |
| [Resident long repair, 61,440](../study/results/w7_guard_26_repair60.json) | 27.469 → 27.384 | 0.598 → 0.538 | 8.440 → 8.440 | 123.96 → 121.71 | 2.088 → 2.002 |
| [BCR, 24,388, four blocks](../study/results/w7_guard_26_bcr.json) | 44.227 → 44.246 | 0.366 → 0.329 | 86.596 → 86.596 | 171.79 → 174.96 | 2.206 → 2.098 |
| BCR, one block | 25.176 → 25.319 | 0.649 → 0.579 | 162.926 → 162.557 | 244.73 → 244.86 | 2.161 → 2.152 |
| [BCR, all cold](../study/results/w7_guard_26_none.json) | 8.064 → 8.275 | 2.210 → 1.945 | 536.613 → 523.495 | 618.73 → 603.85 | 2.552 → 2.541 |
| [Five coupled EGFR compartments, 21,593](../study/results/w7_guard_26_egfr5.json) | 38.254 → 38.693 | 0.426 → 0.377 | 61.207 → 61.206 | 142.19 → 138.73 | 1.518 → 1.514 |
| Four of five blocks, 20,480 | 16.853 → 17.013 | 0.991 → 0.886 | 92.480 → 91.387 | 139.40 → 138.44 | 1.081 → 1.066 |
| Local repair, 16,384 | 20.021 → 20.056 | 0.867 → 0.767 | 10.725 → 10.725 | 53.51 → 54.57 | 0.950 → 0.950 |
| [128 short blocks, 8,192](../study/results/w7_guard_26_short8.json) | 8.737 → 8.927 | 2.047 → 1.787 | 70.471 → 68.705 | 98.66 → 99.49 | 0.795 → 0.789 |

Staged figures are medians of three multi-job windows per workload
from the [v25](../study/results/w7_guard_25_energy.json) and
[v26](../study/results/w7_guard_26_energy.json) GPP-3323 runs. Each job
executes 16 trajectories including ARM setup, 10G transfer and
readback from a staged model. FPGA simulation time and file-to-moments
JSON time use separate repeated single jobs. First calls include compile
and upload. Image programming and C reference checks are outside these
intervals. The four full-width cases and the short-block case are
synthetic memory tests. With only three windows per release and
sequential measurement order, small differences can reflect host jitter
or thermal conditions.

**Supervisor and optimizer.** The 1,024-trajectory diffuse decay run
returned 18,798,897 events per call. Three warm file-to-JSON calls took
**3.235 → 3.159 s** (ranges 3.213–3.238 and 3.159–3.187 s), giving
5.812 → 5.950 M/s. Whole-board gross energy was **2.963 → 2.579
µJ/event** and above idle 227 → 190 nJ/event. Warm retained sessions
took 3.375 → 3.379 s including JSON. Production-only energy in those
sessions was 2.743 → 2.428 µJ/event. At 16 trajectories, the warm
supervisor call took 219.75 → 217.90 ms, or 59.04 → 56.57 ms with
the retained session. Across three 40-point rate sweeps
([v25](../study/results/w7_guard_25_rates.json), [v26](../study/results/w7_guard_26_rates.json)),
time per rate update and result was 92.622 → 92.619 ms and board input
energy was 5.120 → 4.640 µJ/event.

## Measured rail energy

The separate [v25](../study/results/w7_guard_25_rails.json) and
[v26](../study/results/w7_guard_26_rails.json) passes sampled VCCINT
and four other rails every 20 ms with the ARM core 1 logger. Both
passes recorded the same work as the corresponding staged runs. The
GPP-3323 recorded the 12 V board input simultaneously. DC figures in
the first table exclude logger overhead. No host power is included.
Debug access served only image bootstrap and logger management.

**VCCINT covers the PL core and BRAM**, including infrastructure.
The five rails include shared and off-chip loads. Neither isolates the
solver or measures the entire Zynq package. See the [rail boundaries](w7_ddr_window.md#power-boundaries).
Gross energy is average power times the matched interval divided by
accepted events. The incremental estimate first subtracts the mean of
that image's two five-second idle readings.

| Workload | VCCINT W | VCCINT gross µJ/event | VCCINT above idle nJ/event | Five rails gross µJ/event | Simultaneous gross DC µJ/event |
|---|---:|---:|---:|---:|---:|
| Diffuse decay | 5.134 → 3.798 | 0.731 → 0.528 | 57.0 → 55.1 | 1.217 → 0.998 | 2.463 → 2.214 |
| Strided | 5.464 → 4.149 | 2.700 → 2.009 | 360.5 → 360.6 | 4.301 → 3.591 | 8.940 → 7.775 |
| Mixed orders | 5.661 → 4.258 | 3.482 → 2.777 | 569.0 → 558.2 | 5.669 → 5.061 | 11.357 → 10.760 |
| Resident long repair | 4.874 → 3.587 | 0.178 → 0.130 | 5.1 → 6.6 | 0.290 → 0.240 | 0.612 → 0.537 |
| BCR, four blocks | 4.975 → 3.648 | 0.113 → 0.084 | 5.4 → 5.6 | 0.177 → 0.148 | 0.370 → 0.336 |
| BCR, one block | 4.925 → 3.598 | 0.195 → 0.142 | 7.5 → 7.8 | 0.311 → 0.257 | 0.650 → 0.583 |
| BCR, all cold | 5.225 → 3.883 | 0.648 → 0.470 | 60.7 → 58.5 | 1.096 → 0.904 | 2.226 → 1.948 |
| Coupled EGFR | 4.994 → 3.659 | 0.130 → 0.096 | 6.7 → 6.8 | 0.204 → 0.171 | 0.426 → 0.386 |
| Four of five blocks | 4.897 → 3.605 | 0.291 → 0.212 | 9.6 → 11.9 | 0.479 → 0.398 | 0.999 → 0.890 |
| Local repair | 5.341 → 3.928 | 0.272 → 0.221 | 30.8 → 30.3 | 0.427 → 0.392 | 0.880 → 0.883 |
| 128 short blocks | 5.133 → 3.695 | 0.590 → 0.413 | 46.8 → 32.7 | 1.007 → 0.818 | 2.064 → 1.788 |

The strided case illustrates the distinction. Gross VCCINT energy
fell by about 26%, while the above-idle figure was essentially flat.
The baseline savings matter for a dedicated board. Very small
above-idle differences are sensitive to drift and measurement noise.
The main staged passes ran at observed die temperatures around
51.4–54.3 °C and 47.5–50.2 °C respectively.

The [Vivado 2026.1 reports](../study/results/w7_guard_power.json)
applied XSim activity for the 294,427-event resident long-repair
case. The 8.440 ms active window was equal for both models. Predicted
core and BRAM power fell from 3.907 to 2.732 W. Measured VCCINT fell
from 4.874 to 3.587 W. Only 13% and 15% of all nets matched the
solver activity. Vivado rated both estimates low confidence.

## Changes to the programmable solver

The runtime limits remain 61,440 reactions, 2,048 species, 245,760
dependency edges, 128 blocks, five resident subtrees and 16 trajectory
slots. The ARM supplies all reaction records, rates, block boundaries and
dependencies. Orders three and four retain the DDR escape. Random draws,
selection arithmetic, the two-clock repair issue interval, 32 tokens
and seven shared read credits are unchanged.

1. **First fault.** The FPGA latches a 12-bit cause mask, controller
   state, cursor and stream tags, events, candidates, dirty and missed
   masks, thermal sample and repair context in registers 160–167. An
   eight-entry shadow queue associates each read response with its
   original PL DDR line. Only a failed read validates the returned
   line. The 10G server exposes a read-only `0x57474435` command.
   `ddr.first_fault(link)` returns the decoded snapshot or `None`. A
   failing launch with firmware code 46 raises `ddr.HardwareFault` with
   job and diagnostic context. The host makes no automatic retry for
   this fault. Read the snapshot before the next HP setup or model
   initialization clears it. Several conditions within each of the
   repair and cold-selector units still share one cause bit per unit.
2. **Read enables.** During repair only the addressed bank reads local
   metadata or masses. Cold search reads masses while the leaf stage is
   active. Each compact coefficient RAM and its distributed fields get
   a delayed per-bank enable. The 16-way prefix pipeline holds its input
   outside active scans, allowing up to four row reads per selection.
   No combinational clock gating is used.
3. **Early selection.** The page lookup starts on the slot pick. The
   next clock fetches row zero during histogram access. This advances
   the group scan by two clocks. Firmware marks blocks containing at
   most 64 reactions in bit 23 of setup command 30. Their residual
   goes directly to the existing leaf search. All 655,745 selections
   in the short-block workload were cold. FPGA time fell by 2.5%.
   A previous leaf search and the descriptor fetch can still occupy
   the pipeline, limiting the benefit. In all-cold BCR, 5,473,684 misses
   took 536.613 → 523.495 ms on the FPGA. The releases were measured
   as complete images, so these data do not isolate individual changes.

## Validation and status

The [startup report](../study/results/w7_ddr_guard_bcr16.json) identifies
`0x55C60101` and server 26. Its one-off load took 86.78 s. The hardware
passed all 128 blocks at capacity with four-factor reactions, seven
metadata reads in flight, recalibration and restoration. The new fault
registers read clear after the capacity check and after the final run.
The archived v25 and v26 bitstreams, initialization scripts, IDs and
ARM servers passed integrity checks.

* XSim verified 65,536 aligned and unaligned selection endpoints,
  the bypass for sizes 1–64 with poisoned group totals, 21,715
  proposal transactions and the first cause for injected HP errors.
  All three injected corrupt DDR reads captured the intended line.
  The 61,440-reaction mixed-order firmware replay matched the C oracle
  for 36,777 accepted events, candidate count and final populations.
* The [v25](../study/results/w7_guard_25_soak.json) and
  [v26](../study/results/w7_guard_26_soak.json) sustained runs each
  matched C for 24,576 trajectories and 451,276,496 events across
  three seeds. Additional v26 checks covered
  [105 stress launches](../study/results/w7_guard_26_stress.json),
  [all slot counts](../study/results/w7_guard_26_slots.json),
  [async and stale-model recovery](../study/results/w7_guard_26_async.json)
  and [batched rate updates](../study/results/w7_guard_26_batches.json).
* The staged comparison on each release checked 7,329,216 final
  populations and 2,031,390,060 accepted events. Neither main pass
  required a UDP retry, thermal replay or recalibration during its
  measured staged jobs. Both rail traces had zero failed sweeps.
* The [earlier v25 fault](w7_ddr_compact.md#verification-and-open-issue)
  did not recur. Its cause remains unknown. v26 is available explicitly
  with `--guard`. The [current fallback order](fpga_images.md#ddr-capacity-and-selection)
  places v24 ahead of v26. Keep the diagnostic release available to investigate
  recurrence across longer runs and thermal transitions.

The first route missed setup by 0.097 ns after physical optimization.
A fresh implementation from `hp_opt.dcp` used 0.220 ns extra setup
uncertainty in placement and 0.075 ns during routing. The router
reported a 0.006 ns miss against that extra margin. With the standard
5 ns constraint used for both releases, final setup was +0.069 ns
and hold +0.011 ns. All six bus-skew checks and 462 RAM checks passed.
Bank 33 used bank 34 for DCI. The 10G clock routing exception is
unchanged. All 140,583 nets routed with no errors. Utilization was
92,370 LUTs (42.26%), 75,233 registers, 530 of 545 BRAM tiles and 86
DSPs. The integrated build script uses the successful checkpoint and
routing sequence. The checkpoint reopen was checked separately.

## Reproduction

Audit the saved reports without hardware from the repository root.

```powershell
python study/w7_pair.py --series guard
python study/w7_rates.py --series guard
python study/w7_rails.py --series guard
```

Use the [build prerequisites](w7_ddr_pipe.md#reproduction) and
[logger setup](w7_ddr_window.md#reproduction). Core 0's final segment
ends at `0x00EB2C40` exclusive on both images. Build and simulate with
the following commands.

```powershell
$build = "stage3/build/img_w7_ddr_guard_net"
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 $build --configurable 16 16
python stage2/sim_w7_ddr.py --compact
python stage2/sim_w7_ddr.py --guard
./stage3/arm/build_ssab.ps1 -Guard
Push-Location $build
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 17
Pop-Location
python stage3/w7_memory_cases.py
$m = "stage3/build/w7_memory_cases"
python stage2/sim_w7_ddr.py --guard --activity "$m/escape60.net" --horizon .04 --no-saif
python stage2/sim_w7_ddr.py --guard --activity "$m/repair60.net" --horizon .02
vivado -mode batch -source stage3/synth/w7_power.tcl -tclargs guard
```

Check the timing, skew, RAM, routing and DCI reports before loading.
Start with an idle verified board, a fresh output directory and the
local address and CH1 port for the bench. The paired runs used idle
PL DDR recalibration after warmup immediately before each main pass.
Allow the logger debug server to exit before switching images.

```powershell
$env:SSA_NET_LOCAL = "169.254.73.151"
$out = "stage3/build/v26_comparison"
New-Item -ItemType Directory -Force $out
python stage3/run_w7_ddr.py --compact --load --slots 16 --repeats 1 --output "$out/baseline.json"
python stage3/w7_memory_cases.py --compact --soak --verify "$out/w7_guard_25_soak.json"
python -c "from ssafpga import ddr,net; link=net.Link(); print(ddr.temperature(link,recalibrate=True)); link.close()"
python study/w7_pair.py $out --series guard --measure 25 --board-meter COM4
python study/w7_rates.py $out --series guard --measure 25 --board-meter COM4
python study/w7_rails.py $out --series guard --measure 25 --board-meter COM4
python stage3/run_w7_ddr.py --guard --load --archive --check-capacity --slots 16 --repeats 4 --audit-seeds 79 89 --output "$out/board.json"
python stage3/w7_memory_cases.py --guard --verify "$out/stress.json"
python stage3/w7_memory_cases.py --guard --sweep --verify "$out/slots.json"
python stage3/w7_memory_cases.py --guard --session --verify "$out/async.json"
python study/w7_rates.py $out --series guard --check-batches
python stage3/w7_memory_cases.py --guard --soak --verify "$out/w7_guard_26_soak.json"
python -c "from ssafpga import ddr,net; link=net.Link(); print(ddr.temperature(link,recalibrate=True)); link.close()"
python study/w7_pair.py $out --series guard --measure 26 --board-meter COM4
python study/w7_rates.py $out --series guard --measure 26 --board-meter COM4
python study/w7_rails.py $out --series guard --measure 26 --board-meter COM4
python study/w7_pair.py $out --series guard
python study/w7_rates.py $out --series guard
python study/w7_rails.py $out --series guard
```
