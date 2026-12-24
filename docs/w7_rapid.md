# W7 v40 proposal generation and autonomous bound repair

On the ZC706 over 10G, v40 ran the full five-model panel in **48.32 s**
of aggregate timed work versus **54.11 s** on [v39](w7_restore.md).
Throughput rose **12.0%**, from 9.933 to 11.125 million accepted events
per second. Repeats alone gained 14.4%. These pooled results reflect
the workload mix below, including the single thermal recalibration.

[Board measurements](../study/results/w7_rapid_board.json) ·
[Bring-up and hashes](../study/results/w7_rapid_bringup.json) ·
[Reproduction](#reproduction)

## Board results

Both images completed 60 timed ensembles, **101,760 trajectories and
537,505,838 accepted events per image**. All paired final population
hashes, event counts, candidate counts and update counts matched.
The fixed-point C checks passed. Neither version needed a UDP retry
or a thermal replay. The experiments use the published models and
the [volume schedules and perturbations](w7_volume.md) defined for
this series. Agreement checks implementation equivalence for those
inputs and seeds. Experimental accuracy was outside this comparison.

Wall time is mean end-to-end time per prepared ensemble, including
10G transport. M/s denotes millions of accepted events per second.
Device throughput uses the board execution timer. Gains compare
throughput to v39. All four measured passes are included in each row.

### Repeat the active model

| Model | Wall ms v39 | Wall ms v40 | Wall M/s v39 | Wall M/s v40 | Gain | Device M/s v39 | Device M/s v40 | Device gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| EGFR | 551.01 | 475.42 | 30.5001 | 35.3491 | +15.90% | 31.8182 | 37.7765 | +18.73% |
| FcεRI Gamma 2 | 932.55 | 850.77 | 0.9560 | 1.0479 | +9.61% | 1.1321 | 1.2647 | +11.71% |
| ST | 2,735.87 | 2,344.98 | 9.1230 | 10.6438 | +16.67% | 9.7872 | 11.5914 | +18.43% |
| Lu | 174.94 | 164.66 | 11.7700 | 12.5048 | +6.24% | 15.5591 | 17.7813 | +14.28% |
| Jia | 57.15 | 56.55 | 1.1654 | 1.1778 | +1.06% | 5.6025 | 6.5701 | +17.27% |

### Switch to a parked model

| Model | Wall ms v39 | Wall ms v40 | Wall M/s v39 | Wall M/s v40 | Gain | Device M/s v39 | Device M/s v40 | Device gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| EGFR | 573.91 | 479.38 | 29.2832 | 35.0574 | +19.72% | 31.8182 | 37.7764 | +18.73% |
| FcεRI Gamma 2 | 1,023.43 | 946.68 | 0.8711 | 0.9417 | +8.11% | 1.1321 | 1.2647 | +11.71% |
| ST | 2,734.74 | 2,351.51 | 9.1268 | 10.6142 | +16.30% | 9.7871 | 11.5914 | +18.43% |
| Lu | 177.69 | 162.27 | 11.5879 | 12.6889 | +9.50% | 15.5592 | 17.7816 | +14.28% |
| Jia | 51.80 | 256.97 | 1.2859 | 0.2592 | -79.84% | 5.6024 | 6.5700 | +17.27% |

### Change two rates

| Model | Wall ms v39 | Wall ms v40 | Wall M/s v39 | Wall M/s v40 | Gain | Device M/s v39 | Device M/s v40 | Device gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| EGFR | 554.98 | 482.11 | 30.2778 | 34.8547 | +15.12% | 31.8207 | 37.7799 | +18.73% |
| FcεRI Gamma 2 | 995.74 | 883.40 | 0.9245 | 1.0420 | +12.72% | 1.1120 | 1.2408 | +11.58% |
| ST | 2,736.73 | 2,353.79 | 9.1213 | 10.6052 | +16.27% | 9.8113 | 11.6189 | +18.42% |
| Lu | 174.96 | 182.93 | 11.7642 | 11.2517 | -4.36% | 15.5475 | 17.7690 | +14.29% |
| Jia | 52.40 | 87.41 | 1.2704 | 0.7615 | -40.06% | 5.5991 | 6.5661 | +17.27% |

### Repeat diagnostics

| Model | Device ms v39 / v40 | Proposal issue clocks | Repair service clocks | Dependency wait clocks | Dependency reads |
|---|---:|---:|---:|---:|---:|
| EGFR | 528.182 / 444.874 | 86,994,645 / 73,167,835 | 672,528 / 671,911 | 25,196 / 24,878 | 11,317 / 11,317 |
| FcεRI Gamma 2 | 787.519 / 704.944 | 36,147,944 / 35,579,798 | 58,686,697 / 45,481,949 | 13,803,691 / 872,731 | 1,089,832 / 1,366,760 |
| ST | 2550.225 / 2153.274 | - | - | - | - |
| Lu | 132.338 / 115.799 | 17,589,950 / 15,323,676 | 2,295,634 / 2,144,804 | 282,353 / 33,772 | 8,858 / 41,661 |
| Jia | 11.888 / 10.138 | 1,107,849 / 998,055 | 580,648 / 441,500 | 149,292 / 16,614 | 4,686 / 5,290 |

Numbers are means in v39 / v40 order, rounded to the nearest clock
or read. ST reports only the final interval's detailed counters, so
the table gives only its measured full-schedule device time.

* EGFR served all 27,648,297 repeat proposals from resident banks.
  Shorter rounds cut proposal issue time by 13.83 million clocks.
* FcεRI Gamma 2 (58,276 reactions) performed the same 10,596,337
  updates and 3,971,993 patches. Dependency stalls fell 93.7% and
  total repair service fell 22.5%. The cost was 25.4% more dependency
  reads. Cold service rose from 27.15 to 30.40 million clocks while
  scheduler drain fell from 9.27 to 6.02 million. The 1,151,134
  selector misses were unchanged.
* Lu shows the largest traffic penalty. Dependency reads rose from
  8,858 to 41,661 for 9,236 updates. Its shorter runtime still reduced
  mean repeat wall time by 10.28 ms.

### Short-run variability

Median wall time in ms, with the same four observations used above.

| Model | Repeat v39 / v40 | Switch v39 / v40 | Rate edit v39 / v40 |
|---|---:|---:|---:|
| Lu | 175.01 / 164.01 | 176.75 / 161.02 | 175.02 / 171.79 |
| Jia | 53.41 / 54.62 | 51.67 / 61.51 | 52.59 / 54.89 |

Jia saved 1.75 ms of device time on repeats. Its median wall time
increased slightly, so the 1.06% pooled throughput gain is inconclusive.
The first v40 Jia switch took 853.35 ms including 747.80 ms of setup
with one PL DRAM recalibration. Rate edits had separate long runs of
226.29 ms on Lu and 188.24 ms on Jia without recalibration. The device
timers for those runs were 116.53 and 10.32 ms respectively. Both
mean end-to-end rate-edit results regressed despite device speedups.
Four observations cannot establish the frequency of such delays.

## Implementation and verification

The ZC706 image (`55CE0101`, ARM server 40) retains the programmable
61,440-reaction, 4,096-species limit and 16 trajectory slots. Select
`images.W7_DDR_RAPID` explicitly with `w7_envelope.compile_model`.
The default supervisor policy is unchanged.

Vivado 2026.1 closed timing at 166.67 MHz with +0.095 ns setup and
+0.008 ns hold slack. All 159,911 routable nets were routed with zero
errors. The minimum reported bus-skew slack was 3.677 ns. The image
uses 119,969 LUTs (54.88%), 89,910 registers, 537 of 545 BRAM tiles
and 117 DSPs. This adds 504 LUTs over v39 with unchanged BRAM and DSP
counts. The original placement completed successfully after congestion
during routing. A backup placement was stopped and never deployed.

XSim replays covered Lu with one slot, EGFR with seven, and Jia and
FcεRI with 16. In the FcεRI replay at T=1 the accelerator completed
9,060 events, 53,808 repair updates and 931 patches in 79,487 clocks,
down from 85,945. This is a simulated workload separate from the
timed board runs.

The board passed full-capacity checks at 128 blocks and 245,760
dependency edges, with all 65,536 population entries verified on
each of four launches. Forced PL DRAM recalibration and restoration
passed. All 469 RAM checks passed during implementation.

## Why these changes

In a v39 16-slot profile over 10G, EGFR spent 14,500,672 of 14,672,632
scheduler clocks in the issue state. All 4,605,644 candidates hit in a
resident selector bank. FcεRI spent 9,335,932 of 20,888,343 clocks in
repair service. Of those, 2,198,965 waited for dependency lines.
Both models ran on the same image. Improving just the issue interval
would have missed much of the FcεRI cost.

### Proposal forwarding

A clean slot in a full round can start another proposal after 42 clocks
instead of 50. A temporary per-slot copy of the random stream forwards
the state after the preceding three draws. The draw reads simulation
time 27 clocks after issue. By that point the preceding draw has
already retired. The architectural random stream, simulation time and
termination state still change only at retirement.

The previous population writeback is visible at clock 92. The new
round starts at clock 42 and checks retirement 51 clocks later, at
clock 93. A finished slot cannot retire again. A pending cold miss or
bound violation blocks retirement, and the pipeline discards younger
speculation. The temporary streams are invalidated on drain. The next
burst starts from the committed streams. The hot drain counter starts
at 45 instead of 54, accounting for the later retirement decision.

[Draw pipeline](../stage2/rtl/lane_b.sv) ·
[Scheduler](../stage2/rtl/lane_b_ddr.sv)

### Autonomous bound repair

The [repair engine](../stage2/rtl/lane_b_ddr_repair.sv) prefetches
immutable dependency lines for an unvisited species while it scans
population slots. It still waits for the sparse upper-bound test
before queuing reaction metadata and evaluating propensities. If the
upper bound is unchanged, the engine stops issuing dependency reads
and waits for outstanding replies before reusing its line buffers.
This trades extra reads on skipped rows for fewer stalls on rows
that need repair. The seven-read credit limit is unchanged.

The v40 decoder permits up to four prefetched lines per scan plus
one line for each 16 updates. A skipped row can fill four banks.
A consumed row can have two partially occupied lines plus its full
lines. Earlier images retain their one-read-per-update ceiling. This
change was necessary when Jia legitimately read 5,290 lines for
4,954 repeat updates. The first attempt stopped at the old decoder
check. The complete v40 run above started from a fresh staging pass.

The repair controller also skips clean slots when walking the exit
logs. It preserves cyclic slot order, duplicate suppression, the
existing arithmetic and the fence between successive repair rows.
No network identifiers or model-specific rates enter the RTL.

## Protocol

The [runner](../study/w7_restore_board.py) uses the [v39 prepared-model
protocol](w7_restore.md) on the [five published inputs](w7_volume.md).
For each version it runs four passes, twice in each model order.
The order pattern is forward, reverse, reverse, forward on v39 and
the opposite on v40. Image order is fixed, with v39 measured first.
Vivado was closed for both timed runs. An earlier v39 run
overlapping routing was excluded in full before the comparison.
Repeated seeds test reproducibility and timing variation. They do
not provide additional independent statistical samples.

Each pass first evicts previous parameter vectors and stages all five
originals. A switch activates a parked original and runs it. A repeat
activates the same model and runs it again. The two-rate trial changes
two positive rates by +2.5% in forward order or −2.5% in reverse order
and runs the derived model. EGFR, FcεRI and ST each run six groups of
16 trajectories per ensemble. Lu and Jia each run 256 groups of 16.
ST uses 32 intervals per group and the other four use one.

End-to-end time starts with the prepared plan and includes any rate
conversion, activation or patching, 10G UDP transport, board setup,
simulation, result readback and endpoint reduction. Preparation,
initial staging, image loading and fixed-point C verification are
separate. Throughput divides summed accepted events by summed time.
The on-device execution timer excludes setup and host work. Recovery
time is included in elapsed time, while counters refer to successful
attempts. The paired audit checks per-seed proposals, updates and
events, full population hashes, and restoration writes. On the four
single-interval models it also checks the barrier, scan, patch,
hit and miss counts.

After the measurements, the verified v40 bundle was archived locally
and the board returned to v28. The first subsequent v28 BCR upload
failed with status `(44, 27128)`. The cause remains unknown. A fresh
five-chunk upload used no retries and the 10G check passed with
4,428,945 events and no latched fault.

## Reproduction

Use the project's 10G, Vitis, Vivado and C reference environment. Use
a fresh `--root` for all three benchmark commands when repeating the
experiment, as completed passes are resumable.

```powershell
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_w7_ddr_rapid_net --configurable 16 16
Push-Location stage3/build/img_w7_ddr_rapid_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 25
Pop-Location
./stage3/arm/build_ssab.ps1 -Rapid
python stage2/sim_w7_ddr.py --rapid --activity fceri_gamma2 --horizon 1 --no-saif
python stage2/sim_w7_ddr.py --rapid --activity Lu --activity-slots 1 --horizon 0 --no-saif
python stage2/sim_w7_ddr.py --rapid --activity egfr_net --activity-slots 7 --horizon 0.001 --no-saif
python stage2/sim_w7_ddr.py --rapid --activity Jia --horizon 0 --no-saif
python stage3/run_w7_ddr.py --restore --load --slots 16 --repeats 1
python study/w7_restore_board.py --rapid --run 39
python stage3/run_w7_ddr.py --rapid --load --check-capacity --slots 16 --repeats 1
python study/w7_restore_board.py --rapid --run 40
python study/w7_restore_board.py --rapid
```
