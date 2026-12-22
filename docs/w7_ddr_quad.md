# W7 v21 four-way cold selection

## W7 v20 versus W7 v21 on the ZC706

This is a W7 hardware experiment. The [system roadmap](work_plan.md#release-roadmap-and-current-priorities)
tracks adaptive hybrid MFK–SSA, statistical stopping, spatial scaling,
checkpointing and W8 separately. The measurements below are from
2026-12-22. The v20 numbers are a new baseline on the same bench.

### End-to-end result

The supervisor ran 1,024 trajectories of the 61,440-reaction decay model.
Each run produced 18,798,897 accepted events. Means and sample variances
agreed with the 64 groups of 16 C reference streams within 1.5 × 10⁻¹¹.
For the warm file-to-JSON path, elapsed time fell **14.9%**, throughput
rose **17.5%** and energy per accepted event fell **14.7%**.

| Warm file through JSON | W7 v20 | W7 v21 |
|---|---:|---:|
| Elapsed, s | 4.653 | 3.960 |
| Million accepted events/s | 4.041 | 4.747 |
| Gross board input, J | 73.99 | 63.10 |
| Energy, µJ/event | 3.936 | 3.357 |
| Average board power, W | 15.796 | 15.942 |

Three repeats read the file each time with a warm model cache,
resident program and measured event counts. A continuously connected
meter covered parsing, analysis, planning, dispatch, statistics and
serialization. CPU/GPU metering was off. The program used slightly
more average power during the run. The shorter duration saved energy.

A second test used `Session` with `board_meter="COM4"` and reopened
the meter for each call. The first full call took 8.528 / 7.855 s
including loading and analysis. Repeats took 4.852 / 4.108 s, including
connecting the meter and serializing results. The supervisor meters
production only, 4.422 / 3.749 s here. That interval consumed
70.13 / 59.53 J, or 3.731 / 3.166 µJ per accepted event.

### Sustained power tests

Pairs are **W7 v20 / W7 v21**. The strongest result was full-width
decay, with **18.4% more throughput and 15.7% less energy per event**.
The five-block case with one block outside the cache gained 14.4%.
BCR and the repair-only workload changed little.

| Workload | Jobs/window | Million events/s | CH1 W | nJ/event |
|---|---:|---:|---:|---:|
| BCR, four hot blocks | 40 | 43.316 / 44.026 | 15.109 / 15.135 | 349 / 344 |
| BCR, one hot block | 30 | 25.069 / 25.227 | 15.197 / 15.189 | 606 / 602 |
| BCR, all cold | 10 | 6.802 / 6.822 | 16.257 / 16.183 | 2,391 / 2,372 |
| Five blocks, four resident | 36 | 13.646 / 15.616 | 15.419 / 15.494 | 1,129 / 992 |
| Full-width decay | 64 | 4.406 / 5.218 | 16.044 / 16.056 | 3,637 / 3,068 |
| Strided repair | 100 | 1.002 / 1.069 | 16.256 / 16.491 | 16,225 / 15,366 |
| Full-width repair, all hot | 240 | 17.551 / 17.501 | 15.814 / 15.886 | 914 / 908 |

Configured idle averaged 14.791 / 14.766 W over five seconds. The
21 timed batches per image covered 1,520,110,500 accepted events and
4,558,656 final population entries checked against C. Windows lasted
3.60–7.91 s with 30–65 readings and a maximum gap under 127 ms.
There were no UDP retries in these batches. One W7 v21 window, the third
all-cold BCR repeat, included an automatic recalibration and replay.
Its 5.60 M/s and 2,919 nJ/event remain in the sample. The time and
energy of the discarded attempt are included, with only accepted output
counted. The reported median of three obscures this tail cost.

[W7 v20 traces](../study/results/w7_quad_20_energy.json) and
[W7 v21 traces](../study/results/w7_quad_21_energy.json) include
the archive hashes and CH1 samples in seconds relative to the start,
volts, amps and watts. The start and end are bracketed by readings.

## How the selector works

Image `55C10101` uses ARM server 21. It retains [v20](w7_ddr_pair.md)'s
61,440 reactions, 2,048 species, 128 blocks, 16 streams, five resident
subtrees and 33-word response header. One stochastic simulation lane
handles the model. The four-way operation is within a single cold lookup.

On a miss the FPGA resolves a group of 64 reactions and then one reaction
in that group. [Both stages](../stage2/rtl/lane_b_ddr_hp.sv) now read four
consecutive 64-bit masses per clock. The first pipeline stage forms
`a+b` and `c+d`. The next forms the inclusive prefixes `a`, `a+b`,
`a+b+c` and `a+b+c+d`. Four parallel unsigned subtractions compare
the residual with these prefixes. The earliest underflow wins. Equality
advances to the next positive mass. If none wins, the full sum is
subtracted before the next quartet. A group hit passes the original
residual less the preceding groups' mass to the leaf stage.

The partial sums live in pipeline registers. Storing them in another
tree would consume RAM and require extra writes for every bound change.
Here [repair](../stage2/rtl/lane_b_ddr_repair.sv) updates one mass and
one group total as before. The low two address bits select the bank.
The same four physical partitions also supply the parallel reads.

A group scan takes up to 16 reads. A 64-entry leaf group takes 16 aligned
reads, or 17 if its first reaction is unaligned. The first read masks up
to three preceding entries. The last read gives priority to the earliest
match, even when later words have stale data. The search can overlap
another stream's leaf search. The extra prefix stage adds one clock
per level before the first comparison, so very short searches may see
little benefit.

## Measurement method

The [comparison driver](../study/w7_pair.py) uses the same release flags,
workloads, timers and meter integration for both images. The benchmark
sequence starts with a fresh v20 baseline. Both programs communicate
with the same ZC706 over UDP on the Mellanox ConnectX-4 Lx 10 Gb/s port.
A check of 513 requests showed exactly 513 transmitted and 513 received
unicast packets on that adapter. The host explicitly binds the adapter's
IPv4 address. Programming and starting the server are separate one-time
steps. Simulation, status, model transfer and readback use the Ethernet
link.

A USB GW Instek GPP-3323 supplies CH1 at 12 V. The [supervisor](python_api.md#measuring-zc706-input-energy)
timestamps the reported watts at each query midpoint and integrates with
linear interpolation at both window edges. Gross DC input includes idle
time, regulators, fan and cable losses. It excludes the PC and the supply's
AC losses. Energy per event uses accepted board reactions. Rejected
proposals contribute to elapsed time and energy only.

The staged power tests use three windows per workload, each following at
least one second of warmup. Every window replays the same job many times.
The host clock covers all `ddr.run` calls including idle checks and Python
work between submissions. The separate short-job timing table uses the
direct call's internal `wall_s` for staged rate. C checks run after
timing. The 16 streams start at seed 73. Horizons are 0.1 for BCR, 0.5 for
the five-block case, 0.04 for strided repair and 0.02 for decay and
full-width repair. [Input generation](../stage3/w7_memory_cases.py)
is outside all timers.

Results are medians of the specified repeat calls or windows. Medians of
rates, watts and energy ratios are computed independently. First calls
are single observations. Images ran sequentially on one board. Host
jitter, temperature and the meter's sampling cadence limit conclusions
about small differences.

## Short jobs and time spent waiting for a cold reaction

Each pair is **W7 v20 / W7 v21**. These are 16-trajectory jobs measured
without the USB sampler. FPGA time covers launch through completion,
including repairs. Staged rate includes ARM setup and 10G transfers
after upload. First calls start with a private empty host cache. Direct
calls force an upload on the first call. The public supervisor uses the
default cached host energy meters. Session repeats reuse the loaded model.
File and session times run through JSON serialization, excluding process
startup and FPGA programming.

| Workload | Repeats | FPGA ms | Staged M/s | First s | Repeat ms |
|---|---:|---:|---:|---:|---:|
| BCR, adaptive | 12 | 87.358 / 87.358 | 43.444 / 43.908 | 2.090 / 2.115 | 172.28 / 173.88 |
| BCR, one hot | 8 | 163.006 / 163.220 | 25.122 / 25.119 | 2.156 / 2.189 | 242.91 / 245.88 |
| BCR, all cold | 6 | 639.355 / 637.054 | 6.794 / 6.822 | 2.603 / 2.733 | 722.61 / 719.84 |
| Five blocks, four resident | 8 | 115.571 / 100.281 | 13.649 / 15.805 | 1.087 / 1.105 | 162.08 / 145.36 |
| Five blocks, all resident | 8 | 25.707 / 25.707 | 57.278 / 56.183 | 0.986 / 0.994 | 70.28 / 70.09 |
| Full-width decay | 12 | 57.283 / 46.784 | 4.475 / 5.337 | 2.031 / 2.055 | 180.34 / 170.86 |
| Decay, 4,095-entry blocks, all cold | 6 | 73.629 / 57.926 | 3.729 / 4.632 | 2.066 / 2.055 | 195.91 / 183.47 |
| Strided repair | 12 | 30.077 / 28.462 | 1.012 / 1.056 | 2.632 / 2.603 | 157.29 / 159.55 |
| Full-width repair, all hot | 12 | 14.663 / 14.666 | 16.616 / 17.109 | 1.945 / 2.092 | 126.97 / 126.64 |
| BCR supervisor | 8 | 87.358 / 87.358 | — | 3.821 / 3.862 | 203.57 / 204.90 |
| BCR Session | 8 | 87.358 / 87.358 | — | 3.707 / 3.786 | 116.78 / 113.19 |
| Decay supervisor | 8 | 57.281 / 46.790 | — | 5.776 / 5.878 | 241.24 / 232.95 |
| Decay Session | 8 | 57.284 / 46.786 | — | 5.517 / 5.683 | 79.25 / 68.43 |

For full-width decay, scheduler wait for cold selection fell from
35.199 to 24.698 ms with the same 227,186 descriptor reads. That
accounts for the 10.50 ms reduction in FPGA time. When all five blocks
fit the cache the FPGA time stayed at 25.707 ms. A miss alone does
not guarantee a long search. All-cold BCR spent 425.174 / 422.874 ms
in the cold phase, a difference of just 0.5%. First calls remain
dominated by host costs.

## Hardware and correctness checks

* Vivado 2026.1 fully routed 100,152 nets at 200 MHz. Final setup and
  hold slack were +0.140 and +0.028 ns. The six bus-skew checks and
  439 RAM write-enable checks passed. The inherited network clock
  override still produces `Place 30-575`. Utilization is 49,770 LUTs,
  52,862 registers, 507.5 of 545 block RAM tiles and 86 DSPs. This is
  1,636 additional LUTs, 1,971 additional registers and one extra RAM
  tile relative to W7 v20.
* XSim passed 21,730 proposal transactions, 611 cold replays and four
  injected corruptions. The [selector test](../stage2/tb/tb_lane_b_ddr_pair.sv)
  checks both ends of every reaction interval at all four page
  alignments, 32,768 cases per selector, plus high-bit arithmetic,
  zero masses and signed changes. The nine prior DDR variants passed.
  The standard software suite passed 383 tests. All eight additional
  large-model SBML tests passed in a separate run.
* The [capacity and startup checks](../study/results/w7_ddr_quad_bcr16.json)
  exercised 61,440 reactions, 2,048 species, 128 blocks, 16 slots and
  245,760 dependencies. Image loading and ARM startup took 65.26 s.
  Forced PL DRAM recalibration took 755 ms. The verified archive is
  `img_w7_ddr_quad_net`.
* Both versions matched deferred C on 454,512 final population entries
  in the [90 stress runs](../study/results/w7_quad_21_stress.json)
  and [slot sweep](../study/results/w7_quad_21_slots.json). Selection
  counts, barriers, updates, scans and external read counts matched.
  The [async check](../study/results/w7_quad_21_async.json) exercised a
  model change and recovery on an open session.

## Reproduction

Use the [tool and IP setup](w7_ddr_pipe.md#reproduction) in
`stage3/build/img_w7_ddr_quad_net`. Give `stage3/synth/build_image.tcl`
the arguments `-tclargs 1 2 1 61440 0 12`. Check route status, setup,
hold, RAM enables and skew before programming. Start with the verified
v20 bundle serving. Set the local IPv4 address and supply port for
your installation and use a fresh output directory.

```powershell
python -m pip install -e ".[meter]"
python stage2/sim_w7_ddr.py --quad
./stage3/arm/build_ssab.ps1 -Quad
$env:SSA_NET_LOCAL = "169.254.73.151"
$out = "stage3/build/v21_comparison"
python study/w7_pair.py $out --series quad --measure 20 --board-meter COM4
python stage3/run_w7_ddr.py --quad --load --check-capacity --slots 16 --repeats 4 --audit-seeds 79 89 --output "$out/board.json"
python stage3/w7_memory_cases.py --quad --verify "$out/stress.json"
python stage3/w7_memory_cases.py --quad --sweep --verify "$out/slots.json"
```

After archiving the checked bitstream and ARM server, run the session
and timing checks.

```powershell
python stage3/w7_memory_cases.py --quad --session --verify "$out/async.json"
python study/w7_pair.py $out --series quad --measure 21 --board-meter COM4
python study/w7_pair.py $out --series quad
```

Use `--pair` for the v20 memory tests before changing images. To
check the published measurements offline, run
`python study/w7_pair.py --series quad`. The audit checks release
identities, work counts, traffic, timing windows and the integrals of the
stored meter traces. The earlier v19/v20 comparison remains available
without the series argument.
