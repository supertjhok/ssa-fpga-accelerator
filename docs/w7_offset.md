# W7 v38 arbitrary-address descriptor updates

On the ZC706 over 10G, changing a late rate in the 58,276-reaction
FcεRI Gamma 2 network cut median setup from **44.19 to 18.44 ms**.
A 16-trajectory call fell from **215.03 to 186.52 ms**. With six
groups sharing one update, changing two rates improved end-to-end
throughput by **2.2%** in matched repeat trials. The benefit depends
on which descriptors change and how many trajectories share the cost.

v38 is an opt-in programmable image. It keeps the [v37 bank of 16
models](w7_resident.md) and uses the same Python rate edits. The ARM
now sends the FPGA just the changed descriptor pairs and the associated
overflow metadata, wherever they fall in the packed network. No
network-specific RTL or changes to the stochastic algorithm are required.

[Board measurements and per-call counters](../study/results/w7_offset_board.json) ·
[Transfer code](../stage3/arm/ssab_offset.h) ·
[AXI reader](../stage2/rtl/lane_b_ddr_hp.sv)

## FcεRI rate edits by position

Each row gives medians over four trials at the same packed positions,
with distinct rate vectors. Each call runs one group of 16 trajectories.
The table shows **v37 → v38**. Setup is timed on the ARM and includes
restoring the simulation state. The last column includes the host work.

| Changed records | PL DDR lines | Setup (ms) | End to end (ms) |
|---|---:|---:|---:|
| First live rate | 1 → 1 | 17.96 → 18.05 | 180.16 → 185.93 |
| Last live rate | 45,852 → 2 | 44.19 → 18.44 | 215.03 → 186.52 |
| First and last | 45,852 → 3 | 44.24 → 18.40 | 220.30 → 189.37 |
| Four adjacent | 17 → 2 | 17.96 → 18.00 | 183.28 → 179.62 |
| Six crossing the metadata boundary | 12,292 → 5 | 27.87 → 18.02 | 189.45 → 180.21 |
| 64 scattered | 45,852 → 97 | 47.47 → 19.61 | 208.20 → 180.49 |

The firmware counts completed tagged lines. All 48 calls used warm
tables and matched the expected counts. A late edit at packed index
58,138 needs the descriptor pair and its overflow metadata pair.
It also shrank the separate HP0 setup command list from 4,829,440
to 3,362,304 bytes because v38 skips unchanged local metadata.
Both changes contribute to the savings. The remaining setup time
includes restoring population counts and affected selector blocks.
A one-line edit near the start saves no traffic. Small differences
in host timings across four observations should be treated cautiously.

## Five published models

Each cell reports **mean seconds / million accepted events per second**
over two passes, with throughput computed from summed events and elapsed
time. Switch includes selecting a parked original and running it. Two
rates includes the edit and the entire subsequent ensemble. The main
table retains the two thermal recovery events.

| Model | Switch v37 | Switch v38 | Two rates v37 | Two rates v38 |
|---|---:|---:|---:|---:|
| EGFR | 0.9571 / 17.559* | 0.5874 / 28.609 | 0.5607 / 29.968 | 0.5563 / 30.205 |
| FcεRI Gamma 2 | 1.0204 / 0.874 | 1.0183 / 0.875 | 1.0180 / 0.904 | 1.6569 / 0.556* |
| ST | 2.7550 / 9.060 | 2.7488 / 9.080 | 2.7500 / 9.077 | 2.7419 / 9.104 |
| Lu | 0.2259 / 9.114 | 0.2256 / 9.127 | 0.2266 / 9.082 | 0.2266 / 9.082 |
| Jia | 0.1344 / 0.495 | 0.1318 / 0.505 | 0.1073 / 0.620 | 0.1080 / 0.616 |

\* A v37 EGFR switch recalibrated PL DRAM and took 1.3543 s. A v38
FcεRI rate trial triggered a thermal discard and replay. Its 2.3583 s
includes that recovery. The successful retry reloaded 50,819 lines
from a cold start. The other v38 rate trial wrote three lines.

Across the six groups in a warm EGFR rate trial, writes fell from
1,875 lines to two. Across all 32 intervals of each of six groups in
ST, writes fell from 33,048 to 7,380 including full first intervals.
Execution dominates the total in both cases. Lu and Jia each saved
one line, with little change in elapsed time.

### Repeat measurements

To check the two affected comparisons, we repeated EGFR and FcεRI
in forward, reverse, reverse and forward order on each version.
Before each pass, 16 unrelated parameter vectors evicted previous
targets. Each edit used a fresh patch. The same four observations
per version gave the following averages.

| Operation | v37 seconds / M events/s | v38 seconds / M events/s | First group setup v37 → v38 |
|---|---:|---:|---:|
| EGFR switch | 0.5759 / 29.184 | 0.5738 / 29.289 | 7.78 → 7.62 ms |
| EGFR two rates | 0.5604 / 29.987 | 0.5569 / 30.173 | 4.26 → 2.79 ms |
| FcεRI two rates | 1.0172 / 0.905 | 0.9958 / 0.924 | 44.07 → 18.42 ms |

These three comparisons had no recovery events. The separate FcεRI
switch control had one thermal replay on v37 (2.3101 s). Including it,
switches averaged 1.3423 s on v37 and 1.0198 s on v38. Switching must
reload all tables and the main switch results were nearly identical.
For the FcεRI rate trial the firmware reported 45,852 lines on all
four v37 runs and three on all four v38 runs. The time saved applies
once per edit. The five subsequent groups already reuse the updated
tables on both versions.

## Protocol and validation

The [runner](../study/w7_offset_board.py) uses the five
[published models and volume schedules](w7_volume.md) and the
[v37 trial design](w7_resident.md). It forces an initial upload of
each original model. Each pass switches to each original in turn,
runs an ensemble, changes two positive rates and runs another ensemble.
One edit targets a channel with maximal initial activity among eligible
varying channels. The other targets the last remaining positive rate
in packed order. The forward pass increases both rates by 2.5% and the
reverse pass decreases them by 2.5%. These probes test parameter updates.
They do not estimate biological parameters.

v37 ran forward then reverse and v38 ran reverse then forward. Each
matched pair used identical rates, seeds and fixed-point layouts. The
signalling models used 96 trajectories per ensemble, Lu and Jia used
4,096 each. ST used 32 time intervals and the others used one.
The prepared-plan timer includes rate conversion, activation or patching,
10G transport, board setup, execution, readback and endpoint reduction.
It excludes image loading, model preparation, initial staging and C replay.
The position sweep measures through readback and reshaping of the 16
trajectories without the ensemble reduction.

Initial preparation of the five plans took 0.96–1.17 s and staging
took 0.19–0.20 s per pass. Counting the panel, position sweep and
controls, each version completed 35,840 measured trajectories with
324,458,430 accepted events. Every final population matched fixed-point
C replay. The paired checks also compare event counts, proposals,
updates and final population hashes. The timed calls reported no UDP
retries. Recovery attempts add elapsed time, and the per-call line
counts describe the final successful attempt.

Vivado 2026.1 routed all 159,201 routable nets at the same 166.67 MHz
solver clock, with worst setup slack +0.163 ns and hold slack +0.020 ns.
The design uses 118,833 LUTs (54.36%), 89,486 registers, 537 of 545
block RAM tiles and 117 DSPs. XSim checked addressed transfers under
backpressure, invalid ranges, failed acknowledgments and the v37 full
upload command. The FcεRI activity replay accepted 9,060 events.
The [10G bring-up record](../study/results/w7_offset_bringup.json)
includes the image hashes, PL DRAM recalibration and restoration, and
full-capacity checks with 61,440 reactions, 4,096 species, 245,760
dependency edges, 128 blocks and 16 slots.

## How the update works

A descriptor contains one packed reaction. Two descriptors share a
32-byte payload in a tagged 64-byte PL DDR line. The first 24,576
reactions have local repair metadata. Later reactions also have an
overflow copy of that metadata in PL DDR. The dependency array is
immutable during a rate update.

| Absolute line numbers | Payload | Addressed updates |
|---|---|---|
| 0–30,719 | Two reaction descriptors | Yes |
| 30,720–46,079 | Sixteen dependency edge IDs | No |
| 46,080–64,511 | Two overflow repair records | Yes |

For packed index `j`, the descriptor line is `j // 2`. When
`j >= 24576`, the overflow line is `46080 + (j - 24576) // 2`.
The firmware marks each edited reaction in a bitmap and accumulates
edits until the next launch. It merges edits to the same line and
coalesces consecutive lines into transfers. Whole pairs are read from
the PS copy, preserving unchanged neighbors. An unmodified gap ends
the transfer. The same bitmap controls local metadata reloads and
works at changing-volume boundaries.

The ARM flushes each source range and programs HP0 word register 131
with its aligned PS address. On v38 only, register 176 accepts the
absolute starting PL line in the high 16 bits and line count in the
low 16 bits. The RTL checks a 17-bit exclusive end and rejects empty,
misaligned, wrapping or out-of-region requests. The MIG bridge retains
its address tag, redundant copy and acknowledgment checks. Register
132 retains the original region-based full upload command.

This optimization applies to valid warm tables. Switching to a parked
model, rebuilding the first interval of a segmented schedule or
recovering from PL DRAM recalibration still requires full setup.
Affected selector blocks can also need tree and population restoration.
The FPGA still executes one programmable 16-slot W7 engine.

## Using v38

With server 38 and image `0x55CC0101` loaded, use the
[v37 parameter-trial interface](w7_resident.md) with the new variant.

```python
from ssafpga import ddr, images, w7_envelope

base = w7_envelope.compile_model(model, horizon, laws, variant=images.W7_DDR_OFFSET)
ddr.upload(link, base.program)
baseline = base.run_groups(link, seeds)
trial = base.with_rates({reaction_index: new_count_rate})
upload = ddr.upload(link, trial.program)
results = trial.run_groups(link, seeds)
```

The rate map uses original zero-based indices. The plan translates
these to the packed permutation. For a single interval, inspect
`row["written_lines"]` and `row["warm_tables"]` on the first returned
group. Segmented runs expose `written_lines` and `incremental` in
each element of `row["windows"]`. A host-side patch acknowledgment
alone cannot establish the amount written to PL DDR.

## Reproduction

Use the established 10G, Vivado and C reference environment and the
[published model files](w7_volume.md). Use a fresh benchmark directory.
The synthesis step creates a new image. The v37 bitstream lacks the
addressed transfer register.

```powershell
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_w7_ddr_offset_net --configurable 16 16
Push-Location stage3/build/img_w7_ddr_offset_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 23
Pop-Location
./stage3/arm/build_ssab.ps1 -Offset
python stage2/sim_w7_ddr.py --offset --activity fceri_gamma2 --horizon 1 --no-saif
python stage3/run_w7_ddr.py --resident --load --slots 16 --repeats 1
python study/w7_offset_board.py --run 37 --order forward
python study/w7_offset_board.py --run 37 --order reverse
python study/w7_offset_board.py --run 37 --sweep
python stage3/run_w7_ddr.py --offset --load --check-capacity --slots 16 --repeats 1
python study/w7_offset_board.py --run 38 --order reverse
python study/w7_offset_board.py --run 38 --order forward
python study/w7_offset_board.py --run 38 --sweep
python study/w7_offset_board.py --run 38 --control
python stage3/run_w7_ddr.py --resident --load --slots 16 --repeats 1
python study/w7_offset_board.py --run 37 --control
python study/w7_offset_board.py
```
