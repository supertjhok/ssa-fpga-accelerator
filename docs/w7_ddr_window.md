# W7 v24 programmable repair prefetch

The [v23 pipeline](w7_ddr_ii2.md) can issue an update every two clocks.
Its eight-token queue can hold only four complete pairs of spilled
reaction records on a contiguous walk. The goal of v24 is to keep more
of the existing seven read credits busy without changing the bridge.

## Measured on the ZC706 over 10G

On 2026-12-22 the strongest improvements were on long dependency rows.
Staged throughput rose **10.3%** with resident selections and **8.5%**
with strided access. BCR and coupled EGFR each spent less than 1% of
FPGA time on repair. Their FPGA execution times barely changed.

Every pair below is **v23 → v24**. The GPP-3323 measured the ZC706
at CH1 before regulator losses, with host PC power excluded. Gross
energy counts everything drawing power through that input. The above-idle
estimate subtracts the mean of two five-second idle readings bracketing
the staged cases for each release (15.348 → 15.342 W). It includes changes
in memory, ARM, networking and cooling. Small differences can be
sensitive to background load, thermal history and meter sampling.

| Workload | Staged M accepted events/s | Gross DC µJ/event | DC above idle nJ/event | FPGA ms | Warm file to moments JSON ms |
|---|---:|---:|---:|---:|---:|
| [61,440 long repairs, resident selections](../study/results/w7_window_24_repair60.json) | 21.584 → 23.812 | 0.756 → 0.682 | 47.7 → 37.3 | 11.170 → 10.023 | 122.19 → 120.93 |
| [61,440 strided repair](../study/results/w7_window_24_stride60.json) | 1.471 → 1.597 | 11.573 → 10.789 | 1153.7 → 1156.1 | 18.374 → 16.478 | 149.52 → 145.71 |
| [61,440 diffuse decay](../study/results/w7_window_24_decay60.json) | 6.403 → 6.647 | 2.598 → 2.500 | 208.8 → 191.4 | 37.137 → 36.005 | 159.34 → 159.87 |
| [16,384 local repair](../study/results/w7_window_24_repair.json) | 18.984 → 19.979 | 0.855 → 0.819 | 46.0 → 45.0 | 11.259 → 10.725 | 52.54 → 53.77 |
| [24,388 BCR, four blocks](../study/results/w7_window_24_bcr.json) | 44.081 → 44.478 | 0.356 → 0.354 | 8.2 → 8.6 | 86.631 → 86.594 | 174.78 → 174.19 |
| BCR, one block | 25.264 → 25.553 | 0.624 → 0.618 | 16.6 → 17.4 | 162.752 → 162.724 | 243.57 → 243.30 |
| BCR, all cold | 8.246 → 8.269 | 2.049 → 2.045 | 187.3 → 189.4 | 525.059 → 525.125 | 609.38 → 608.38 |
| [21,593 coupled EGFR](../study/results/w7_window_24_egfr5.json) | 38.566 → 39.287 | 0.407 → 0.399 | 8.7 → 8.9 | 61.214 → 61.204 | 141.54 → 142.46 |
| 20,480 reactions, four of five blocks | 16.862 → 16.887 | 0.952 → 0.952 | 42.4 → 42.7 | 93.339 → 93.354 | 140.21 → 139.86 |

Staged numbers are medians of three measured windows including ARM and
10G service, with the model already uploaded. The last two columns use
separate timing trials of 16 trajectories, excluding the cold first call.
See the [v23](../study/results/w7_window_23_energy.json) and
[v24](../study/results/w7_window_24_energy.json) traces. Each release
processed 1,961,339,910 accepted events and 767,457,780 updates in the
staged windows. The C comparison checked 7,130,496 population values per
release. No UDP retries or thermal replays occurred in these windows.
Versions ran sequentially, v23 first. We repeated the entire v24 timing
and DC series after simulation stopped to remove concurrent CPU load.
The earlier concurrent trial is excluded. Image loading is separate.

### Public API and rate fitting

* **1,024 diffuse decay trajectories**, 18,798,897 accepted events per
  call. Three warm file-to-JSON runs gave median times of **3.426 → 3.333 s**
  (ranges 3.425–3.469 and 3.328–3.371 s), 5.487 → 5.640 M/s and gross
  3.031 → 2.919 µJ/event. Above-idle board energy was 199 → 181 nJ/event.
  Gross energy ranges overlapped (2.840–3.063 and 2.884–2.932 µJ/event).
* The first session calls for those 1,024 trajectories took 7.302 → 7.431 s.
  Retained sessions took 3.627 → 3.516 s warm, including serialization.
  Their production-only power windows gave 2.723 → 2.786 µJ/event.
* For 16 diffuse decay trajectories through the supervisor, the first
  file call took 5.780 → 5.853 s, a warm call 223.42 → 216.97 ms and
  a warm retained session 63.91 → 61.25 ms.
* Three 40-point [v23](../study/results/w7_window_23_rates.json) and
  [v24](../study/results/w7_window_24_rates.json) windows took
  94.42 → 91.09 ms per point including a rate edit and JSON. Median
  throughput was 3.157 → 3.272 M/s and gross energy 5.090 → 4.942 µJ/event.

## Power boundaries

For the independent rail pass, [v23](../study/results/w7_window_23_rails.json)
and [v24](../study/results/w7_window_24_rails.json) ran the same jobs
as the staged tests. The UCD90120A sampled five rails every 20 ms via
the existing [ARM core 1 logger](../stage3/arm/pwrmon1.c). Global-timer
markers from 10G telemetry commands bracket each GPP interval. The
[reader](../study/w7_rails.py) checks duration agreement within 10 ms,
sample count, work and raw records. Both runs had zero failed sweeps.
JTAG bootstrapped and retrieved this diagnostic log. Core 0 served the
workloads exclusively over 10G. The main comparison above ran without
the rail logger, which added about 0.10 W at idle.

**VCCINT** supplies the PL core and BRAM on this board. It includes
infrastructure logic. The five-rail sum adds VCCAUX, VCC1V5_PL, VADJ
and VCC3V3, including shared and off-chip loads. The controller omits
PS and transceiver supplies, the fan and conversion losses. There is
no direct measurement here of just the solver or of the entire Zynq
package. For device comparisons, match energy boundaries, event counts
and timing intervals. Keep gross energy alongside baseline-subtracted
energy because running faster also reduces the time spent paying for
idle power.

| Workload | VCCINT W | VCCINT gross µJ/event | VCCINT above idle nJ/event | Five rails gross µJ/event | GPP gross µJ/event in same pass |
|---|---:|---:|---:|---:|---:|
| Long repairs | 4.445 → 4.471 | 0.202 → 0.187 | 5.7 → 6.2 | 0.354 → 0.326 | 0.751 → 0.693 |
| Strided repair | 4.678 → 4.674 | 3.147 → 2.927 | 240 → 218 | 5.556 → 5.176 | 11.581 → 10.853 |
| Diffuse decay | 4.485 → 4.503 | 0.687 → 0.677 | 25 → 27 | 1.216 → 1.197 | 2.570 → 2.506 |
| Local repair | 4.644 → 4.659 | 0.243 → 0.234 | 17.0 → 16.9 | 0.402 → 0.387 | 0.857 → 0.822 |
| Resident BCR | 4.564 → 4.555 | 0.103 → 0.103 | 5.5 → 5.2 | 0.166 → 0.167 | 0.356 → 0.358 |
| Coupled EGFR | 4.565 → 4.564 | 0.119 → 0.119 | 6.4 → 6.3 | 0.192 → 0.193 | 0.410 → 0.410 |

For v24 strided repair the 4.674 W PL core rail represented about 27%
of 17.271 W input. The five monitored rails totaled 8.279 W. The core
rail was already at 4.324 W idle (4.322 W on v23). The lower gross
energy is primarily a throughput effect. The small differences above
idle are less stable, particularly for the paired walk. Subtracting
idle DC yields nearly flat incremental strided energy in the main pass
and a modest reduction in the second pass. A fixed board-to-FPGA
conversion factor would obscure this workload dependence.

### Vivado cross-check

The [routed estimates](../study/results/w7_window_power.json) use Vivado
2026.1 on the same images. XSim replayed the native firmware's 490,800
setup commands and DDR contents for the 61,440-reaction long-repair case.
The switching activity interchange format (SAIF) capture spans the
staged start to idle. Both runs matched the reference candidate count,
294,427 accepted events and final populations. Time was 9.583 → 8.670 ms
with the behavioral memory interface versus 11.170 → 10.023 ms on
hardware. The clock and memory model do not reproduce physical stalls
exactly.

| Power estimate | v23 | v24 |
|---|---:|---:|
| Whole chip, default activity | 9.002 W | 8.946 W |
| Whole chip, W7 activity applied | 7.835 W | 7.852 W |
| VCCINT plus VCCBRAM, W7 activity applied | 3.452 W | 3.469 W |
| W7 hierarchy dynamic power | 2.572 W | 2.583 W |
| Repair within W7, dynamic power | 1.136 W | 1.143 W |
| Nets annotated across design | 24,826 / 165,873 | 25,099 / 165,981 |

Confidence is **low**. Only about 15% of full-design nets matched.
The trace covers the solver. It excludes the ARM, Ethernet and MIG
physical interface. Clocks use timing constraints and the chip estimate
includes a modeled PS7 contribution of 1.672 W. Vivado reported unknown
states on some data buses and excessive set/reset activity, including
logic feeding the repair bank multiplexer, ARP and memory calibration.
The simulated solver reset stayed low for both entire windows.
No activity overrides were fitted to the meter. The annotated core
plus BRAM estimate is about 1 W below the measured rail, and even the
sign of the small chip-level change depends on the activity assumptions.
Use rail measurements for energy comparisons.

## Data path

* A token represents one dependency edge. The scanner records whether
  the edge needs a new external pair and which half of the pair it uses.
  Local records and reused pairs occupy tokens without spending credits.
* The token and reply rings both grow from 8 to 32 entries. Each pointer
  includes a wrap bit. Every response has an outstanding token until
  issue, even if all reads return before the pipeline consumes them.
* The CSR line buffers grow from two to four. A misaligned window of
  32 edges can span three 16-edge lines. The fourth bank can accept
  another in-row line. The bank selector starts at the row's actual
  first line and releases each bank only after the last edge issues.
* Dependency lines and metadata still share **seven** bridge credits.
  The MIG clock crossing, in-order return tags, two-clock repair pipeline
  and 41-word telemetry header are unchanged. No model information is
  embedded in the image. The same programmable compiler, 61,440-reaction
  and 2,048-species limits, five resident blocks, 128 total blocks,
  16 trajectory slots and rejection SSA semantics apply.

### Remaining stalls

On the paired full-width walk, the metadata peak increased from four
to seven. The counters below show median clocks per update over the
meter windows. Credit blocking can coincide with pipeline work or other
waits and is excluded from the launch sum.

| Workload | Launch | CSR + token waits | Metadata wait | Scanner credit blocking |
|---|---:|---:|---:|---:|
| Long repairs | 3.776 → 3.033 | 0.084 → <0.001 | 1.691 → 1.033 | 0 → 0.995 |
| Strided | 4.003 → 3.441 | 0.084 → <0.001 | 1.919 → 1.440 | 0.678 → 1.402 |
| Local | 2.211 → 2.001 | 0.211 → 0.001 | 0 → 0 | 0 → 0 |

The paired scanner now reaches the credit limit. Metadata waits still
consume 34% of launch clocks on paired rows and 42% on strided rows.
Reducing reads is the next priority for repair. The 20,480-reaction
four-bank workload had no repairs and spent 93.34 ms on the FPGA
in both versions. It provides a separate test for cold selection.

## Implementation and checks

Vivado 2026.1 routed 111,073 nets at 200 MHz with zero routing errors.
Setup slack was +0.073 ns and hold slack was +0.010 ns. All six bus-skew
constraints passed, all 439 RAM checks passed and bank 33 used bank 34
for DCI. Version 24 uses 54,485 LUTs (+71), 57,824 registers (+35),
507.5 of 545 RAM tiles and 86 DSPs. The image ID is `0x55C40101` and
the ARM server reports 24.

Both simulations passed 65,536 selector boundary cases and 23,380
transactions. The maximum token count was 8 and 32 respectively,
with seven pending reads on both. The longer rows cross bank and ring
boundaries, combine local and spilled records, and test recovery
after corrupting an in-flight line. Hardware telemetry counts pending
reads and stalls. Token occupancy was observed in simulation only.

The [startup check](../study/results/w7_ddr_window_bcr16.json) includes
the 80.83 s one-time bootstrap, recalibration and restoration, independent
BCR seeds and a 128-block, 245,760-edge capacity test. Both releases
were archived separately. The v24 checks covered
[90 stress runs](../study/results/w7_window_24_stress.json),
[1–16 slots](../study/results/w7_window_24_slots.json),
[asynchronous operation and stale-model recovery](../study/results/w7_window_24_async.json)
and [batched rate edits](../study/results/w7_window_24_batches.json).

## Where spare LUTs can help

75.08% of LUTs are unused, but only 70,400 sites can act as distributed
memory and 7,283 of those are already used as memory or shift registers.
Routing, read ports and clock-enable fanout reduce the usable budget
further. BRAM is 93.12% occupied.


### Keep common repair records on chip

The [offline study](../study/w7_templates.py) checks two encodings against
the same compiled networks. A dictionary stores the 4,095 most frequent
exact combinations of factors and rate, with one escape code. The
alternative stores two 11-bit species IDs, a two-bit order or escape,
the 32-bit coefficient and a seven-bit block ID. This **63-bit record**
recovers the 12-bit leaf offset by subtracting the block's first reaction
index. The second falling-factorial decrement is one exactly when both
IDs match. Order three and four use the existing DDR path. Each rate edit
can replace the corresponding coefficient independently.

| Compiled network | Records | Dictionary hits | Inline hits |
|---|---:|---:|---:|
| BCR | 24,388 | 9,611 | 24,388 |
| Five coupled EGFR compartments | 21,593 | 7,683 | 21,593 |
| Diffuse decay, spilled portion | 36,864 | 36,864 | 36,864 |
| Resident selections with long repairs, spilled portion | 36,864 | 36,864 | 36,864 |
| Strided repair, spilled portion | 36,864 | 36,864 | 36,864 |

These are static counts. BCR and coupled EGFR already fit below the
24,576-record BRAM threshold. They test whether the encoding generalizes.
The synthetic full-width walks have just one or two unique spilled
templates. Extrapolating dictionary effectiveness from those walks
would substantially overstate its value.

A full spill array would need 36,864 × 63 bits, at least **36,288
memory-capable LUTs** at ideal 64-bit packing, before bank selection,
pipelining and routing. Start with one 4,096-record bank (4,032 LUTs
minimum), then test additional banks with the same DDR fallback.
For partial coverage, place banks on the most frequently repaired
ranges using observed row traffic. Check inline and escaped records in
one row, odd block starts, repeated reactants, rate edits, reset and
image changes. This is a software feasibility check. All measured
hardware runs use the original 107-bit repair format.

### Other programmable experiments

* **Stream dependency runs.** Have the compiler find exact sequences of
  reaction IDs in each row. Encode them as start, stride and length.
  Generate IDs in order and keep a literal mode for irregular lists.
  This frees DDR credits for metadata and removes edge stalls without
  changing the reaction permutation. Measure escaped edges and requests
  per update on held-out networks.
* **Avoid scanning eight groups at a time.** With 61,440 reactions and
  at most 128 blocks there are at most 1,087 nonempty 64-reaction
  groups. Replace the rectangular 8,192-entry group store with compact
  per-block bases. A 64-bit total per group needs under 70 kbit before
  replication. Use LUTs for bank selection and a pipelined prefix tree.
  Verify odd boundaries, same-group forwarding and bit-identical
  selection. Test first with no resident blocks.
* **Exploit independent trajectories.** Try two proposal front ends
  sharing the model. Issue simultaneously only for different physical
  banks. Serialize conflicts, tag each proposal with the bounds version,
  retire in the original order and replay stale work from its saved RNG
  state. Measure conflict and replay rates before duplicating the
  arithmetic. Five more copies of the BRAM-heavy subtrees cannot fit.

## Reproduction

Use the [tool prerequisites](w7_ddr_pipe.md#reproduction). Build the common
configurable package, run both simulations and implement the new image.

```powershell
$build = "stage3/build/img_w7_ddr_window_net"
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 $build --configurable 16 16
python stage2/sim_w7_ddr.py --ii2
python stage2/sim_w7_ddr.py --window
./stage3/arm/build_ssab.ps1 -Window
Push-Location $build
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 15
Pop-Location
```

Check timing, bus skew, routing, RAM enables and bank 33 DCI before
programming. Start with the verified v23 release idle. Set the address
and CH1 meter port for the local setup. Use a fresh output folder.
For rail runs, build `pwrmon1` in the ARM workspace as described in the
[stage 3 guide](../stage3/README.md). Verify that core 0 ends below
`0x01000000` and the log buffers at `0x0F000000` and `0x0F100000` are
unused. On both measured ELFs the last core 0 load segment ends at
`0x00E32C40` (exclusive). Allow the logger's debug server to exit
before switching images.

```powershell
$env:SSA_NET_LOCAL = "169.254.73.151"
$out = "stage3/build/v24_comparison"
python study/w7_pair.py $out --series window --measure 23 --board-meter COM4
python study/w7_rates.py $out --series window --measure 23 --board-meter COM4
python study/w7_rails.py $out --measure 23 --board-meter COM4
python stage3/run_w7_ddr.py --window --load --archive --check-capacity --slots 16 --repeats 4 --audit-seeds 79 89 --output "$out/board.json"
python stage3/w7_memory_cases.py --window --verify "$out/stress.json"
python stage3/w7_memory_cases.py --window --sweep --verify "$out/slots.json"
python stage3/w7_memory_cases.py --window --session --verify "$out/async.json"
python study/w7_rates.py $out --series window --check-batches
python study/w7_pair.py $out --series window --measure 24 --board-meter COM4
python study/w7_rates.py $out --series window --measure 24 --board-meter COM4
python study/w7_rails.py $out --measure 24 --board-meter COM4
python study/w7_pair.py $out --series window
python study/w7_rates.py $out --series window
python study/w7_rails.py $out
```

The optional power study needs both routed checkpoints. Run after
generating the comparison networks. Each solver replay writes a large
raw SAIF in its ignored build folder. The reduced SAIF retains scalar
and single-index signals, omitting individual bits of multi-dimensional
arrays. The Tcl step maps the DUT into the board hierarchy and writes
`power_saif.txt`, `power_advisory.txt` and the unmatched-net list.
Run these separately from host timings.

```powershell
$m = "stage3/build/w7_memory_cases"
python stage2/sim_w7_ddr.py --ii2 --activity "$m/repair60.net" --horizon .02
python stage2/sim_w7_ddr.py --window --activity "$m/repair60.net" --horizon .02
vivado -mode batch -source stage3/synth/w7_power.tcl -tclargs ii2
vivado -mode batch -source stage3/synth/w7_power.tcl -tclargs window
python study/w7_templates.py BCR "$m/egfr5.net"
python study/w7_templates.py --T .02 "$m/decay60.net" "$m/repair60.net"
python study/w7_templates.py --T .04 "$m/stride60.net"
```
