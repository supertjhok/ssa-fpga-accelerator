# W7 v23 programmable two-clock repair

This extends the [v22 implementation](w7_ddr_burst.md) and the
[programmable network plan](w7_programmable_plan.md). Both builds accept
the same runtime model and retain the same integer rejection SSA, draw
order, shared bounds, 16 trajectory slots, 128 blocks, five resident
banks, PL DDR3 layout, 10G transport and temperature safeguards.
Capacity stays at 61,440 reactions and 2,048 species, subject to the
existing order, address and arithmetic limits. No reaction graph or
kinetic coefficients are embedded in the hardware.

## ZC706 results over 10G

Measured on 2026-12-22. The largest gains were on long rows whose
repair records fit in BRAM. Spilled records limited sustained issue.
BCR and coupled EGFR spent under 1% of their FPGA time in repair on
v22, so reducing that time had little effect on total execution.

Every pair is **v22 → v23** from fresh runs in this comparison.
Throughput and energy are medians of the same three staged windows.
Staged time includes ARM service and 10G for a previously uploaded
model. The last column is a separate warm end-to-end measurement of
16 trajectories from reopening a file through compilation cache lookup,
board execution and moments JSON. The [v22](../study/results/w7_ii2_22_energy.json)
and [v23](../study/results/w7_ii2_23_energy.json) power records include
bracketing samples for reintegration.

| Workload | Staged M accepted events/s | Gross µJ/event | Warm file to moments JSON, ms |
|---|---:|---:|---:|
| [16,384 local repair](../study/results/w7_ii2_23_repair.json) | 16.707 → 19.015 | 0.960 → 0.851 | 56.45 → 53.09 |
| [61,440 resident selections, long repairs](../study/results/w7_ii2_23_repair60.json) | 19.943 → 22.225 | 0.818 → 0.737 | 122.64 → 127.04 |
| [61,440 strided repair](../study/results/w7_ii2_23_stride60.json) | 1.392 → 1.480 | 12.216 → 11.462 | 150.87 → 150.98 |
| [61,440 diffuse decay](../study/results/w7_ii2_23_decay60.json) | 6.368 → 6.487 | 2.639 → 2.557 | 158.73 → 161.63 |
| [24,388 BCR, four blocks](../study/results/w7_ii2_23_bcr.json) | 44.774 → 44.098 | 0.351 → 0.356 | 170.51 → 176.19 |
| BCR, one block | 25.536 → 25.274 | 0.620 → 0.624 | 242.09 → 244.30 |
| BCR, all cold | 8.264 → 8.244 | 2.049 → 2.051 | 605.50 → 604.78 |
| [21,593 coupled EGFR](../study/results/w7_ii2_23_egfr5.json) | 39.342 → 38.599 | 0.400 → 0.405 | 141.52 → 142.81 |
| 20,480 reactions, four of five blocks | 16.964 → 16.732 | 0.950 → 0.962 | 141.28 → 139.42 |

Small host-time differences are sensitive to jitter. The images ran in
sequence, v22 first. A v23 thermal replay during one of three single-block
BCR windows is included in that window's gross energy and elapsed time.
Only successful events count. Idle board power was 15.382 → 15.326 W.
The staged windows recorded zero UDP retries on either version.

### Public API and rate sweeps

* **1,024 trajectories of diffuse decay.** Each call produced 18,798,897
  accepted events. Warm file-to-JSON medians were **3.478 → 3.433 s**,
  **5.406 → 5.476 M/s** and **3.001 → 3.056 µJ/event**. The elapsed
  ranges overlap (3.453–3.537 s and 3.429–3.500 s). Average power in
  the median-power windows rose from 16.22 to 16.76 W, enough to offset
  the small throughput gain. There is no demonstrated full-call energy
  saving on this workload.
* The first 1,024-stream session calls took 7.464 → 7.401 s. Warm calls
  took 3.747 → 3.626 s including serialization. Gross CH1 energy for
  the production portion was 2.906 → 2.867 µJ/event.
* For 16 decay trajectories, the public supervisor's first call took
  5.823 → 5.896 s, warm calls took 229.48 → 220.71 ms and a retained
  session took 62.14 → 61.14 ms warm. Cold results are single observations.
* [v22](../study/results/w7_ii2_22_rates.json) and
  [v23](../study/results/w7_ii2_23_rates.json) used the same incremental
  updates. Across three 40-point windows, median time including edits,
  simulation and JSON was 95.88 → 95.41 ms per point, with 3.109 → 3.125
  M/s and 5.173 → 5.107 µJ/event. Each point updated one encoded rate.

### What the counters show

FPGA and repair durations are medians of warm 16-trajectory timing trials.
The remaining columns use v23 hardware counters aggregated within each
metered window, then the median across windows. Launch cycles per update
include one issue clock, one mandatory separation or initial clock, and
the three wait classes. The last column divides the number of launches
exactly two clocks apart by all updates, including first updates in rows.

| Workload | FPGA ms | Repair ms | Launch clocks/update | Edge + token wait/update | Metadata wait/update | Two clocks apart |
|---|---:|---:|---:|---:|---:|---:|
| Local repair | 13.265 → 11.259 | 7.640 → 5.633 | 2.211 | 0.211 | 0 | 96.4% |
| Resident selections, long repairs | 11.926 → 11.167 | 6.561 → 5.802 | 3.776 | 0.084 | 1.691 | 87.7% |
| Strided repair | 19.887 → 18.375 | 15.049 → 13.537 | 4.002 | 0.084 | 1.918 | 74.3% |
| Diffuse decay | 37.900 → 37.142 | 6.561 → 5.805 | 3.776 | 0.084 | 1.692 | 87.7% |
| Resident BCR | 86.787 → 86.631 | 0.787 → 0.632 | 2.280 | 0.280 | 0 | 95.4% |
| Coupled EGFR | 61.262 → 61.214 | 0.539 → 0.491 | 2.705 | 0.705 | 0 | 92.1% |

**Next experiment.** Metadata consumed 44.8% of launch clocks on
diffuse decay and 47.9% on strided repair. On the paired walk the
scanner recorded essentially zero credit blocking despite the wait.
The eight-token window often covers only four external pairs. Test a
deeper token and reply queue with the same seven bridge credits first,
tracking how far ahead the scanner can actually read across CSR lines.
Strided repair recorded 0.677 credit-blocked clocks per update. If it
remains limited, test deeper request and response rings together with
new clock-domain checks. For short rows, measure drain separately.
EGFR spent 2.382 drain clocks per update but just 0.491 ms total on
repair. A faster repair pipeline alone has little leverage there.

### Implementation and checks

Vivado 2026.1 routed 111,005 nets with zero routing errors at 200 MHz.
Setup slack **+0.005 ns** is very small. Hold slack was +0.037 ns.
All six bus-skew constraints passed. The RAM check found no invalid
enables and bank 33 used bank 34 for DCI. The routed design uses
54,414 LUTs (24.89%), 57,789 registers, 507.5 of 545 BRAM tiles and 86
DSPs. Relative to v22 the increase is 416 LUTs and 439 registers, with
unchanged BRAM and DSP counts.

Both versions passed 65,536 selector boundary tests and 21,730 simulated
proposal transactions. The [startup record](../study/results/w7_ddr_ii2_bcr16.json)
includes the 93.83 s one-time bootstrap, calibration, the 128-block,
245,760-edge capacity check and independent BCR seeds. The new image ID
is `0x55C30101` with server 23. Both saved bundles matched their recorded
hashes. All [90 stress runs](../study/results/w7_ii2_23_stress.json),
[16 slot counts](../study/results/w7_ii2_23_slots.json),
[async recovery checks](../study/results/w7_ii2_23_async.json) and
[nine batched rate checks](../study/results/w7_ii2_23_batches.json) passed.
Across the staged energy windows each image processed 1,961,339,910
accepted reactions and 767,457,780 updates. The C comparison checked
7,130,496 population values per image. The measured launch clocks
reconciled with the work and stall counters.

## Repair pipeline

An unblocked row can launch a new dependency every two 200 MHz clocks.
The previous minimum was three. This is the initiation interval within
one dependency row. A repair also requires scanning populations, fetching
CSR edges, waiting for any external metadata, and draining the pipeline
before the next row. Each distinct reader appears once per row.

The scanner registers the 16-way edge pick in a single stage. It holds
its position under backpressure and issues at most seven reads across
the ordered edge and metadata queues. Group totals have separate
forwarding for a read one clock before writeback and a read concurrent
with writeback. In the global and resident selector trees, an address
collision forwards the previous revised left sum. The repair controller
checks the old mass and overflow against the committed total after the
earlier patch is visible. It still drains before leaving a row.

## Reading the counters

Firmware v23 adds eight words to the v22 reply header. A direct FPGA
job returns `repair_cycles`. In a supervisor call the same dictionary
is in `result.chunks[i]["w7"]["dram"][j]` for each group. Counts reset
at job initialization. They use 32-bit unsigned counters at 200 MHz,
so interpret runs beyond 21.47 s with care. The timing audit expects
unwrapped samples.

| Field | Register | Interpretation |
|---|---:|---|
| `launch` | 148 | Cycles in the dependency launch state |
| `issue` | 7 | Updates launched, including those whose mass stays unchanged |
| `gap` | 149 | One initial or separating cycle per update |
| `edge_wait` | 150 | Ready to issue but the current 16-edge CSR line is unavailable |
| `token_wait` | 151 | Line present, no decoded token at the queue head |
| `metadata_wait` | 147 | Head token awaiting a distinct external repair record |
| `drain` | 152 | Post-row drain clocks |
| `other` | derived | Remaining repair clocks including population scans and setup |
| `credit_blocked` | 153 | Scanner has an external pair to fetch but all read credits are occupied |
| `return_idle` | 154 | Outstanding repair reads with no response delivered this clock |
| `two_clock_issues` | 155 | Updates launched exactly two clocks after the preceding launch |

The first five components after `launch` sum to `launch`. Add `drain`
and `other` to recover the repair clock count from register 13.
The final three diagnostics overlap the above categories. For example,
a return gap can overlap useful issue. A token wait can reflect either
scanner startup or a delayed request. Only the exclusive bins are used
to attribute lost launch clocks.

## Measurement protocol

Use the same ZC706 with a verified v22 bundle, at 200 MHz over 10G UDP.
Each release receives identical model files, host policy, seeds, horizons,
partitions and stream counts. The staged measurements use three gross
CH1 power windows per case on a GPP-3323. Each window includes repeated
16-trajectory jobs and covers board input during ARM, PL and network
service. C reference checks are outside the timers. One event is an
accepted reaction. Energy includes the idle board draw and excludes the PC.
The 1,024-trajectory public file measurement times and meters each entire
warm call from reopening the model to final JSON. In the separate session
measurement energy covers production and elapsed time includes JSON.

The [v22 model descriptions](w7_ddr_burst.md#method) also apply here.
The extra control is 16,384 runtime-loaded decay reactions with local
repair metadata and PL DDR3 dependency edges. The 61,440-reaction
resident-selection control still fetches overflow metadata. This permits
a comparison of paired and strided external access with local lookup.

## Reproduction

Use the [tool prerequisites](w7_ddr_pipe.md#reproduction). Build the common
configurable package, run both simulations and implement the new image.

```powershell
$build = "stage3/build/img_w7_ddr_ii2_net"
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 $build --configurable 16 16
python stage2/sim_w7_ddr.py --burst
python stage2/sim_w7_ddr.py --ii2
./stage3/arm/build_ssab.ps1 -II2
Push-Location $build
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 14
Pop-Location
```

Check timing, bus skew, routing, RAM enables and bank 33 DCI before
programming. Start with the verified v22 release idle. Set the address
and CH1 meter port for the local setup. Use a fresh output folder.

```powershell
$env:SSA_NET_LOCAL = "169.254.73.151"
$out = "stage3/build/v23_comparison"
python study/w7_pair.py $out --series ii2 --measure 22 --board-meter COM4
python study/w7_rates.py $out --series ii2 --measure 22 --board-meter COM4
python stage3/run_w7_ddr.py --ii2 --load --archive --check-capacity --slots 16 --repeats 4 --audit-seeds 79 89 --output "$out/board.json"
python stage3/w7_memory_cases.py --ii2 --verify "$out/stress.json"
python stage3/w7_memory_cases.py --ii2 --sweep --verify "$out/slots.json"
python stage3/w7_memory_cases.py --ii2 --session --verify "$out/async.json"
python study/w7_rates.py $out --series ii2 --check-batches
python study/w7_pair.py $out --series ii2 --measure 23 --board-meter COM4
python study/w7_rates.py $out --series ii2 --measure 23 --board-meter COM4
python study/w7_pair.py $out --series ii2
python study/w7_rates.py $out --series ii2
```
