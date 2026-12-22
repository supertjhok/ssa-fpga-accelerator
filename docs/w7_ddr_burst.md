# W7 v22 programmable repair and selection

The [performance plan](w7_programmable_plan.md) defines experiments A, B
and C. This image combines A and B. The comparison with [v21](w7_ddr_quad.md)
measures the combined change. The FPGA takes the entire model at run time,
including the dependency graph, rates, initial state and resident block map.
Both releases support up to 61,440 reactions, 2,048 species, order four,
four distinct species addresses per reaction and 128 blocks of at most
4,096 reactions. The five resident banks share one engine across 16 streams.
PL DDR3 holds immutable descriptors, edges and overflow repair metadata.
The model must fit the existing numeric ranges and compiler checks.

## What changed

* **A** starts a dependency update every three clocks within an unblocked
  row, down from six. The compiler and firmware generate one entry per
  distinct reader of the species. Draining between rows preserves order
  for repeated reactions. Forwarding handles adjacent writes to one
  group and a delayed overflow check includes the previous committed
  total. The two-clock objective remains open.
* **B** reads eight consecutive masses or group totals per step, masks
  the leading entries of unaligned groups and picks the first prefix
  exceeding the residual. A group-stage launch can share a clock with
  handoff to an independent leaf stage. Seven credits bound searches and
  ordered reads in eight-entry queues. The RNG draw stays with its stream.
  This still admits one active group search and one active leaf search.
* **C** uses v21 ZC706 cost estimates for v22 residency. The starting
  cold miss prices are 0.11, 0.23 and 0.42 µs for dense, intermediate
  and isolated misses, based on the all-cold, four-of-five and one-pin
  BCR comparisons. A full bank costs about 1.6 ms to load. Treat these
  as priors. Subsequent decisions use per-block proposals, measured cold
  cycles, repair activity and the cost of losing the previous setup list.
  The initial MFK layout is frozen for same-seed comparisons. Histograms
  are separated by release policy, model identity and stream count.
* [Session rate changes](python_api.md) keep the permutation and numeric
  format. A sorted list of edited coefficients is keyed to the previous
  ticket, length and 128-bit tag. The ARM rejects stale or malformed
  requests before mutation. It removes old contributions first, updates
  affected paths in the PS sum trees, invalidates the setup list and
  restores dirty blocks. A failed arithmetic check invalidates staging.
  The current MIG writer begins at line zero, so the PL DDR transfer is
  a prefix through the last changed record. Dependency lists remain intact.
  A full upload handles oversize deltas and stale predecessors.

## Method

The staged tests use 16 streams with seed 73 per job, three metered
windows per case and a warmed board. CH1 of a GW Instek GPP-3323 supplies
the board. Gross DC input includes the idle board, ARM, memory and 10G
interface. Host power is excluded. Each event is an accepted reaction.
Each metered window has its own count and duration. The file and session
measurements include JSON serialization. The 1,024-stream session energy
covers production, while the separate file-to-JSON measurement integrates
the entire call. Image programming and C reference checks are outside the
timers.

BCR is the supplied 24,388-reaction network. The generated EGFR test
joins five copies of the supplied model with bidirectional nearest-neighbor
exchange of every species at 0.02 per time unit. This is a synthetic
transport stress test with 21,593 reactions and 1,780 species. The
unmodified FcεRI model requires 3,744 species. The stand-alone EGFR and
multisite2 files contain 3,749 and 288 reactions. These three files are
excluded from the large-network timings. The full-width cases isolate
memory traffic, repair and selection under controlled conditions.

## ZC706 results over 10G

Measured 2026-12-22 on the same ZC706 and supply using each release's
matching ARM server. Every pair below gives **v21 → v22**. Throughput
and energy use the same multi-job windows in the [v21](../study/results/w7_burst_21_energy.json)
and [v22](../study/results/w7_burst_22_energy.json) traces. FPGA time is
the median execution counter per 16 trajectories. The last column
reopens the model file, uses the warm host cache, runs the 10G job and
serializes moments for those same 16 trajectories. Its timer includes
more work than the staged windows.

| Workload | FPGA ms | Staged million events/s | Gross µJ/event | Warm file to moments JSON, ms |
|---|---:|---:|---:|---:|
| BCR, four resident blocks | 87.36 → 86.79 | 41.61 → 44.85 | 0.362 → 0.351 | 196.92 → 183.37 |
| BCR, one resident block | 163.22 → 162.91 | 24.88 → 25.36 | 0.610 → 0.625 | 301.70 → 251.70 |
| BCR, all cold | 637.12 → 525.23 | 6.81 → 8.27 | 2.380 → 2.050 | 731.13 → 607.11 |
| Coupled EGFR, five blocks | 61.43 → 61.26 | 37.80 → 39.11 | 0.398 → 0.402 | 189.08 → 138.74 |
| 20,480 reactions, four of five blocks | 100.28 → 93.34 | 15.59 → 16.98 | 0.993 → 0.949 | 150.94 → 140.05 |
| 61,440 diffuse decay | 46.79 → 37.88 | 5.18 → 6.38 | 3.092 → 2.617 | 200.01 → 161.08 |
| 61,440 strided repair | 28.48 → 19.85 | 1.05 → 1.41 | 15.641 → 12.170 | 182.74 → 151.88 |
| 61,440 resident selections with long repairs | 14.67 → 11.91 | 16.71 → 20.16 | 0.938 → 0.817 | 171.29 → 127.97 |

BCR host latency was variable in the original pass (286.03 → 181.47 ms).
The table uses the [second v21](../study/results/w7_burst_21_bcr_repeat.json)
and [second v22](../study/results/w7_burst_22_bcr_repeat.json) passes for
the four-block file measurement. Their staged job medians were 101.98
and 101.51 ms. The FPGA improvement on resident BCR is only 0.7%.
Host and supply variation can dominate small differences. Idle power
was 14.78 → 15.39 W. The one-block BCR and coupled EGFR cases used more
energy per accepted event. No UDP retries occurred in the staged windows.
One v22 one-block BCR job had a thermal discard and replay. Its window
includes the extra time and energy, counting only the successful events.

### Public supervisor and rate sweeps

* The 1,024-stream decay workload delivered the same 18,798,897 accepted
  events per call. Median warm file-to-JSON time was **4.209 → 3.657 s**,
  throughput **4.466 → 5.140 M/s** and CH1 input **3.528 → 3.187 µJ/event**.
  The first session call took 10.142 → 7.824 s. Warm session calls took
  4.248 → 3.861 s including JSON. Production-only energy in the session
  was 3.230 → 3.028 µJ/event. Each release has three warm repeats.
* For 16 streams the full decay supervisor took 7.726 → 5.906 s on the
  first call and 305.20 → 221.89 ms on warm repeats. A retained session
  took 79.98 → 61.80 ms warm. Cold times are single observations.
* [v21](../study/results/w7_burst_21_rates.json) and
  [v22](../study/results/w7_burst_22_rates.json) used the same updated
  session code and frozen permutation. Four successive edits changed
  the first and last decay rates then restored both. Each window repeated
  this sequence ten times with seed 73. Median time including the edit,
  execution and full JSON was **403.27 → 97.26 ms per point** (4.15×).
  Throughput was 0.739 → 3.065 M/s and energy 20.247 → 5.207 µJ/event.
  All 120 v22 points sent 14 words each. v21 needed 556,051 words across
  twelve jobs per edit. Median upload time fell from 205.33 to 0.194 ms.
  The PL DDR refresh still writes 49,152 lines for the last index and
  one line for the first. Separate [multi-rate checks](../study/results/w7_burst_22_batches.json)
  covered both sides of the spill boundary and reused the same model with
  changed slot counts and resident sets.

### What limits the next step

On [diffuse decay](../study/results/w7_burst_22_decay60.json), cold wait
fell from 24.70 to 18.55 ms and service from 9.31 to 6.55 ms. FPGA-only
throughput reached 7.77 M/s. On [strided repair](../study/results/w7_burst_22_stride60.json),
service fell from 22.69 to 15.01 ms and still costs 76% of the run.
The [resident repair control](../study/results/w7_burst_22_repair60.json)
removed cold misses, yet the service time fell only 30%. More credit
and faster initiation did not halve service time. Measure token starvation,
memory return gaps and row drain separately before choosing a two-clock
pipeline. The initial throughput targets remain open. BCR and decay
kept the same resident sets on both releases, so these runs do not
establish an independent gain from the new cost model.

### Implementation and validation

Vivado 2026.1 routed image `0x55C20101` at 200 MHz with +0.016 ns setup
and +0.028 ns hold slack. It uses 53,998 LUTs (24.70%), 57,350 registers,
86 DSPs and 507.5 of 545 BRAM tiles. v21 used 49,770 LUTs and the same
BRAM. All 110,220 routable nets were routed, all six bus skew constraints
passed, the RAM check found zero bad enables and bank 33 used bank 34
for DCI. The [board startup record](../study/results/w7_ddr_burst_bcr16.json)
includes payload hashes, calibration checks, the 104.29 s one-time
bring-up and maximum-capacity checks. Both bundles remain in the
supervisor image store.

XSim passed 65,536 boundary checks and 21,730 proposal transactions.
The [90 board stress runs](../study/results/w7_burst_22_stress.json),
[all slot counts](../study/results/w7_burst_22_slots.json) and
[asynchronous recovery](../study/results/w7_burst_22_async.json) passed.
At maximum capacity the contiguous walk exercised 245,760 edges, with
four metadata reads and five total reads outstanding. The first startup
test incorrectly required seven metadata requests there and rolled
back. The corrected test checks paired reuse and mixed traffic there,
and checks seven simultaneous metadata reads on the strided case.
Staged energy runs checked 7,121,856 population values against C per
image over 1,795,060,410 accepted events. Public API runs checked counts
and moments.

## Reproduction

Use the [Vivado and IP setup](w7_ddr_pipe.md#reproduction). From the
repository root generate the same configurable package used by v21.
Its common package constants support compilation of the shared top.
The DDR dimensions come from the W7 build arguments.

```powershell
$build = "stage3/build/img_w7_ddr_burst_net"
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 $build --configurable 16 16
python stage2/sim_w7_ddr.py --burst
./stage3/arm/build_ssab.ps1 -Burst
Push-Location $build
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 13
Pop-Location
```

Check setup, hold, route status, bus skew, W7 RAM enables and MIG DCI
before programming. Start with the verified v21 release idle. Substitute
the local 10G adapter address and supply port as appropriate.

```powershell
$env:SSA_NET_LOCAL = "169.254.73.151"
$out = "stage3/build/v22_comparison"
python study/w7_pair.py $out --series burst --measure 21 --board-meter COM4
python study/w7_rates.py $out --measure 21 --board-meter COM4
python stage3/bench_w7_ddr.py --quad --repeats 12 --output "$out/w7_burst_21_bcr_repeat.json"
python stage3/run_w7_ddr.py --burst --load --archive --check-capacity --slots 16 --repeats 4 --audit-seeds 79 89 --output "$out/board.json"
python stage3/w7_memory_cases.py --burst --verify "$out/stress.json"
python stage3/w7_memory_cases.py --burst --sweep --verify "$out/slots.json"
python stage3/w7_memory_cases.py --burst --session --verify "$out/async.json"
python study/w7_pair.py $out --series burst --measure 22 --board-meter COM4
python study/w7_rates.py $out --measure 22 --board-meter COM4
python stage3/bench_w7_ddr.py --burst --repeats 12 --output "$out/w7_burst_22_bcr_repeat.json"
python study/w7_rates.py $out --check-batches
python study/w7_pair.py $out --series burst
python study/w7_rates.py $out
```
