# W7 v20 paired cold search and measured DC energy

## What changed

A miss in the five resident blocks leaves a block ID and a random
residual. [v19](w7_ddr_prefetch.md) could overlap a group search with the
previous stream's leaf search. Both traversed up to 64 entries serially.
[v20](../stage2/rtl/lane_b_ddr_hp.sv) compares two adjacent entries per
step at both levels. Image `55C00101` uses ARM server 20, the same
33-word result header as v19, 16 streams and a 200 MHz compute clock.

The order is exact. For residual `r` and masses `a, b` the first entry
wins when `r < a`. Otherwise the second wins when `r < a+b`. Equality
advances to the next entry. A second-group win hands `r-a` to the leaf
search. With no match, the next step uses `r-(a+b)`. Prefix sums are
registered before the parallel subtractions. The earliest hit takes
priority even when the last pair contains a stale partner.

Both tables are striped by parity. The [repair pipeline](../stage2/rtl/lane_b_ddr_repair.sv)
selects the original word by its delayed address bit and writes changes
to the owning bank. Aligned reads never straddle a 4,096-entry RAM bank.
For an odd group start the first even word is masked. A full odd-start
group needs 33 reads, with only the even entry eligible on the last one.
An aligned full group needs 32. No second copy of the model, extra
descriptor fetch, or change to the random stream is required.

## Measurement boundaries

The same ZC706 ran both releases. The Mellanox ConnectX-4 Lx link was
negotiated at 10 Gb/s. The host socket was explicitly bound to this
adapter. A 513-request check registered 513 transmitted and 513 received
unicast packets on it. The FPGA programmer loads the release and starts
the ARM server once. Models, jobs, counters, temperatures and populations
use the 10G UDP mailbox.

* **FPGA time** runs from launch until completion, including bound repair.
  Cold cycles are the scheduler's exposed wait, so work hidden under
  another phase does not appear separately.
* **Staged throughput** in the timing table uses the direct call's
  `wall_s` after upload, including ARM setup, submission and readback.
  **File to JSON** also parses the input, compiles or reloads the model,
  selects pins, forms statistics and serializes the result. Each case
  starts in a new process with an empty private host cache. The direct
  path forces an upload on the first call. Session repeats reuse a
  snapshot. C checks, Python startup and image switching are outside
  the clocks. First calls are single observations.
* **Metered throughput** uses a continuous wall clock for each batch
  of `ddr.run` calls. This includes every idle check and all Python
  work between submissions. C validation follows the window. Each
  window follows at least one second of warmup on the same workload.
  The job count, pins, 16 streams, seed 73 and horizon match across
  images. Repeated jobs replay the same streams for comparison.
* **Board energy** comes from the GPP-3323 CH1 output at the 12 V
  setting. It includes the whole board, fan, cable and regulator
  losses and idle periods. The PC and the supply's AC conversion
  losses are outside the measurement. No idle subtraction is applied.
  Each reading is timed at the midpoint of its USB query. The
  [sampler](../ssafpga/gpp.py) integrates the reported watts by the
  trapezoid rule with linear interpolation at both window edges.
  Divide gross joules by accepted events, excluding rejected proposals.
  This gives a batch average. USB polling cannot resolve individual
  events or the separate FPGA phases.

The tables use medians of repeats. The two releases were measured
sequentially on one board. Small differences can reflect host jitter,
thermal state and meter sampling. These measurements do not establish
a calibrated uncertainty bound.

## ZC706 results over 10G

Measured on 2026-12-22. Every pair below is **v19 / v20**. The most useful
gain was on 61,440 distributed decay reactions. With five blocks resident,
the FPGA spent **60.318 / 35.198 ms** waiting for cold selection. This
accounted for almost the entire change in FPGA time. The 227,186
descriptor reads were identical. When five banks covered all activity,
the paired search had no work to do.

### Sustained board energy and throughput

These medians use three metered windows per case. Each window contained
31 to 57 readings over 3.79 to 6.96 seconds. The longest polling gap was
127 ms. No timed batch needed a UDP retry or a thermal reset. Each image
completed 1,520,110,500 accepted events across the seven cases. Every
one of the 4,558,656 final population entries per image matched the
deferred C reference. Five-second configured idle averages were
14.696 / 14.790 W. Median power and rates are calculated separately.

| Workload | Jobs/window | Million events/s | CH1 W | nJ/event | Change in nJ/event |
|---|---:|---:|---:|---:|---:|
| BCR, four hot blocks | 40 | 43.702 / 43.970 | 15.017 / 15.119 | 344.34 / 343.68 | −0.2% |
| BCR, one hot block | 30 | 25.107 / 25.255 | 15.079 / 15.167 | 600.12 / 600.70 | +0.1% |
| BCR, all cold | 10 | 6.380 / 6.803 | 16.188 / 16.198 | 2,537 / 2,381 | −6.2% |
| Five blocks, four resident | 36 | 10.423 / 13.606 | 15.182 / 15.432 | 1,456 / 1,135 | −22.1% |
| Full-width decay | 64 | 3.198 / 4.396 | 15.512 / 15.850 | 4,850 / 3,606 | −25.7% |
| Strided repair | 100 | 0.927 / 1.020 | 16.038 / 16.200 | 17,351 / 15,906 | −8.3% |
| Full-width repair, all hot | 240 | 17.639 / 17.362 | 15.776 / 15.665 | 894 / 909 | +1.6% |

Power rose about 2.2% on full-width decay while metered throughput
rose 37.4%. Finishing sooner saved energy. Adaptive BCR is already
fully resident, so the change was negligible. The all-hot repair control
lost 1.6% in sustained throughput even though FPGA time changed by
only 19 microseconds. The data support a speedup for cold lookup.
They give no evidence of a general speedup for all-resident models.

[Raw v19 measurements](../study/results/w7_pair_19_energy.json) and
[raw v20 measurements](../study/results/w7_pair_20_energy.json)
include the tested file hashes, input settings, thermal counters and
sample traces in seconds, volts, amperes and watts. Times are relative
to the window start, with a bracketing reading on each side.

### End-to-end supervisor measurement

A 1,024-trajectory decay ensemble produced **18,798,897 accepted events**
on each release. The means and sample variances matched 64 independent
16-stream C reference groups to within 1.3 × 10⁻¹¹ absolute error.
The two tests below use the same seed, horizon and model. Each median
uses three repeated calls. Host CPU/GPU metering was off.

| Window used for CH1 integration | Time in window, s | Million events/s | Joules | µJ/event |
|---|---:|---:|---:|---:|
| Session production | 6.028 / 4.419 | 3.119 / 4.254 | 93.19 / 69.60 | 4.957 / 3.702 |
| Warm file to JSON | 6.225 / 4.681 | 3.020 / 4.016 | 96.33 / 73.58 | 5.124 / 3.914 |

The first row uses `Preferences(board_meter="COM4")`. It meters
the production interval including board transfers. End to end,
the first metered Session call took 10.153 / 8.534 s including model
loading, analysis and meter setup. Repeated Session calls took
6.420 / 4.859 s including opening the meter and serializing the result.

The second row keeps the USB connection open outside the timed calls
and runs the public supervisor from the input file each time. A warm
model cache, resident program and measured event counts are available.
Here the energy window includes parsing, planning, dispatch, statistics
and JSON. **Elapsed time fell 24.8% and energy per event fell 23.6%.**
This excludes PC electricity, Python process startup and image loading.

### Latency of a 16-trajectory job

The short jobs below use separate timing trials with the USB meter
disabled. The public API runs use the default cached host meters.
Each pair starts with the same residency policy. The odd-block test
uses 4,095-entry blocks and no pinned reactions. BCR uses T = 0.1,
the five-block case 0.5, strided repair 0.04 and the other synthetic
cases 0.02. See the [input generator](../stage3/w7_memory_cases.py).

| Case | Repeats | FPGA ms | Staged M/s | First call s | Repeat ms |
|---|---:|---:|---:|---:|---:|
| BCR, adaptive | 12 | 87.358 / 87.358 | 43.636 / 44.359 | 2.108 / 2.127 | 173.65 / 171.66 |
| BCR, one hot | 8 | 163.525 / 163.008 | 25.207 / 25.087 | 2.174 / 2.183 | 245.17 / 248.04 |
| BCR, all cold | 6 | 681.339 / 639.344 | 6.386 / 6.793 | 2.710 / 2.716 | 763.70 / 723.45 |
| Five blocks, four resident | 8 | 153.296 / 115.568 | 10.528 / 13.623 | 1.152 / 1.080 | 197.07 / 162.37 |
| Five blocks, all resident | 8 | 25.707 / 25.707 | 54.891 / 58.908 | 0.988 / 1.006 | 71.43 / 69.76 |
| Full-width decay | 12 | 82.423 / 57.284 | 3.228 / 4.456 | 2.149 / 2.066 | 209.46 / 183.03 |
| Full-width decay, odd blocks | 6 | 110.801 / 73.624 | 2.530 / 3.701 | 2.137 / 2.070 | 236.43 / 198.09 |
| Strided repair | 12 | 33.981 / 30.067 | 0.912 / 0.992 | 2.612 / 2.617 | 164.65 / 161.93 |
| Full-width repair | 12 | 14.681 / 14.662 | 16.226 / 16.614 | 2.001 / 2.012 | 129.82 / 129.96 |
| BCR supervisor | 8 | 87.358 / 87.358 | — | 3.892 / 3.875 | 205.68 / 204.78 |
| BCR Session | 8 | 87.358 / 87.358 | — | 3.749 / 3.798 | 116.16 / 121.87 |
| Decay supervisor | 8 | 82.420 / 57.283 | — | 5.902 / 5.985 | 265.62 / 242.55 |
| Decay Session | 8 | 82.420 / 57.283 | — | 5.647 / 5.589 | 107.14 / 78.71 |

## Release checks

* Vivado 2026.1 routed all 95,690 routable nets. Setup and hold slack
  were +0.092 and +0.042 ns. All six bus skew checks passed, and
  all 439 audited RAMs passed the write-enable checks. The inherited
  network clock override still produces `Place 30-575`. Utilization
  was 48,134 LUTs, 50,891 registers, 506.5 of 545 block RAM tiles
  and 86 DSPs. That is 673 more LUTs, 430 more registers and 6.5 more
  RAM tiles than v19.
* XSim passed 21,730 proposal transactions with 611 cold replays
  and four detected corruptions. A [directed test](../stage2/tb/tb_lane_b_ddr_pair.sv)
  covered exact boundaries, zero entries, signed patches, a bank
  crossing, a high-bit residual and an unused partner. The eight
  preceding DDR configurations passed their existing simulations.
* The [board report](../study/results/w7_ddr_pair_bcr16.json) covers
  all 128 blocks, 61,440 channels, 2,048 species, 245,760 edges and
  16 slots. v20 bring-up took 66.12 s, followed by 4.26 s of checks.
  Forced PL DRAM recalibration took 724 ms. The tested bundle is
  `img_w7_ddr_pair_net`. Both versions remain independently loadable.
* The [90 stress runs](../study/results/w7_pair_20_stress.json) and
  [slot sweep](../study/results/w7_pair_20_slots.json) matched v19
  and C, covering 454,512 final counts per release. The [async test](../study/results/w7_pair_20_async.json)
  recovered from a changed staged model and reused it on the next call.
  The standard software suite passed 381 tests, with eight opt-in
  large-network SBML tests skipped.

## Reproduction

Install the [meter extra](python_api.md#measuring-zc706-input-energy).
Follow the [tool and IP setup](w7_ddr_pipe.md#reproduction) in
`stage3/build/img_w7_ddr_pair_net` with `-tclargs 1 2 1 61440 0 11`.
Inspect setup, hold, skew, RAM and routing reports before programming.
For a fresh comparison, use an empty output directory, the local IPv4
address of the 10G adapter and the port of the supply connected to CH1.
Start with the verified v19 release serving.

```powershell
python stage2/sim_w7_ddr.py --pair
./stage3/arm/build_ssab.ps1 -Pair
$env:SSA_NET_LOCAL = "169.254.73.151"
$out = "stage3/build/v20_comparison"
python study/w7_pair.py $out --measure 19 --board-meter COM4
python stage3/run_w7_ddr.py --pair --load --check-capacity --slots 16 --repeats 4 --audit-seeds 79 89 --output "$out/board.json"
python stage3/w7_memory_cases.py --pair --verify "$out/stress.json"
python stage3/w7_memory_cases.py --pair --sweep --verify "$out/slots.json"
```

After archiving the verified bitstream and matching server, run

```powershell
python stage3/w7_memory_cases.py --pair --session --verify "$out/async.json"
python study/w7_pair.py $out --measure 20 --board-meter COM4
python study/w7_pair.py $out
```

Use `--prefetch` instead of `--pair` with the memory checks for v19.
The [comparison script](../study/w7_pair.py) also runs offline with
no arguments against the saved data. It checks identities, work counts
and memory traffic, then reintegrates the recorded power traces.
