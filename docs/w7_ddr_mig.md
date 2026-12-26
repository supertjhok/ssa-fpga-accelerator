# W7 v15 on the ZC706 PL DDR3 SODIMM

Image `55BB0101` and server 15 extend the [v14 HP0 engine](w7_ddr_hp.md).
The PL SODIMM holds the cold reaction descriptors and the entire dependency
edge list. The ARM retains the model in PS DDR for recovery. Population
counts, random streams, mutable masses, repair metadata, the global selector
and four resident subtrees stay on chip. The model format and the limits
of 32,768 reactions, 2,048 species, 128 blocks, 131,072 edges and 16
streams are unchanged.

## How a job uses the two memories

1. The host sends a tagged model over the 10G UDP mailbox. PS DDR holds the
   reusable upload, setup list, packed descriptors and 16-bit dependency IDs.
2. The FPGA reads setup commands over HP0. On first use it also copies two
   arrays from PS DDR to the PL SODIMM. A four-beat 64-bit HP0 burst yields
   one 256-bit payload. Subsequent jobs with the same valid model reuse it.
3. On a miss the FPGA selects a leaf using the existing exact group and
   leaf sums. A single PL DDR3 read supplies two adjacent descriptors.
   The FPGA chooses the requested half and reuses the pending draw.
   Cold selection can overlap the tail of a hot batch and the preceding
   replay. All commits drain before bound repair or reissue.
4. Repair streams a dependency row from PL DDR3, caching one line of 16
   indices. The pipeline stalls at a line boundary until the matching
   line arrives. Within a line it keeps the six-cycle issue interval.
5. The ARM reads the final populations via GP0 and returns them over 10G.

The [MIG bridge](../stage3/rtl/ssa_mig_bridge.sv) uses the FDFD_PE_ZC706
`zc706_mig.tcl` native 512-bit interface. The two 200 MHz clocks are
independent. Request and acknowledgement synchronizers hold the data
stable across the clock boundary. The bridge allows one outstanding
line. It sends write data before the command and respects both ready signals.

| PL DDR3 lines | Payload in the first 32 bytes |
|---|---|
| 0–16,383 | Two 128-bit reaction descriptors |
| 16,384–24,575 | Sixteen 16-bit dependency IDs |

Each 64-byte physical line stores a rotated and inverted copy of its
payload in the second half, tagged with the line address. The rotation
places corresponding bits on different data pins. A mismatch aborts the
job. This detects single-bit corruption and misaddressing. Some correlated
multi-bit errors can escape detection. The maximum footprint is 1.5 MiB.
The remaining space is available for future model or ensemble expansion.

## Temperature and recovery

FDFD_PE observed errors on DQ25 after the board warmed from its initial
calibration. This image uses its `zc706_ddr_recal.sv` reset generator,
the bank 33 to 34 DCI cascade and the same 3 °C policy. The FPGA latches
the MIG XADC die temperature on calibration and sends coherent snapshots
to FCLK0. The conversion is `code × 503.975 / 4096 − 273.15` °C. This is
the FPGA die temperature. The memory chips have no separate reading here.

The server checks before each accelerated job. An absolute difference
of 25 or more counts exceeds 3 °C and triggers an idle recalibration.
The configuration oscillator supplies the reset pulse. The network uses
PS FCLK0, so the MIG clock can stop independently. Firmware waits for
calibration and a new reset count, invalidates reuse and reconstructs
PL memory from PS DDR on the next launch. A failed calibration, line
integrity error or out-of-envelope final sample prevents publication of
a successful result. The server samples at job boundaries and does not
reset memory while a simulation is running.

If the final sample exceeds the envelope, firmware rejects the attempt
with error 51. The Python client requests an idle recalibration and
replays the same tagged command once. This preserves the stream offsets,
random seeds and block choices. `thermal_replay` records the rejected
sample, discarded time and reset. Job wall time includes both attempts
and the reset. Simulation time and event counts cover the accepted
attempt only. A second rejection, an integrity fault or a timeout
propagates to the caller.

Read status and optionally force an idle recalibration with these commands.

```powershell
python stage3/w7_temperature.py
python stage3/w7_temperature.py --recalibrate
```

The Python equivalent is `ddr.temperature(link, recalibrate=False)`.
Job results include `thermal_before`, `thermal_after`, `recalibrated`,
`descriptor_reads`, `edge_reads` and `written_lines`. Each descriptor
or edge read uses one 64-byte line. The supervisor exposes per-group
telemetry in `chunks[].w7.dram`. Setup bytes count HP0 commands separately.

## ZC706 results over 10G

The [board run](../study/results/w7_ddr_mig_bcr16.json) loaded v15 in
97.36 s. Startup checks added 4.07 s. All simulation inputs, calibration
commands and results used 10G UDP. Timings below exclude programming
and validation against C. The direct tests start with the model file in
an existing Python process. They include parsing, compilation or cache
lookup, residency decisions, any upload, board execution, result transfer
and serialization of the mean and variance to JSON. Each experiment used
an empty host cache and forced its first upload. Repeat times are medians.
Staged throughput divides accepted events by median job wall time with
the model already on the board. It includes setup and readout over 10G.

BCR used 24,388 reactions, 1,122 species, 11 blocks and 16 streams at
T = 0.1 with seed 73. All layouts accepted 4,428,967 events from
5,473,684 proposals. Zero, one and two blocks are controlled tests.
The default policy chose blocks 0, 8, 3 and 6 and missed no descriptors.

### Repeated throughput and end-to-end time

Rates are millions of accepted events per second. Times are seconds,
with v14 first in each pair. Each version number links to the raw trials.

| Workload | Repeats | Staged M/s | Rate change | First file to JSON | Repeat file to JSON | Trials |
|---|---:|---:|---:|---:|---:|---|
| BCR, all cold | 4 | 1.496 → 2.393 | +59.9% | 5.962 → 5.802 | 3.333 → 2.259 | [14](../study/results/w7_mig_14_none.json) · [15](../study/results/w7_mig_15_none.json) |
| BCR, one block | 20 | 14.659 → 16.453 | +12.2% | 3.376 → 4.040 | 0.686 → 0.653 | [14](../study/results/w7_mig_14_one20.json) · [15](../study/results/w7_mig_15_one20_idle.json) |
| BCR, two blocks | 20 | 19.991 → 20.220 | +1.1% | 3.606 → 3.412 | 0.625 → 0.603 | [14](../study/results/w7_mig_14_two20.json) · [15](../study/results/w7_mig_15_two20_idle.json) |
| BCR, four blocks | 20 | 20.848 → 20.677 | −0.8% | 3.302 → 4.491 | 0.596 → 0.606 | [14](../study/results/w7_mig_14_bcr.json) · [15](../study/results/w7_mig_15_bcr.json) |
| multisite2, eight streams | 4 | 7.320 → 7.411 | +1.2% | 0.983 → 0.715 | 0.0783 → 0.0776 | [14](../study/results/w7_mig_14_multi.json) · [15](../study/results/w7_mig_15_multi.json) |
| egfr_net, eight streams | 4 | 9.527 → 9.452 | −0.8% | 0.904 → 0.885 | 0.0941 → 0.0949 | [14](../study/results/w7_mig_14_egfr.json) · [15](../study/results/w7_mig_15_egfr.json) |

**The largest gain comes when descriptors miss on chip.** With all blocks
cold, the FPGA simulation fell from 2.949 to 1.840 s. Repeated end-to-end
throughput rose 47.6%. Both the memory path and replay scheduling changed,
so these figures measure their combined effect. With one resident block,
178,768 misses remained and simulation fell from 288.54 to 257.54 ms.
With two blocks, 11,055 misses remained and simulation fell by only 1.43 ms.

**The four-block default still finishes fastest on the board.** Here
the only steady-state PL DRAM reads are 2,695 dependency lines. Repair
rose from 1.340 to 1.822 ms, accounting for the 0.482 ms increase in
simulation time. Overlapping the next dependency read with the current
line would address this cost. Parsing and cache lookup together took
about 386 ms on v15, more than the 201 ms simulation.

First times are single observations. The first all-cold and one-block
v15 trials included automatic recalibration. Four-block host compilation
and planning varied from 2.696 s on v14 to 3.817 s on v15, while the
corresponding first staged times were 247 and 253 ms. Small host-time
differences should be treated cautiously. The one- and two-block rows
use dedicated 20-repeat measurements after reloading each archive.
The initial four-repeat measurements and the v15 runs that overlapped
host regression tests are retained separately.

The full supervisor uses the same four blocks and adds planning, an idle
power baseline and full result serialization. First execution took
[5.735 s on v14](../study/results/w7_mig_14_supervisor.json) and
[5.428 s on v15](../study/results/w7_mig_15_supervisor.json).
Median repeats took 2.618 and 2.514 s respectively. Four repeats showed
substantial host variation on v14. The simulation itself was slightly
slower on v15. Both versions agreed with the C means and variances to
within 3.46 × 10⁻⁹ absolute error.

### Temperature and correctness checks

* During the [first all-cold job](../study/results/w7_mig_15_none.json)
  the board reported 42.94 °C against a 39.74 °C calibration. The
  automatic guard fired at +3.20 °C. The count advanced from 2 to 3,
  the new baseline was 43.56 °C and firmware restored all 14,844 lines.
  This cost is included in that first execution time.
* A forced idle recalibration took 736.8 ms over 10G. The same
  `multisite2` ticket survived. The three runs wrote 168, 0 and 168
  lines, each reading 621,254 descriptors and 3,415 dependency lines.
  All 528 final counts matched on each run.
* The capacity test exercised 128 blocks, 32,768 reactions, 2,048
  species, 16 streams and 131,072 edges. The first accelerated run
  wrote all 24,576 lines. Invalid pin lists, stale tickets, stale tags
  and out-of-order transfers were rejected.
* Direct tests checked each final population, the event and proposal
  counts, per-block selections, barriers, scans and updates against the
  deferred C implementation. Independent BCR seeds 79 and 89 each
  passed all 17,952 population checks.
* The archive switch and checks took [103.22 s to v14](../study/results/w7_mig_reload_14.json)
  and [84.42 s back to v15](../study/results/w7_mig_reload_15.json).
  At startup the die was 6.89 °C above calibration. The first
  accelerated job automatically recalibrated. Later, one attempted
  run ended 3.45 °C above calibration and firmware rejected it. This
  prompted the bounded host replay described above. The next
  board run detected +4.18 °C before launch and recalibrated successfully.
* A separate integration test fed the recorded error 51 to the client.
  The client requested a real 10G recalibration (752 ms) and resubmitted
  the identical command. The board restored 14,844 lines. All 17,952
  populations matched both the previous successful run and C. This
  controlled replay is excluded from the benchmarks. A host unit test
  verifies that a second rejection stops the retry.
* The [reloaded image](../study/results/w7_mig_resume.json) reused the setup
  list across seeds and stream offsets 16 and 32. A five-stream test
  exercised 1,707,491 cold reads before returning to the original 16
  streams. All populations agreed with C. Long-duration thermal
  qualification remains open.

## Implementation and verification

The production build routed all 84,675 nets with +0.077 ns setup slack
and +0.035 ns hold slack at 200 MHz. The four reported bus skew checks
and all 372 W7 RAM write-enable checks passed. The build verifies the
bank 33 DCI cascade to bank 34 before writing the bitstream. Vivado
reported a non-dedicated clock route warning for the MIG reference MMCM.

| Resource | v14 | v15 | Change |
|---|---:|---:|---:|
| LUTs | 31,643 | 41,858 | +10,215 |
| Flip-flops | 35,769 | 45,515 | +9,746 |
| BRAM tiles | 500.5 | 437.5 | −63 |
| DSPs | 86 | 86 | 0 |

Moving dependencies to the SODIMM frees 63 BRAM tiles after adding the
controller. That leaves 107.5 of 545 tiles free. The extra capacity could
support larger resident tables in a future image.

XSim exercised 8,120 transactions with independent clocks and stalls.
The testbench flipped DQ25 separately in a descriptor and in an edge
line. Both faults caused the job to fail. The firmware tests exercise
both directions of drift at 24 and 25 XADC counts.

## Reproduction

Use the same dependencies as [v14](w7_ddr_hp.md#reproduction). The MIG preset
generator and reset RTL are in [stage3/net10g](../stage3/net10g/README.md).
Build from `stage3/build/img_w7_ddr_mig_net` with the generated
`lane_model_pkg.sv` and `build_image.tcl` arguments `1 2 1 32768 0 6`.
Run the following commands from the repository root.

```powershell
python stage2/sim_w7_ddr.py --mig
./stage3/arm/build_ssab.ps1 -Mig
python stage3/run_w7_ddr.py --mig --slots 16 --repeats 4 --audit-seeds 79 89 --check-capacity --load --archive --output mig-board.json
python stage3/bench_w7_ddr.py --mig --repeats 20 --output mig-bcr.json
python stage3/bench_w7_ddr.py --mig --pin-count 0 --output mig-none.json
python stage3/bench_w7_ddr.py --mig --pin-count 1 --repeats 20 --output mig-one.json
python stage3/bench_w7_ddr.py --mig --pin-count 2 --repeats 20 --output mig-two.json
python stage3/bench_w7_ddr.py --mig --model multisite2 --T 1 --slots 8 --capacity 64 --output mig-multi.json
python stage3/bench_w7_ddr.py --mig --model egfr_net --T .1 --slots 8 --capacity 256 --output mig-egfr.json
python stage3/bench_w7_ddr.py --mig --supervisor --output mig-supervisor.json
```

Use `--hp` in place of `--mig` for a resident v14 server. The v15
`--check-capacity` test also forces recalibration and checks restoration
without a host re-upload.
