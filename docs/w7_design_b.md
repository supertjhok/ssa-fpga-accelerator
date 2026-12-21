# W7 · Design B shared-bound lanes

## Status on 2026-12-21

The [five-lane ZC706 array](#five-lane-throughput) reached **606.76 million
accepted events/s** on `egfr_net` at 200 MHz. The host measured
**575.28 million/s** over 10G. The supervisor's `board_b` engine prefers
the archived v9 shared image for up to 320 simultaneous trajectories.
The [four-lane v8 release](#array-throughput) remains available.
The [single-lane v7 release](#tree-repair-measurements) remains available
for installations without the array and for ARM repair comparisons.

## Reproduce the experiment

From the repository root, with the tool paths in `python -m ssafpga config`
and the fetched Catalyst model and compiled `study/hybrid.exe` available, run

```powershell
python -m ssafpga build-c --lane-b
python -m pytest stage1/tests/test_lane_b.py
python study/w7_check.py egfr_net --T 10 --slots 64 --seed 73 --reference
python stage2/sim_lane_b.py
```

The [benchmark output](../study/results/w7_egfr.json) includes host timings,
the raw counters and sensitivity to slow-path service time. Each bank count
replays the same streams. The runner requires identical firing totals per
channel and final counts per slot across layouts, then reconstructs all final
population totals from the initial counts and channel stoichiometry.

## Integer contract

[The compiler](../stage1/ssa_model/lane_b.py) accepts static mass action of
order zero through four. A reaction may read or change up to four distinct
species. Counts are unsigned 24-bit integers and changes are signed bytes.
The C model accepts up to 65,536 reactions and species. The present RTL
selector and store target 4,096 channels and 512 species.

For each channel the host divides its stochastic rate constant by the product
of reactant factorials and encodes a 24-bit mantissa and binary shift. Four
factors represent falling factorials. For example, 3A + B uses A, A−1, A−2
and B, saturating each subtraction at zero. Unused factors are one. The
120-bit product is aligned and rounded half up into unsigned 64-bit tree
units with 40 fractional bits by default. The compiler checks the minimum
positive population. Count overflow, a lost positive rate or a tree sum
overflow stops the C run. The integer approximation introduces quantization
error. The reference and C model use the same finite-precision conventions.

[The C implementation](../stage1/c/lane_b.c) shares the Design A logarithm,
reciprocal and jumped xoroshiro streams. Each slot advances time on every
proposal from the total upper rate. Two additional 64-bit words drive
selection and acceptance. Multiply-high gives a target below the total or
the selected upper rate. The tree uses strict cumulative inequalities.
Acceptance below the lower bound avoids evaluating the current propensity.
Rejected candidates keep the new clock and leave counts unchanged.

For a species leaving its interval, the model scans the live slots for the
smallest and largest count. It extends those endpoints by 10% rounded down
and up respectively, clipping to the count range. The minimum extra width
is zero. A sparse dependency list updates only affected bounds and tree
paths. The original C experiment updates immediately. Use
`LaneB.run(deferred=True)` to reproduce the integrated controller's pauses.
This changes how the random draws map to proposals, so the two schedules
give different trajectories for the same seed.

## Original software projections for egfr_net

The 64 paths at T = 10 covered 3,749 reactions and 356 species. Of
210,630,361 proposals, 164,188,542 fired (77.951%). The lower bound
accepted 130,703,202 proposals immediately. There were 9,281 interval exits
on 9,280 firings and 143,530 bound updates. No waiting time rounded to zero.

A separate exact RSSA run used 64 paths at seed 74. Across all 356 final
species means the RMS gap was 0.974 combined standard errors and the largest
gap was 3.539. Each standard error uses both sample variances. This small
comparison is a diagnostic, with correlated species and many comparisons.
The tests also compare complete candidate traces against a Python linear
scan and check third-order survival against exp(−1).

| Dual-port banks | Bank stall cycles | Issue cycles | Port ceiling at 200 MHz, M events/s | With 5 μs service per update barrier, M events/s |
|---:|---:|---:|---:|---:|
| 1 | 282,354,681 | 493,143,661 | 66.59 | 65.28 |
| 2 | 52,090,089 | 262,913,965 | 124.90 | 120.38 |
| 4 | 0 | 210,847,699 | 155.74 | 148.77 |

These are single-lane projections. The model issues slots in round-robin
order. It reserves one read per distinct count on bank `slot % banks` and
assumes the same address schedule on the second port at a fixed writeback
delay. It budgets 64 cycles before reusing a slot, including 24 selector,
5 count access and 25 rate cycles. Ten cycles remain for the other work,
with some operations expected to run in parallel. The port ceiling excludes
barrier time. The sensitivity calculation adds a 64-cycle drain and the
specified service time per firing that changes bounds. It excludes competition
for the ARM across lanes, initial loading, refill and output traffic.

## FPGA evidence

The three blocks were placed and routed separately for xc7z045ffg900-2
in Vivado 2026.1 at 5 ns. Slack is in ns. Block RAM is in 36 Kb tiles.
These figures exclude the interfaces and paths between blocks.

| Block | LUTs | Registers | Block RAM | DSPs | Setup | Hold |
|---|---:|---:|---:|---:|---:|---:|
| [Tree](../stage2/rtl/lane_b_select.sv) | 1,275 | 2,415 | 12 | 0 | +0.794 | +0.075 |
| [Counts](../stage2/rtl/lane_b_counts.sv) | 434 | 961 | 24 | 0 | +1.635 | +0.083 |
| [Rate](../stage2/rtl/lane_b_rate.sv) | 924 | 1,397 | 0 | 19 | +1.286 | +0.068 |

XSIM checked 23,885 selector targets and 7,488 writes, 16,642 accepted
count reads and 766 deliberately blocked requests, and 12,270 rate vectors
including 7,162 range errors. The count test writes and reads all 32,768
locations, including simultaneous masked updates to other slots. The rate
test checks strict latency with bubbles. The synthetic selector weights
exercise empty subtrees, prefix boundaries and totals near 2⁶⁴.

For each block, run the following in its own build directory with the same
`lane_model_pkg.sv` that `stage2/sim_lane_b.py` generates in
`stage2/build/w7_rate_sim`. Replace the last argument with `lane_b_select`
or `lane_b_counts` for the other blocks.

```powershell
vivado -mode batch -source ../../synth_ooc.tcl -tclargs 5 impl lane_b_rate
```

## Integrated lane on the ZC706

[The lane](../stage2/rtl/lane_b.sv) issues 64 consecutive slots followed by
16 bubbles. The 80-clock interval covers RNG, inverse CDF, metadata,
count reads, the four-factor propensity, acceptance and masked writeback.
A slot that crosses a bound stops the scheduler exactly at its next turn.
Other slots can still retire one proposal each using their own in-range
starting populations. No slot can issue twice after crossing a bound. The
controller drains for 80 clocks and preserves the next issue position.
The [ARM handler](../stage3/arm/ssab.h) reads the exit records, requests
scans of live slots, widens the intervals and requests tree repair before
resuming. The lane evaluates each candidate's actual propensity in hardware.

The reference cycle count uses the largest zero-based terminal issue
position (80 times the slot's proposal count plus its index), plus 31 clocks
for the last terminal decision and 81 clocks per stop including completion.
The C field `pl_cycles` predicts the PL busy counter for 64 slots and four
banks. The older `issue_cycles` field retains the port-only projection.
[XSIM](../stage2/sim_w7.py) and the linear Python oracle exercise four
cases with 8,962 proposals, 15 repair stops, simultaneous exits, a
four-address fourth-order reaction, absorption and near-maximum total mass.

### Original single-lane measurements before 10G

Vivado 2026.1 routed the PS shell and one lane on xc7z045ffg900-2.
Setup slack was +0.314 ns and hold slack +0.041 ns at 5 ns. The design used
7,520 LUTs, 10,383 registers, 65.5 BRAM tiles and 63 DSPs. The lane itself
used 6,976 LUTs, 9,680 registers and all of those tiles and DSPs.

[Four runs](../study/results/w7_board.json) used 64 streams at seed 73,
T = 10, 3,749 reactions, 356 species and 40 rate fraction bits. Each
matched the deferred C run on all 22,784 final counts, 209,861,269
proposals, 164,196,538 firings, 9,317 pauses and 145,283 dependent rate
recomputations. The board recorded 263,347,927 busy clocks, exactly as
predicted. The 1.316740 s of PL time includes pipeline fills, bubbles
and drains. That gives 159.38 M proposals/s and 124.70 M firings/s.

The ARM keeps the 64 KiB tree, packed descriptors and sparse dependency
lists (5,249 edges) in cacheable PS DDR. The baseline sends the new mass
and each affected left sum on every update. Batching skips unchanged
masses and sends each dirty internal node once per pause. Both policies
use the same DDR working set. The gain measures fewer GP0 writes.

| Mean of two runs per policy, order ABBA | Baseline | Batched |
|---|---:|---:|
| Mass and node updates sent | 1,091,761 | 518,788 |
| Mean service per pause, μs | 61.79 | 42.98 |
| Run time, s | 1.89243 | 1.71714 |
| Accepted events/s, millions | 86.76 | **95.62** |
| Including model load and final readout, millions/s | 86.23 | **94.98** |

The 400 MHz ARM global timer covers the first start through completion.
Service time is the difference from PL time divided by pause count,
including polling and restart overhead. Model load took 8.66 ms and final
readout 3.00 ms. These figures exclude host compilation, JTAG transfers,
programming and server restoration. Repeats test timing on the same
streams. The board check compares aggregate counters and every final
population. It does not capture each reaction on the physical board.

With about 80 tiles reserved for the 10G shell, floor((545−80)/65.5) = 7
is a BRAM ceiling before additional buffers. Seven identical lanes at the
observed PL rate would deliver at most 873 M firings/s on this workload.
The original batched implementation spent approximately 0.400 s on
service per 1.317 s of PL work. Four busy lanes could have saturated
one ARM core even with staggered pauses. This motivated moving scans
and then dependency repair into the fabric on the 10G images.

## Where DDR helps

The ZC706 has separate [PL and PS DDR banks](https://docs.amd.com/api/khub/documents/m4fPXowvxKd5JZRfe046WQ/content#page=19)
(UG954, pp. 19–23). The ARM uses PS DDR for W7 today. The existing
Design A record DMA writes to PS DDR through HP0. W7 leaves that write
master idle, and neither SSA image drives the PL SODIMM.

The local FDFD_PE_ZC706 checkout provides a useful comparison under
`boards/zc706`. The measurements in `docs/bringup_guide.md`
use a 512-bit native MIG interface at 200 MHz. The two benchmark runs
reported 11.72 GB/s sequential reads, 10.91 GB/s writes, 5.39 GB/s mixed
traffic and 1.82 GB/s strided reads. Stride is a warning about locality,
not a measurement of random SSA traffic. The Tier 4V+ solver in
`rtl/fdfd_tier4vp_streaming_solver.sv` groups transfers into bursts of
up to 64 beats and reserves FIFO space for incoming data.

* First use the available PS DDR path for batched ensemble inputs, output
  records and model reloads. A complete 64 × 356 count block padded to
  32 bits is 89 KiB. Accelerating the current 3 ms readout matters more
  for short horizons or frequent samples than for T = 10.
* For larger ensembles and spatial models, the PL SODIMM could hold
  inactive groups, snapshot histories or contiguous voxel slabs. Double
  buffer 4 KiB transfers and alternate read and write phases. Keep the
  active tree and slot counts in BRAM. Reuse FDFD's MIG configuration,
  FIFO credit checks and clock crossing where needed. Equal nominal
  frequencies do not guarantee that FCLK and MIG are synchronous.
* Before storing state there, reproduce the warm-board integrity test.
  FDFD observed bit errors on DQ25 after warming from idle and recovered
  by recalibrating warm. See `docs/ddr3_temperature_drift.md` and
  `rtl/zc706_ddr_recal.sv`. Quiesce traffic and reload state after resetting
  the MIG. Test readback over the full intended run duration.

### Cost of moving descriptors

[A C trace study](../study/results/w7_ddr.json) groups four consecutive
16-byte descriptors per 64-byte beat. A separate pilot (T = 0.1, seed 74,
2,675,027 proposals) ranks the blocks. The table evaluates that fixed
ranking on the full seed-73 run. The best possible static ranking uses
the entire evaluation trace. Each unpinned access costs a full beat,
including repeated requests. This is a bandwidth estimate at 159.38 M
proposals/s, excluding latency, contention, tag storage and refresh.

| Pinned per lane | Pilot hit rate | Best fixed hit rate | Pilot GB/s per lane |
|---:|---:|---:|---:|
| 0 | 0% | 0% | 10.20 |
| 4 KiB | 62.04% | 85.17% | 3.87 |
| 8 KiB | 76.44% | 93.46% | 2.40 |
| 16 KiB | 86.66% | 98.25% | 1.36 |
| 32 KiB | 96.66% | 99.78% | 0.34 |

The short pilot misses later changes in the reaction mix. For the
current geometry, sharing or replicating the read-only descriptors on
chip is preferable. A 32 KiB pinned set is worth benchmarking for
larger models. A miss would need tagged completions and a scheduler
that keeps the slot reserved until its writeback.

## 10G W7 protocol

The first 10G image (`55B20100`, v6) meets 200 MHz with +0.130 ns setup and +0.044 ns hold
slack in Vivado 2026.1. The routed design uses 13,293 LUTs, 16,505
registers, 144.5 BRAM tiles and 63 DSPs. The lane uses 7,185 LUTs, 9,742
registers, 65.5 tiles and 63 DSPs. Reusing the count bank ports keeps the
lane's BRAM and DSP totals unchanged.

The repair image ID is `55B30101` with geometry 1 × 4096 × 512 and server
version 7. Vivado 2026.1 met all constraints at 200 MHz with +0.124 ns
setup and +0.057 ns hold slack. The full image uses 14,901 LUTs, 18,299
registers, 154.5 BRAM tiles and 63 DSPs. The lane accounts for 8,747
LUTs, 11,464 registers, 75.5 tiles and all 63 DSPs. Compared with v6,
the full image adds 1,608 LUTs, 1,794 registers and 10 BRAM tiles.

The [host](../ssafpga/w7.py) uses the existing 256 KiB UDP
mailbox. The [job server](../stage3/arm/ssajob.c) handles commands,
sequence numbers and results in the same way as the other 10G releases.
The W7 build selects [its own handler](../stage3/arm/ssab.h) instead of
interpreting the command as a Design A bus program.

A group consists of 64 streams. The payload at byte offset `0x10000`
contains six 32-bit words (species count, reaction count, ft + frac, end
time low and high, service mode), four words per stream, one per
initial population and four per descriptor. Mode 0 runs ARM scans and
batched ARM tree updates. Mode 1 moves scans onto the FPGA. Mode 2
also moves propensity and tree repair onto the FPGA and is the default.
The largest input is 17,158 words. The server copies the input to PS
DDR before writing the result at `0x6000`. The maximum output of
32,788 words overlaps the old input area. The client checks completion
before reading it.

The first eight output words are PL busy cycles, proposals, firings,
pauses, species scans, dependent recomputations, ARM mass and node
updates during service, and dependency edges. Six 64-bit timer readings
follow for model load, simulation, final readout, cumulative scans,
dependent rate and tree repair, and flushing queued ARM tree writes.
The remaining words are the 64 final population vectors in slot order.
The server clears the shadow tree and pending work on each job,
including after a rejected request or a change to a smaller model.

The FPGA scan starts after the pipeline drains. It reuses the count
banks to request one slot per clock for one species. The returned slot
tag selects the done bit. Only live slots contribute to the two 24-bit
extrema. The scan completes on the last response, including when slot 63
has already reached the horizon. The controller blocks writes during the
scan. A scan with no live slots returns (0xffffff, 0). The ARM widens
the interval in all modes. Modes 0 and 1 use the ARM for tree repair.

### FPGA repair

The ARM builds a sparse species-to-reaction index when it loads a model.
In mode 2 it sends up to 16,384 reaction indices to on-chip RAM once
per job. At each pause the ARM collects the affected species from the
exit log and requests a live-slot scan for each one. It widens and clips
the interval as before, then writes the start and exclusive end of the
corresponding dependency row with a single command.

The [lane](../stage2/rtl/lane_b.sv) reads those reactions while the
proposal pipeline is drained. It reuses the 25-cycle propensity unit,
substituting upper populations for actual counts. Reaction indices
and previous masses travel alongside the rate calculation. The ARM
validates repeated-reactant offsets so each row visits a leaf only once.
An overlapping row for another species waits until the preceding row
is fully committed.

The [selector](../stage2/rtl/lane_b_select.sv) updates a leaf's entire
path in parallel. Each level uses the high bits of the reaction index
to read an ancestor. The next bit determines whether to add the mass
change to the left sum. Launches six clocks apart prevent conflicts
even when consecutive updates affect the root. The lane updates the
total with a widened subtraction followed by a widened addition. It
reports overflow before any trajectory can resume. No stale ARM copy
of the total is written back in mode 2.

XSIM checks the total after each range against Python, including paths
on both sides of the root, overlapping ranges and a sum overflow followed
by a new job. The integrated test passed 30,448 bus transactions.
The selector test applies 8,192 mass changes without
reloading any node and checks 32,077 inverse-CDF queries overall.

### Checking the physical memories

The first attempt (`55B30100`) met timing and passed RTL simulation,
but failed on the board. After a fresh load the 4,096-reaction case
took 4,148 clocks instead of 2,227. A second load produced 123 events
instead of 70. Even with a warm image, repeated ARM repairs on
`multisite2` gave different results for identical inputs. That image
was rejected and excluded from the release store.

The routed checkpoint showed two banks implementing the two sources
of mass writes. All 16 RAMB36s had both ENARDEN and WEA tied high.
The revised RTL selects the address and data before a single conditional
write to each memory. The [build check](../stage2/check_w7_ram.tcl)
inspects both ports on the routed mass and selector block RAMs and
stops bitstream generation for an always-writing port. Checking the
write enable alone would flag legitimate RAMs with gated port enables.
The check rejected all 16 mass blocks on the failed build. Both v6 and
the corrected v7 passed with eight mass blocks and 12 selector blocks.

### 10G throughput measurements

These results are for the original v6 scan image (`55B20100`).

[Raw timings, counters and build hashes](../study/results/w7_10g.json)
cover eight consecutive jobs over the physical ZC706 10G link. Four pairs
alternated ARM-first and FPGA-first on one resident image without resetting
either processor or the lane fabric. Each job used `egfr_net`, T = 10,
seed 73 and the same 64 streams. Only the reduction selector changed.
Both modes batch tree writes. The earlier 95.62 M/s result was obtained
with a different image and firmware, so the baseline for this comparison
is the ARM scan on the new image.

| Mean over four jobs per mode | ARM scan | FPGA scan |
|---|---:|---:|
| Time per affected species, μs | 9.115 | 0.720 |
| Total scan time, ms | 85.20 | 6.73 |
| Mean service per pause, μs | 42.06 | 33.44 |
| Simulation time including repair, s | 1.70857 | 1.62828 |
| Simulation, M accepted events/s | 96.10 | **100.84** |
| Complete ARM job, M accepted events/s | 95.18 | 99.83 |
| 10G request to result, s | 1.73234 | 1.65107 |
| 10G request to result, M accepted events/s | 94.78 | **99.45** |

The FPGA scan was **12.66× faster** including GP0 command and readback.
Simulation throughput rose **4.93%** and host-observed throughput rose
**4.92%**. Scans accounted for only 4.99% of the ARM baseline's simulation
time. They now take 0.41%. Of the 311.54 ms spent outside the PL busy
counter per FPGA-scan run, approximately 304.81 ms remains after removing
scans. Those timings motivated the v7 comparison of dependency repair and
the 518,788 mass and node updates.

The simulation timer covers start through completion. The job timer also
includes mailbox copies, initialization and final readout. Host wall time
starts with the mailbox request and ends after receiving all results. It
excludes model compilation, host serialization, offline C validation and
one-time board setup. All 9,021 timed UDP requests completed without
retries. These repeated runs measure timing variation on one workload.

All eight jobs matched C on 263,347,927 busy clocks, 209,861,269 proposals,
164,196,538 firings, 9,317 pauses, 145,283 dependent recomputations and
every one of 22,784 final populations. Both modes scanned 9,347 species
instances. Before benchmarking, the same server passed a 4,096-reaction,
512-species job, rejected a truncated input and ran a 1 × 1 zero-rate job
correctly. The latter checks for stale tree leaves.

### Tree repair measurements

On the physical ZC706 the [egfr_net run](../study/results/w7_repair.json)
used T = 10. The [multisite2 run](../study/results/w7_repair_multisite2.json)
used T = 1. Each used four pairs of jobs on the same resident v7 image
with FPGA scans enabled throughout. The first job in each pair alternated
between ARM and FPGA repair. Both modes visited only set bits of the
dirty-slot mask. All jobs used seed 73 and the same 64 streams per model.
These comparisons measure timing variation on fixed trajectories.

| Mean per job | egfr_net ARM | egfr_net FPGA | multisite2 ARM | multisite2 FPGA |
|---|---:|---:|---:|---:|
| Service per pause, μs | 32.88 | 2.88 | 14.48 | 2.67 |
| Total service, ms | 306.32 | 26.86 | 38.79 | 7.15 |
| Live population scans, ms | 6.91 | 6.82 | 2.04 | 2.04 |
| Dependent rate and tree repair, ms | 147.21 | 8.59 | 15.70 | 1.74 |
| Flush queued node updates, ms | 137.51 | 0 | 16.89 | 0 |
| Other service, ms | 14.70 | 11.44 | 4.15 | 3.37 |
| ARM mass and node updates during service | 518,788 | 0 | 62,596 | 0 |
| Initial load, ms | 9.00 | 9.65 | 2.36 | 2.40 |
| Simulation including service, ms | 1,623.06 | 1,343.60 | 75.37 | 43.73 |
| Simulation, M accepted events/s | 101.16 | **122.21** | 44.30 | **76.35** |
| Complete ARM job, M accepted events/s | 100.14 | 120.65 | 42.26 | 70.43 |
| 10G request to result, M accepted events/s | 99.69 | **119.89** | 40.89 | **67.55** |

FPGA repair reduced total service by **91.23%** on egfr_net and
**81.57%** on multisite2. Simulation throughput increased by **20.80%**
and **72.35%** respectively. Including 10G transfers, the gains were
**20.27%** and **65.18%**. All 8,488 timed UDP requests completed without
retries. The timers use the same boundaries as the v6 comparison above.

Service is elapsed simulation time less the proposal pipeline's busy
clocks divided by 200 MHz. It includes waiting for hardware. Repair
includes leaf writes and queue preparation on ARM, or the range command
and completion wait on FPGA. Other service includes reading the exit
log, computing bounds, polling, restarting and timer overhead. Initial
loading still writes the tree and now also transfers 5,249 dependency
indices for egfr_net and 384 for multisite2.

All 16 timed jobs matched the deferred C model on the following counts.

| Per job | egfr_net | multisite2 |
|---|---:|---:|
| Proposal pipeline clocks | 263,347,927 | 7,316,181 |
| Proposals | 209,861,269 | 5,647,091 |
| Accepted events | 164,196,538 | 3,338,904 |
| Pauses | 9,317 | 2,679 |
| Rates recomputed | 145,283 | 16,226 |
| Final populations checked individually | 22,784 | 4,224 |

The initial load and a second cold load from the verified archive both
passed the 4,096 × 512 case, a 16,384-edge dependency table, overflow
and truncated-program rejection, and a 1 × 1 recovery job. The archive
hashes matched the tested build. After the reload, 28 further multisite2
jobs (12 in mode 2, 12 in mode 1, four in mode 0) reproduced the C
event count, busy clocks and every final population.

At 122.21 M/s, egfr_net reaches 98.0% of the 124.70 M/s proposal
pipeline limit measured in accepted events. More ARM work can be saved
by combining the scan, interval update and repair into one command.
This matters most for multisite2, where service still accounts for 16.3%
of simulation time. This motivated replicating the lane for egfr_net.
With 79 tiles for the shell, six lanes fit by BRAM count alone.
The four-lane measurements below test concurrent service.

## Four-lane integration

The [array](../stage2/rtl/lane_b_array.sv) instantiates four independent
copies of the repaired lane. Each copy has its own 64 streams, population
banks, bounds, scheduler, dependency index, selector and rate unit.
An interval exit stalls only its own lane. There is no shared acceptance
bound across all 256 trajectories.

Vivado 2026.1 routed the four-lane design at 200 MHz with +0.065 ns
setup and +0.034 ns hold slack. All 32 mass RAMs and 48 selector RAMs
passed the write-enable check. XSIM passed 19,247 transactions across
four, one, three and two active lanes and the single-lane regression
passed 30,448 transactions.

| Routed resources | Complete 10G image | Four-lane array |
|---|---:|---:|
| LUTs | 41,752 | 35,752 |
| Registers | 52,854 | 46,013 |
| BRAM tiles | 381 | 302 |
| DSPs | 252 | 252 |

The ARM uses the same GP0 word map within each 4,096-word page. Pages
0–3 select individual lanes and page 15 broadcasts common writes.
The server broadcasts the model, initial counts, intervals and tree,
then seeds each lane separately. A broadcast write to word 1 uses bits
0–3 as a start mask. A read at word `0xF001` gives one status byte per
lane, least significant byte first. [One ARM core](../stage3/arm/ssab_array.h)
services every stopped lane in the snapshot once before polling again.
The high-population scratch array is used to build the initial model.
After launch each lane reads its own updated bounds for repair.

The v8 job server and image `55B40401` use the v7 wire format with
the sixth word replaced by the active lane count from one to four.
There are 256 seed words per active lane. All active lanes use FPGA
scan and repair. A full 512-species ensemble would need 512 KiB for
counts alone, twice the 10G mailbox capacity. The job returns lane
zero first and holds the other results in their count banks. The host
fetches each remaining lane with three words, `0x57475047`, the
original job sequence and the zero-based lane index. A new model
invalidates earlier results. The client checks page identity, size,
event count, sequence, active width and shared run duration.

Each page has 24 header words followed by 64 slot-major count vectors.
The first eight words match v7 except that word 6 holds the lane index.
The 64-bit timer fields at words 8, 10, 12, 14, 16 and 18 give the
common load, common run, lane readout, scan, repair and lane completion
times. Words 20 and 21 identify the job and active width. Words 22–23
measure time inside the ARM pause handler including the resume write.
All timers run at 400 MHz. A lane's completion time includes waiting for
the ARM to observe its done bit.

### Reproducing the array test

Use the same tool paths and model prerequisites as for v7. In a fresh
build directory, the following commands build, check and archive v8.

```powershell
python -m ssafpga build-c --lane-b
python stage2/sim_w7.py --array
New-Item -ItemType Directory stage3/build/img_w7_4x4096_net
Copy-Item stage2/build/w7_array_sim/lane_model_pkg.sv stage3/build/img_w7_4x4096_net
Push-Location stage3/build/img_w7_4x4096_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 4 2 1 4096 0 1
Pop-Location
./stage3/arm/build_ssab.ps1 -Array
python stage3/run_w7_array.py --load --archive --output study/results/w7_array.json
python stage3/run_w7_array.py --model multisite2 --T 1 --output study/results/w7_array_multisite2.json
```

The [benchmark](../stage3/run_w7_array.py) checks the C reference
separately for each group starting at streams 0, 64, 128 and 192.
Every configuration processes the same four groups. One lane runs
four jobs, two lanes run two jobs and four lanes run one job.
The order alternates between ascending and descending lane counts.
Simulation time sums one start-to-last-completion interval per job.
10G wall time includes every program upload, model load, status poll,
readout and result transfer. It excludes host model compilation,
serialization of initial conditions, C verification and board startup.
Rates are averaged over the repeated fixed ensembles.

### Array throughput

[egfr_net](../study/results/w7_array.json) used T = 10 and
[multisite2](../study/results/w7_array_multisite2.json) used T = 1.
The table gives means of four 256-stream ensembles per configuration
on the same physical ZC706 and v8 bitstream, seed 73. Throughput counts
millions of accepted events per second. Speedup uses the one-active-lane
10G rate in the same row group.

| Model | Active lanes | Simulation M/s | 10G M/s | 10G speedup | Mean pause, μs | ARM handler time / simulation |
|---|---:|---:|---:|---:|---:|---:|
| egfr_net | 1 | 121.92 | 119.51 | 1.00× | 3.05 | 1.96% |
| egfr_net | 2 | 243.40 | 236.90 | 1.98× | 3.13 | 3.92% |
| egfr_net | 4 | **485.72** | **463.87** | **3.88×** | 3.31 | 7.82% |
| multisite2 | 1 | 75.43 | 65.73 | 1.00× | 2.86 | 16.15% |
| multisite2 | 2 | 146.89 | 123.13 | 1.87× | 3.28 | 31.48% |
| multisite2 | 4 | **262.94** | **205.75** | **3.13×** | 4.76 | 56.43% |

Each egfr_net ensemble had 656,813,114 events, 840,551,158 proposals,
36,890 pauses and 91,136 final counts. Each multisite2 ensemble had
13,357,641 events, 22,618,676 proposals, 10,677 pauses and 16,896 final
counts. All 24 timed ensembles matched C on every final count and on per-lane
totals for proposals, events, pauses, recomputations and busy clocks. The
28,820 timed UDP requests needed no retries. These are fixed-workload
timings. Four-lane 10G rates ranged from 459.26 to 465.49 M/s for
egfr_net and from 202.72 to 209.98 M/s for multisite2.

On egfr_net the simulation itself scaled 3.98×. Time from request to
last result fell from 5.496 s to 1.416 s. Broadcast initialization cut
model load from 38.77 to 9.81 ms, while reading four count banks still
took 12.93 ms. On multisite2 the simulation scaled 3.49×. The shared ARM
handler took 28.67 ms of the 50.80 ms simulation. Simultaneous pauses
can queue behind another lane. Mean pause includes that delay and
polling. It divides the sum of per-lane elapsed times less PL busy time
by total pauses. The handler fraction counts only time in the ARM pause
handler including hardware waits. It excludes idle polling and does
not measure CPU utilization.

The next useful experiment for multisite2 is to combine live scanning,
interval widening and repair into one PL command per dirty species.
For egfr_net the measurements supported trying a fifth lane. Six lanes
with private tables would leave only 13 BRAM tiles free before extra
buffering. Timing closure and throughput at six lanes are unverified.

## Five-lane integration

The v9 builds run up to 320 trajectories. Each lane still runs the
complete model on 64 independent streams. All lanes can read a reaction
on the same clock, even if they choose five different reactions.

* `55B50501` gives each lane a private copy of the reaction descriptors
  and the dependency lists. This is the control for measuring sharing.
* `55B50502` gives lanes 0 and 1 one pair of tables and lanes 2 and 3
  another pair. Lane 4 keeps private tables. Each table has two
  independent read ports in block RAM. The 4,096 × 120-bit descriptor
  memory and 16,384 × 12-bit edge memory use port A for broadcast writes
  before launch. The server waits for idle hardware before initialization.
  Once running, the lanes need no arbitration or DDR access for lookups.

Population banks, bounds, mutable masses, selector trees, RNG states,
and repair control remain local to each lane. A lane repairing its tree
can read descriptors while its partner proposes new reactions. This
sharing saves on-chip storage. It does not increase the maximum size
of a single model, which remains 4,096 reactions and 512 species.

The [v9 server](../stage3/arm/ssab_array.h) uses pages 0–4, a five-bit
start mask and five six-bit status fields in word `0xF001`. A single
read therefore still polls all lanes. The result header and sequence
checks are unchanged from v8. The host checks the exact image ID,
geometry and server version before submitting a job. XSIM passed 29,600
bus transactions for each variant with 5, 1, 4, 2 and 3 active lanes.

Both initial designs missed the 5 ns clock target after physical
optimization, by 0.191 ns private and 0.126 ns shared. In the private
build, 287 of the 300 worst paths ended at the population banks. The
[v9 count bank](../stage2/rtl/lane_b_counts.sv) registers the addresses
and write payload, then registers the read response before alignment.
The read latency rises from five to seven clocks. Writeback moves from
stage 72 to stage 74, still within the 80-clock issue period. The
standalone test checked 16,642 reads and 766 blocked requests in each
mode. Both revised images closed at 200 MHz with the original clocks.

| Routed ZC706 10G image | LUTs | Registers | BRAM tiles / 545 | DSPs | Setup slack ns | Hold slack ns |
|---|---:|---:|---:|---:|---:|---:|
| v8 four lanes | 41,752 | 52,854 | 381 | 252 | +0.065 | +0.034 |
| v9 five private | 50,975 | 64,945 | 456.5 | 315 | +0.036 | +0.043 |
| v9 five shared | 50,818 | 65,338 | 417.5 | 315 | +0.123 | +0.023 |

Sharing releases 39 BRAM tiles and 157 LUTs on the complete design.
Each removed descriptor and dependency pair accounts for 13.5 + 6 tiles.
The shared image leaves 127.5 tiles free. Both routed checkpoints passed
the 10G bus skew checks with no routing errors. The port check found no
unconditional writes in the 40 mass RAMs and 60 selector RAMs of either
image or the 40 memory primitives in the paired tables.

The first shared build that met timing failed the full-geometry board
test. Lane 0 returned 766 candidates instead of 779. Only slot 0 on
lanes 0 and 1 differed in the final populations. Vivado had moved the
64-entry RNG and time arrays to 24 block RAMs across the four paired
lanes. All 24 had both port B enable and write enable tied high in the
routed checkpoint. The original check covered masses, selector nodes
and shared tables. The [expanded check](../stage2/check_w7_ram.tcl)
inspects all W7 block RAMs and requires distributed slot storage. It
rejected the failing checkpoint with 24 errors and passed all 405 W7
primitives in the private image and 365 in the corrected shared image.
The failing build was never archived.
The benchmark now includes the startup tests in the rollback path.

### Reproducing the five-lane test

Build each target in its own fresh directory. The last Vivado argument
selects private (0) or shared (1) tables. Use the same setting for the
ARM executable and benchmark. Load one target at a time on an idle
board with a verified previous archive.

```powershell
python -m ssafpga build-c --lane-b
python stage2/sim_lane_b.py
foreach ($mode in "private","shared") {
    $shared = [int]($mode -eq "shared")
    $folder = if ($shared) { "img_w7_5x4096_shared_net" } else { "img_w7_5x4096_net" }
    python stage2/sim_w7.py --five $mode
    New-Item -ItemType Directory "stage3/build/$folder"
    Copy-Item "stage2/build/w7_five_$mode/lane_model_pkg.sv" "stage3/build/$folder"
    Push-Location "stage3/build/$folder"
    try {
        vivado -mode batch -source ../../synth/build_image.tcl -tclargs 5 2 1 4096 0 1 $shared
        if ($LASTEXITCODE -or !(Test-Path image_id.txt)) { throw "Check routing and timing" }
    } finally { Pop-Location }
    ./stage3/arm/build_ssab.ps1 -Five $mode
    python stage3/run_w7_array.py --five $mode --load --archive --repeats 2 --output "study/results/w7_five_$mode.json"
    if ($LASTEXITCODE) { throw "Check hardware validation" }
    python stage3/run_w7_array.py --five $mode --model multisite2 --T 1 --output "study/results/w7_five_${mode}_multisite2.json"
    python stage3/run_w7_array.py --five $mode --active 2 3 --repeats 2 --output "study/results/w7_service_$mode.json"
}
```

### Five-lane throughput

The [10G runner](../stage3/run_w7_array.py) submits the same 20 groups
of 64 streams, seed 73, in every main comparison. Each ensemble has
3,284,518,587 accepted events on `egfr_net` (T = 10) or 66,761,920
on `multisite2` (T = 1). One, four and five active lanes need 20, 5
and 4 launches respectively. The order reverses on alternate repeats.
The means use two ensembles for egfr_net and four for multisite2.
Simulation includes ARM service. The 10G rate also includes upload,
loading, polling and paged output. Startup and host reference work
are outside both timers. Retries are totals across repeats.

| Model and tables | Active | Simulation M/s | 10G M/s | Mean pause μs | ARM handler / simulation | UDP retries |
|---|---:|---:|---:|---:|---:|---:|
| [egfr_net private](../study/results/w7_five_private.json) | 1 | 121.89 | 118.92 | 3.07 | 1.98% | 1 |
| egfr_net private | 4 | 485.96 | 456.41 | 3.33 | 7.91% | 5 |
| egfr_net private | 5 | 606.91 | 573.99 | 3.43 | 9.88% | 4 |
| [egfr_net shared](../study/results/w7_five_shared.json) | 1 | 121.88 | 119.42 | 3.09 | 1.99% | 2 |
| egfr_net shared | 4 | 485.90 | 464.62 | 3.35 | 7.96% | 0 |
| egfr_net shared | 5 | **606.76** | **575.28** | 3.46 | 9.94% | 0 |
| [multisite2 private](../study/results/w7_five_private_multisite2.json) | 1 | 75.60 | 65.80 | 2.86 | 16.14% | 0 |
| multisite2 private | 4 | 264.00 | 204.77 | 4.74 | 56.58% | 0 |
| multisite2 private | 5 | 306.09 | 231.19 | 5.91 | 65.60% | 0 |
| [multisite2 shared](../study/results/w7_five_shared_multisite2.json) | 1 | 75.53 | 62.18 | 2.87 | 16.23% | 1 |
| multisite2 shared | 4 | 263.27 | 193.46 | 4.79 | 56.78% | 0 |
| multisite2 shared | 5 | 304.76 | 206.60 | 5.97 | 65.70% | 1 |

On the shared image the fifth lane increased egfr_net 10G throughput
by 23.82% and simulation throughput by 24.87%. The five-lane simulation
rates with private and paired tables differ by less than 0.03% here.
The main benefit of sharing is available memory. On multisite2 the
ARM handler occupied almost two thirds of the run at full width. Fusing
the scan, interval update and tree repair is a better next experiment
for this workload than adding another lane.

The runner compared every group's cycle, proposal, accepted event,
barrier, scan and dependency update counts and every final population
with the C reference. All matched on both images. For each egfr_net
ensemble that is 455,680 population values. UDP retries are included in
wall time. They have a larger impact on the shorter multisite2 jobs.

After a cold reload of the shared archive, the full startup checks
passed again. A [12-repeat multisite2 series](../study/results/w7_five_shared_multisite2_repeat.json)
had zero UDP retries at every width. One, four and five lanes averaged
66.22, 200.03 and 229.92 M/s over 10G respectively. The fifth lane added
14.94% over four. At full width simulation reached 305.42 M/s with
5.94 μs mean pause and 65.73% ARM handler time. The original four-repeat
measurements above are retained. To repeat the longer test, use
`python stage3/run_w7_array.py --five shared --model multisite2 --T 1 --repeats 12`.

The [v8 egfr_net control](../study/results/w7_control_v8.json) reached
485.93 M/s in simulation and 438.86 M/s over 10G with three retries.
The [v8 multisite2 control](../study/results/w7_control_v8_multisite2.json)
reached 262.97 and 206.18 M/s with no retries. Reproduce these with
`--active 4 --groups 20` on the resident v8 server, using the same
models and repeat counts. Use the four-active-lane result on each
v9 build to isolate the incremental effect of the fifth lane.

## Supervisor dispatch

`board_b` covers final populations of static, non-lattice mass-action
networks through order four, with at most four distinct count addresses
per channel. The supervisor keeps models that fit the direct lanes on
their existing route. It checks the compiled range, installed bundle,
live identity and protocol. A cold cost estimate includes image startup.
The supervisor prefers a verified five-lane shared archive, then five
private lanes, four lanes and finally the v7 single lane. A candidate
array in a build directory alone cannot change supervisor dispatch.
A warm pilot uses the requested width up to the image's capacity.
The supervisor ignores rates from other W7 image IDs and widths.
Each `board_b` chunk reports its active lane counts, service times, pauses and
tree traffic under `w7`. The scheduler reserves the complete
64-stream range even when rounding a partial group up. The host forms
32 batches for the usual moment and uncertainty calculation.

The cold estimates use mean simulation rates and median overhead per
launch by image and active width. The supplemental [private](../study/results/w7_service_private.json)
and [shared](../study/results/w7_service_shared.json) runs use six
groups of 64 streams for two and three active lanes.

On each resident v9 image, a board-only request for 384 egfr_net
trajectories at T = 0.1, seed 73 ran five groups and then one without
reprogramming. It produced 12,460,791 events. The maximum absolute
differences from C across all 356 means and sample variances were
2.33e−10 and 1.82e−10 respectively. Both archived bundles passed the
startup tests after cold reloads. A reload took 88.8 s private and
104.2 s shared, each measured once.

On the resident v8 board the supervisor ran 320 egfr_net trajectories
at T = 0.1 and seed 73, with image loading disabled. The four-lane
launch and one-lane tail produced 10,385,600 events. Every one of the
356 means and sample variances agreed with reductions of the five C
groups within 2.33e−10 and 1.78e−9 respectively. A separate cold load
of the archived bundle verified its hashes and repeated the full-width
512-species test, active masks 1/2/3/4, stale-page and invalid-width
rejections, rate overflow and recovery with 16,384 dependency edges.

The earlier v7 supervisor test disabled image loading and ran
`egfr_net` at T = 0.1, seed 73. The two groups starting at streams 0 and
64 produced 2,078,246 and 2,075,899 events. The supervisor chose
`board_b` for a board-only request of 128 trajectories. Its 356 means
and sample variances agreed with direct NumPy reductions of the two
groups to within 2.33e−10 and 4.55e−9 respectively. Online merging
changes floating-point summation order.

## Planning larger networks with MFK

The [offline planner](../study/w7_partition.py) asks which reactions
should share a block if the model is too large for one lane. It uses
the requested time horizon and initial state. The [diagonal mass
fluctuation kinetics solver](../study/mfk.py) integrates means and
variances, evaluating the diagonal of the Jacobian directly. Reactions
above order two or a failed pilot fall back to topology. Neither the
pilot nor the layout changes the simulated stochastic dynamics.

The planner keeps input order as a candidate. It also groups the readers
of a species with its writers in order of decreasing weight, with and
without dividing by reader count. Each group respects the reaction
capacity. Further splits enforce the local species limit, including
catalysts and products. The planner scores two possible memory designs.

* **Common count store** (`--objective repairs`). A change inside a
  population interval requires no bound repair. Estimate a writer's
  weight by integrating its expected firing rate times
  `min(1, (delta / (1 + 0.1 mean + 2 sd))²)` for each changed species.
  This approximates excursions relative to the width of an interval.
  It ranks layouts and does not predict absolute exit counts.
* **Replicated reactant counts** (`--objective populations`). Weight
  each writer by integrated firing rate. Every accepted change must
  reach all other blocks that read the species.

For each objective, choose the layout with the fewest predicted
notifications before running any stochastic streams. There is one
notification per remote reader block per species, even if the block
has several dependent channels. For a coalesced repair, the first
reaction to mark the species dirty is the sender. The [C reference](../stage1/c/lane_b.c)
records these origins and accepted firings. Replaying the same counts
on each candidate keeps the random streams identical. The audit checks
the independently summed number of dependent reactions against the C
update count. Each row aggregates seeds 73, 79 and 89 with 64 streams
each. Planning times are single host observations during other builds.

| Network, horizon | Reactions per block | Selected repair blocks | MFK / total planning s | Input repairs sent remotely | Selected repairs sent remotely | Reduction | Reduction for replicated counts with its own layout |
|---|---:|---:|---:|---:|---:|---:|---:|
| [BCR, 0.1](../study/results/w7_partition_bcr4096.json) | 4,096 | 11 | 2.59 / 3.28 | 2,447 | 102 | 95.8% | 76.5% |
| [BCR, 0.1](../study/results/w7_partition_bcr.json) | 256 | 96 | 1.75 / 2.49 | 13,251 | 804 | 93.9% | 96.6% |
| [egfr_net, 10](../study/results/w7_partition_egfr.json) | 256 | 15 | 0.27 / 0.37 | 93,234 | 73,639 | 21.0% | 35.1% |
| [multisite2, 1](../study/results/w7_partition_multisite2.json) | 64 | 5 | 0.03 / 0.04 | 5,936 | 5,936 | 0% | 30.7% |

On BCR (24,388 reactions, 1,122 species), sequential packing at the
4,096 × 512 limits used 19 blocks. Reusing free space alone used 13
blocks and sent 2,114 notifications. The best topology-only candidate
sent 1,452. MFK selected an 11-block layout with 37, 34 and 31 remote
notifications by seed. Its busiest block per run took 96.7% of all
proposals. For a future DDR implementation, first test pinning the hot
block in BRAM and fetching cold blocks on demand. A fixed assignment
of one block per lane would have a severe load imbalance.

On egfr_net the repair layout would **increase** replicated count
traffic from 2.13 to 4.55 billion notifications. Optimizing specifically
for replicated counts reduces it to 1.38 billion. On multisite2 the
planner retained input order for repairs and a topology-only layout
for populations. These are traffic estimates for a proposed memory
system. They exclude global selection, cache fills and synchronization.
The measured v9 images execute complete resident networks. Running a
partitioned trajectory still requires one global stochastic clock and
a selector over block totals, with consistent updates before reuse.

```powershell
python -m ssafpga build-c --lane-b
python study/w7_partition.py BCR --T .1 --capacity 4096 --order bcr_blocks.json --output study/results/w7_partition_bcr4096.json
python study/w7_partition.py BCR --T .1 --output study/results/w7_partition_bcr.json
python study/w7_partition.py egfr_net --T 10 --output study/results/w7_partition_egfr.json
python study/w7_partition.py multisite2 --T 1 --capacity 64 --output study/results/w7_partition_multisite2.json
```

`--order` exports a list of blocks with zero-based original reaction
indices. Add `--plan-only` to export a layout directly from the pilot
without a C replay. The default reports include predictions, measured
traffic for both objectives, individual seeds and peak candidate counts.

## Reproduce the single-lane hardware test

From the repository root, use the existing Vitis PS-only workspace
described in [stage 3](../stage3/README.md). The simulator generates
the polynomial package used by the image. Build in a fresh directory.

```powershell
python -m ssafpga build-c --lane-b
python stage2/sim_w7.py
New-Item -ItemType Directory stage3/build/img_w7_1x4096_repair_net
Copy-Item stage2/build/w7_sim/lane_model_pkg.sv stage3/build/img_w7_1x4096_repair_net
Push-Location stage3/build/img_w7_1x4096_repair_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 4096 0 1
Pop-Location
./stage3/arm/build_ssab.ps1
python stage3/run_w7.py --load --archive --repeats 4 --output study/results/w7_repair.json
python stage3/run_w7.py --model multisite2 --T 1 --repeats 4 --output study/results/w7_repair_multisite2.json
python stage3/run_w7.py --check-server --compare reduction --repeats 2
python study/w7_ddr.py study/results/w7_repair.json
```

Set `SSA_VETH` and `SSA_FDFD_ZC706` as for the other Ethernet builds.
The [runner](../stage3/run_w7.py) uses the live server by default.
`--load` switches once from an idle, restorable SSA image using the
standard ZC706 system reset, configuration and ARM startup over JTAG.
The W7 image stays resident. No model, command, status or result uses
JTAG. The simulation watchdog is 20 s per 64-slot group to protect
32-bit PL counters. The verified bundle lives in
`SSA_ZC706_images/img_w7_1x4096_repair_net`. The v6 scan image is saved
separately under `img_w7_1x4096_net`. The previous standalone bundle also
remains separate for historical comparisons.

### GP0 word addresses at 0x40000000

Write payload words 16–19 least significant first, then write the index
to the command register while idle. The [descriptor packer](../stage1/ssa_model/lane_b.py)
stores four 9-bit addresses, four signed byte changes, four 3-bit factor
indices (4 means one), four 2-bit offsets, 24-bit mantissa and signed
8-bit shift in the low 120 bits.

| Word | Write | Read |
|---|---|---|
| 0 | | Image ID |
| 1 | Start or resume with total mass | Busy, all done, fault, scanning, repairing in bits 0–4 |
| 2 | Reset job with horizon and index ft + frac | Busy clocks |
| 3 | Seed slot | Proposals |
| 4 | Count at slot × 512 + species | Firings |
| 5, 6 | Bounds (two 24-bit counts), descriptor | Dirty slot bitmap |
| 7, 8 | Upper mass, node's left sum | Done bitmap |
| 9 | Select species for readback | |
| 10, 11 | Write species to 10 to start reduction | Minimum and maximum after scanning clears |
| 12 | Launch repair with begin in bits 14–0 and end in bits 29–15 | Total mass low |
| 13 | Write dependency index in bits 13–0 and reaction in bits 25–14 | Total mass high |
| 14 | Resume using repaired total | |
| 64–127 | | Selected count by slot |
| 128–191, 192–255 | | Low and high words of four 10-bit exit fields per slot, valid bit 9 |
