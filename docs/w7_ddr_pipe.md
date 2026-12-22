# W7 v16 pipelined PL DRAM

The ZC706 image `55BC0101` uses ARM server 16. It retains the
[v15 temperature guard, idle recalibration and line integrity checks](w7_ddr_mig.md#temperature-and-recovery).
All models, commands, telemetry and results travel over the 10G mailbox.

## Capacity

| Quantity | v15 | v16 |
|---|---:|---:|
| Reaction slots with on-chip mass and repair data | 32,768 | 40,960 |
| Resident subtrees | 4 | 5 |
| Maximum on-chip descriptors | 16,384 | 20,480 |
| Dependency entries in PL DDR3 | 131,072 | 163,840 |
| Species | 2,048 | 2,048 |
| Blocks | 128 | 128 |
| Simultaneous trajectories | 16 | 16 |

The extra two 4,096-entry banks hold masses and repair metadata for
8,192 additional reactions. Each resident subtree has 4,096 leaves.
A fifth subtree gives the selector another 4,096 local descriptors.
The planner uses the additional bank when the predicted savings warrant
its setup cost. Earlier bundles retain their original geometry checks.
The network must also satisfy the packing, arithmetic and feature checks.

The PL DRAM table occupies at most 30,720 physical lines of 64 bytes
(1.875 MiB). Lines 0–20,479 hold pairs of descriptors. Lines
20,480–30,719 each hold 16 dependency indices. The flat reaction index
is now 16 bits. Each line still carries a tagged, rotated copy of its
payload for integrity checking.

## Overlapping reads

* The repair engine starts reading the dependency row while it scans
  the populations. It reserves two alternating line buffers and refills
  a buffer after the last index in that line enters the rate pipeline.
  Reads stop at the end of the current row. A short row sharing a line
  with another row can cause a repeated read.
* The cold selector can search for a subsequent reaction before DRAM
  returns the preceding descriptor. A four-entry queue retains each
  stream index, descriptor half and selected mass. The saved random
  draw remains associated with the stream. Responses retire in order
  and the pipeline drains before a repair or another proposal for the
  same stream.
* The [bridge](../stage3/rtl/ssa_mig_bridge.sv) uses eight-entry request
  and response rings between two independent 200 MHz clocks. There are
  at most four outstanding reads. Gray-coded pointers synchronize the
  two directions. Setup writes remain serialized. Idle recalibration
  leaves both ring positions intact.

Server 16 takes two pin words for an accelerated command. The second word
carries the fifth block in the low byte. The remaining bytes must be zero.
The fifth hit counter is GP0 word 136. Word 137 reports the maximum number
of outstanding reads at the lane interface, including clock crossing and
verification. The 23-word result header returns this value as `peak_reads`.
It measures concurrency at the lane. The DRAM bus can also spend time
idle while the selector walks the group and leaf sums.

### Why responses are spaced four cycles apart

The first hardware candidate passed the capacity check and failed
intermittently on BCR. The selector visits slots in order, but the subset
that misses can include adjacent replies for slots with the same index
modulo four. Their population accesses share a bank. Each request occupies
that bank for four cycles, including the corresponding writeback burst.
The [testbench](../stage2/tb/tb_lane_b_ddr.sv) now stalls the controller
for long intervals and delivers consecutive replies. This reproduced the
fault on the original design. The revised bridge spaces retirements at
least four cycles apart while allowing four simultaneous reads.
The original candidate was excluded from the archive and measurements.

## Python path

A repeated `.net` load reads the file and looks up its exact text and
model name in a two-entry process cache. Each caller gets private mutable
reaction dictionaries, populations, parameters and groups. The model
constructs its intermediate representation from the original snapshot
only when requested. The persistent program cache still checks the
current network, file integrity and image geometry. A second two-entry
cache reuses immutable decoded channels while returning a fresh list.
Fresh processes pay the parsing and decoding costs again.

The diagonal MFK pilot now multiplies squared stoichiometric coefficients
by expected propensities. It builds the full noise matrix pattern only
when a full covariance calculation requests it. The planner keeps the
integration tolerances and channel ordering rules.

## ZC706 results over 10G

On 2026-12-21 we measured both images on the physical ZC706 over 10G
UDP. Each BCR run used seed 73, T = 0.1 and 16 streams. Both versions
accepted 4,428,967 of 5,473,684 proposals. The adaptive plan chose
blocks 0, 8, 3 and 6 on both images. All proposals hit in those blocks.

**Staged throughput** divides accepted events by median host wall time for
the board call, including setup, communication and result retrieval with
the model already uploaded. **File-to-JSON time** also includes loading
the model, compilation or cache lookup, residency planning, any upload,
computing moments and JSON encoding. The first call starts with an empty
program cache in a fresh benchmark process and uploads the model.
Repeats reuse the process, cache and board model. Neither timer includes
starting Python, loading the image or checking against the C oracle.
First calls are single observations. All repeat times are medians.

| BCR resident blocks | Misses | Repeats | Staged v15 → v16 (M events/s) | First v15 → v16 (s) | Repeat v15 → v16 (s) | Repeat speedup |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 5,473,684 | 4 | [2.392](../study/results/w7_pipe_15_none.json) → [5.302](../study/results/w7_pipe_16_host_none.json) | 5.735 → 3.015 | 2.250 → 0.905 | 2.49× |
| 1 | 178,768 | 20 | [16.480](../study/results/w7_pipe_15_one.json) → [17.105](../study/results/w7_pipe_16_host_one.json) | 4.880 → 2.379 | 0.661 → 0.328 | 2.02× |
| 2 | 11,055 | 20 | [20.284](../study/results/w7_pipe_15_two.json) → [20.265](../study/results/w7_pipe_16_host_two.json) | 3.401 → 2.373 | 0.608 → 0.289 | 2.11× |
| Adaptive (4) | 0 | 20 | [20.679](../study/results/w7_pipe_15_bcr.json) → [20.770](../study/results/w7_pipe_16_host_bcr.json) | 3.278 → 2.314 | 0.602 → 0.285 | 2.11× |

Pipelining helped most with zero resident blocks. The lane reached four
outstanding reads and FPGA time fell from 1,840.36 to 823.61 ms. With
two or four resident blocks the staged rates differed by less than 0.5%.
Adaptive BCR repair time fell from 1.822 to 1.353 ms despite an increase
from 2,695 to 2,764 dependency reads. Total FPGA time fell from 201.100
to 200.631 ms. End-to-end throughput rose from 7.35 to 15.52 M events/s.

### Separating the Python changes

We also ran the new Python code against the same v15 hardware. Repeat
file-to-JSON times were [1.924 s](../study/results/w7_pipe_15_host_none.json)
with no resident blocks, [341 ms](../study/results/w7_pipe_15_host_one.json)
with one, [292 ms](../study/results/w7_pipe_15_host_two.json) with two
and [289 ms](../study/results/w7_pipe_15_host_bcr.json) with adaptive
residency. The adaptive first call took 2.528 s. On v15 alone the
repeat model load fell from 272.5 to 26.6 ms and compilation, cache
lookup and planning fell from 107.3 to 40.8 ms. This accounts for
almost all of the adaptive end-to-end improvement.

The **public supervisor** also checks eligibility, plans execution,
measures a 1.5 s power baseline and encodes the full result. Its first
and median repeat times over four repeats were
[5.469 and 2.496 s on v15](../study/results/w7_pipe_15_supervisor.json),
[4.629 and 2.296 s with optimized Python on v15](../study/results/w7_pipe_15_host_supervisor.json)
and [4.475 and 2.229 s on v16](../study/results/w7_pipe_16_host_supervisor.json).
That gives 12.0% more accepted events per second end to end. Event
and proposal totals matched the oracle. The maximum absolute error
across means and variances was below 3.46 × 10⁻⁹.

### Capacity and repair controls

Each row below uses the optimized Python code on both images. The
synthetic cases use ten repeats. The other two use four. The staged
measurements include host scheduling and UDP variability, which can
outweigh a small change in FPGA time on short runs.

| Workload | Staged v15 → v16 (M events/s) | FPGA v15 → v16 (ms) | First v15 → v16 (s) | Repeat v15 → v16 (ms) |
|---|---:|---:|---:|---:|
| Synthetic decay, four blocks | [7.821](../study/results/w7_pipe_15_host_repair.json) → [9.205](../study/results/w7_pipe_16_host_repair.json) | 33.89 → 28.28 | 1.184 → 1.307 | 82.63 → 73.32 |
| Synthetic sources, four blocks | [6.320](../study/results/w7_pipe_15_host_five.json) → [7.812](../study/results/w7_pipe_16_host_four.json) | 254.93 → 208.07 | 1.419 → 1.284 | 307.69 → 252.75 |
| Same sources, four → five blocks | 6.320 → [25.397](../study/results/w7_pipe_16_host_five.json) | 254.93 → 59.64 | 1.419 → 1.167 | 307.69 → 110.11 |
| multisite2, four → five blocks | [7.770](../study/results/w7_pipe_15_host_multi.json) → [8.525](../study/results/w7_pipe_16_host_multi.json) | 51.60 → 45.65 | 0.787 → 0.719 | 70.24 → 68.50 |
| egfr_net, one block | [9.870](../study/results/w7_pipe_15_host_egfr.json) → [9.815](../study/results/w7_pipe_16_host_egfr.json) | 22.94 → 22.92 | 0.884 → 0.835 | 48.93 → 49.07 |

* Decay required 31 repair barriers and 507,904 updates. Both images
  fetched 31,744 lines. Prefetch cut repair time from 20.86 to 15.26 ms
  (26.9%). The first call was slower on v16.
* The fifth bank eliminated 327,685 misses on the synthetic sources.
  On multisite2 it eliminated 15,202 misses. [Forcing v16 to use four
  blocks](../study/results/w7_pipe_16_host_multi4.json) took 50.60 ms
  on the FPGA and 70.28 ms end to end.
* The original Python on v15 took [77.91 ms on multisite2](../study/results/w7_pipe_15_multi.json)
  and [95.48 ms on egfr_net](../study/results/w7_pipe_15_egfr.json)
  for repeats. The egfr_net improvement came from the host.

### Implementation and validation

The 200 MHz route passed setup (+0.106 ns), hold (+0.010 ns) and
all six bus skew checks. Timing margin is narrow. Vivado still warns
about the MIG reference clock placement (Place 30-575) with the
dedicated clock route override. Recheck timing after any rebuild.
Utilization rose from 41,858 to 45,933 LUTs, 45,515 to 49,860 flip-flops
and 437.5 to 510.5 of 545 BRAM tiles. Both images use 86 DSPs.

* XSim covered 8,120 transactions and rejected injected descriptor
  and dependency faults. The [board check and tested bundle hashes](../study/results/w7_ddr_pipe_bcr16.json)
  record 94.62 s for bring-up and 3.29 s for checks separately. The
  maximum network filled 30,720 PL DDR3 lines and matched all 32,768
  final counts. Forced recalibration took 728 ms and preserved the
  model ticket. The tested image is archived as `img_w7_ddr_pipe_net`.
* All [45 stress runs](../study/results/w7_pipe_stress.json) passed
  against C across three workloads, three seeds and five successive
  residency choices per seed. A natural 3.08 °C drift triggered a
  discarded BCR attempt, 738 ms recalibration and correct replay.
  [Stream offsets and slot changes](../study/results/w7_pipe_resume.json)
  also matched C. No timed v16 comparison needed a thermal replay.
* The direct benchmarks validated individual final populations after
  each timed call. Matched releases agreed on event and proposal totals,
  block selections, repair barriers, updates and scans. Miss counts
  agreed for identical pin sets.

## Reproduction

Use the board dependencies and build directory layout in
[v15](w7_ddr_mig.md#reproduction). Run `stage3/synth/build_image.tcl`
from `stage3/build/img_w7_ddr_pipe_net` with arguments
`1 2 1 40960 0 7`. The following commands run from the repository root.

```powershell
python stage2/sim_w7_ddr.py --pipe
./stage3/arm/build_ssab.ps1 -Pipe
python stage3/run_w7_ddr.py --pipe --slots 16 --repeats 4 --audit-seeds 79 89 --check-capacity --load --archive --output pipe-board.json
python stage3/bench_w7_ddr.py --pipe --repeats 20 --output pipe-bcr.json
python stage3/bench_w7_ddr.py --pipe --pin-count 0 --output pipe-none.json
python stage3/bench_w7_ddr.py --pipe --pin-count 1 --repeats 20 --output pipe-one.json
python stage3/bench_w7_ddr.py --pipe --pin-count 2 --repeats 20 --output pipe-two.json
python stage3/bench_w7_ddr.py --pipe --model multisite2 --T 1 --slots 8 --capacity 64 --output pipe-multi.json
python stage3/bench_w7_ddr.py --pipe --model multisite2 --T 1 --slots 8 --capacity 64 --pin-count 4 --output pipe-multi4.json
python stage3/bench_w7_ddr.py --pipe --model egfr_net --T .1 --slots 8 --capacity 256 --output pipe-egfr.json
python stage3/bench_w7_ddr.py --pipe --supervisor --output pipe-supervisor.json
python stage3/w7_memory_cases.py
python stage3/w7_memory_cases.py --verify stress.json
python stage3/bench_w7_ddr.py --pipe --model stage3/build/w7_memory_cases/repair.net --T .1 --repeats 10 --fixed --output pipe-repair.json
python stage3/bench_w7_ddr.py --pipe --model stage3/build/w7_memory_cases/five.net --T .5 --repeats 10 --fixed --output pipe-five.json
python stage3/bench_w7_ddr.py --pipe --model stage3/build/w7_memory_cases/five.net --T .5 --repeats 10 --pin-count 4 --output pipe-four.json
```

Use `--mig` for a resident v15 image. The earlier Python baseline uses
commit `0f2c3a0`. The generated workloads are synthetic controls. The
repair case has 16,384 parallel decay reactions consuming one species.
The five-block case has 20,480 equal-rate sources feeding 128 species.
