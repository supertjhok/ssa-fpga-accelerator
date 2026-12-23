# Programmable W7 v30 on the ZC706

## Repair execution

v30 keeps the [v29](w7_ddr_overlap.md) model format, two bound policies,
16 trajectory slots, 128 pages and five resident subtrees. The image ID
is `55CA0101` and the ARM job server version is 30. No model, rate or
partition is built into the image.

**Exact zero test.** For each valid dependency, the lane checks the
coefficient and the four count/offset pairs before loading either
multiplier. A zero mantissa or a count no greater than its falling
factorial offset makes the product zero. Absent factors use count 1
and offset 0. A repeated reactant with two copies required and only
one available therefore takes the zero path. There is no floating-point
threshold. Nonzero products still use the full multiply, shift,
rounding and range checks.

A bypassed operation carries a zero result through a delay matched to
the arithmetic path. If its previous mass was nonzero, the lane writes
the new zero and subtracts the old mass from the affected sums. Only
zero-to-zero results leave those sums alone. The counters include both
kinds of bypass. They do not identify a saving in wall time for the
zero test alone.

**Parallel work and ordering.** The CSR reader pipelines edge pickup,
the compact-record escape lookup and token acceptance. Backpressure
holds both the ID and its classification. Two interleaved rate units
alternate nonzero inputs and execute concurrently. A single ordered
stream retires at most one result per clock. v29 required a gap after
every issue. The external memory limit remains seven outstanding
requests. Each row names distinct reactions. The lane still waits
49 full clocks after its last issue before publishing the next bounds,
issuing a different row or restarting the selector.

For adjacent updates the flat masses, leaf addresses and deltas now
travel together through commit. Each selector level forwards from
the most recent matching left-child write, including two-clock RAM
collisions. The compact cold group sums and block counters also
forward consecutive writes. The controller checks each committed
total against its previous value and the direction of the mass
change, and checks the removed mass against the previous total.

**Telemetry.** Word addresses 156–158 report exact zeros, changes to
zero and issues one clock apart. They occupy words 41–43 in the v30
reply, ahead of the three v29 block histograms. In a supervisor result,
`result.chunks[i]["w7"]["parallel_repair"]` gives `zero_products`,
`zero_patches`, `multiplies` and `adjacent_issues`. Each non-bypassed
dependency counts as one multiply-path launch regardless of reaction
order. The existing `updates` count includes all dependencies, including
the bypasses. The per-launch counters are unsigned 32-bit values.

## Measurement protocol

Use the same [published inputs and caveats](w7_holdout.md#inputs-and-interpretation)
and [six-call schedule](w7_ddr_overlap.md#measurement-protocol) for
both images. Each case starts from a parsed model and an empty host
cache. The timed interval includes the Session snapshot, classification,
any activity pilot, the bounded MFK layout pilot, refinement and uploads,
10G execution, readback and reduction. File parsing, process startup,
image changes and independent C replay are outside that interval.
Device time comes from the ARM timer around FPGA execution.

Each pass uses the same six seeds and 16 trajectories per call.
These are repeated timings of the same random streams. The trimer
and tenfold ligand sensitivity runs are reported separately. Each
case checks the image, bounds, events, proposals, species means and
sample variances and three block histograms against the fixed-point
C replay. C evaluates the original propensity first, then counts zero
results and changes to zero for comparison with the bypass counters.
This checks implementation agreement within the existing fixed-point
model. The comparison measures the hardware changes together.

## Measured performance over 10G

The [raw records](../study/results/w7_parallel_board.json) cover two
passes in opposite image order, v29 then v30 and v30 then v29. Network
order within each pass was held fixed. Each primary pass completed
260,388,528 accepted events per image across ten inputs at 15
network and horizon combinations. Times below are the mean of two
six-call series. Each rate divides total events by total elapsed time
over both passes. Gains compare rates. M/s means millions of accepted
events per second. The two diagnostic rows at the end are excluded
from the aggregate.

| Primary panel | v29 | v30 | Change |
|---|---:|---:|---:|
| End-to-end seconds | 102.573 | 97.475 | -5.098 s |
| End-to-end M/s | 2.539 | 2.671 | +5.23% |
| Device seconds | 76.441 | 72.955 | -3.486 s |
| Device M/s | 3.406 | 3.569 | +4.78% |
| Repair seconds | 34.020 | 30.636 | -9.95% |

| Model | T | v29 s | v30 s | v29 M/s | v30 M/s | End-to-end gain | Device gain |
|---|---:|---:|---:|---:|---:|---:|---:|
| BCR | 0.1 | 2.361 | 2.180 | 11.25 | 12.19 | +8.3% | +0.2% |
| EGFR | 1 | 0.910 | 0.893 | 21.82 | 22.23 | +1.9% | +0.1% |
| Gamma 2 | 10 | 6.102 | 5.254 | 0.1573 | 0.1827 | +16.1% | +16.2% |
| Ji | 10 | 0.661 | 0.624 | 0.8344 | 0.8849 | +6.1% | +4.3% |
| Lyn 745 | 10 | 0.797 | 0.785 | 0.6988 | 0.7094 | +1.5% | +6.6% |
| Fyn | 10 | 1.287 | 1.203 | 0.4349 | 0.4655 | +7.0% | +7.3% |
| Fyn Lig | 10 | 2.766 | 2.610 | 2.286 | 2.422 | +6.0% | +3.6% |
| Jak2 extended | 0.05 | 3.515 | 3.327 | 4.403 | 4.652 | +5.6% | +3.3% |
| Jak2 simplified | 0.05 | 0.785 | 0.752 | 12.83 | 13.39 | +4.3% | +0.9% |
| APC control | 100 | 4.425 | 4.316 | 10.18 | 10.44 | +2.5% | +1.4% |
| Gamma 2 | 100 | 42.181 | 40.521 | 0.7572 | 0.7882 | +4.1% | +4.9% |
| Ji | 100 | 6.027 | 5.863 | 1.879 | 1.932 | +2.8% | +3.2% |
| Lyn 745 | 100 | 6.863 | 6.518 | 1.641 | 1.728 | +5.3% | +5.0% |
| Fyn | 100 | 8.503 | 8.008 | 1.306 | 1.387 | +6.2% | +5.5% |
| Fyn Lig | 100 | 15.389 | 14.622 | 4.47 | 4.705 | +5.2% | +5.2% |
| Gamma 2 (10x ligand) | 10 | 7.371 | 7.124 | 0.2642 | 0.2733 | +3.5% | +5.4% |
| Trimer | 100 | 3.945 | 3.782 | 0.0002606 | 0.0002718 | +4.3% | +89.4% |

The two end-to-end gains were **3.45% and 7.04%**. The corresponding
device gains were **4.74% and 4.82%**. All six primary T=100 cases
improved in both passes, with a pooled end-to-end gain of 4.43%.
Ji and Lyn 745 at T=10 were slower end to end in the first pass.
The short BCR and EGFR runs changed by only 0.2% or less on the
device. Host variability matters at those durations. The trimer
diagnostic accepted only 1,028 events per image per pass.

Starting layouts agreed in all pairs. The supervisor subsequently
chose different resident blocks on Gamma 2 at T=10 in the first
pass and different partitions and pins on Fyn at T=100 in both.
Gamma 2 recorded 4.73 million v29 misses versus 2.43 million v30
misses in that first pass. Fyn took opposite layouts in the second
pass. Restricting comparison to the 27 of 30 primary pairs with
matching block profiles and pins gives **+4.81% end to end and
+4.55% on device**. This sensitivity check changes the workload mix.

The times include automatic recalibrations. One occurred on v29 in
the first Gamma 2 T=10 call in the forward pass. The tenfold ligand
diagnostic had one on v30 in the forward pass and one on v29 in the
reverse pass. Two timings cannot establish a reliable speedup for
every short case. The normal v27/v28 preference stays in place.
Set `SSA_W7_PARALLEL=1` to prefer archived v30.

## Where the cycles went

Each primary pass evaluated 607,694,745 dependencies on each image.
The v30 zero test bypassed 413,170,213 products (68.0%). Of these,
121,721,370 cleared nonzero mass and 291,448,843 left zero unchanged.
Only 2,606 of the 194,524,532 multiply-path launches left the mass
unchanged. Skipping every zero result at commit would have corrupted
the distribution.

The hardware issued 92.85% of dependencies one clock after the
preceding issue. The mandatory v29 gap of 607.7 million clocks per
pass disappeared. Edge and token waits grew by 43.7 million clocks
combined, leaving 564.0 million fewer launch clocks, or 3.38 s at
166.67 MHz. Gamma 2 at T=100 alone saved 1.75 s in repair. A bypass
still needs a dependency read, operand lookup and an ordered result
slot. These measurements cannot separate the contributions of the
two hardware changes.

The next useful targets are the 1.144 billion edge-wait clocks and
853 million exposed drain clocks per pass. Break down the remaining
2.379 billion other repair clocks, including population scans, before
adding arithmetic units. The [compartment benchmarks](w7_compartments.md)
show how little these changes help when repair is rare.

## Implementation and reproduction

Vivado 2026.1 closed timing at 166.67 MHz after placement with
`AltSpreadLogic_high`. The first placement was congested. The successful
run resumed from the optimized checkpoint. The routed design uses
117,101 LUTs (53.57%), 88,496 registers (20.24%), 537 of 545 block RAMs
and 105 DSPs. Setup and hold slacks were +0.159 and +0.024 ns. All 12
bus-skew checks passed with at least 3.622 ns slack. There were zero
routing errors and all 469 RAM checks passed.

In XSim, Gamma 2 at T=1 bypassed 61,215 of 61,827 products, including
310 transitions to zero, and issued 61,558 updates one clock apart.
Repair cycles fell from 157,653 on v29 to 96,098. Fyn Lig at T=5 and BCR
at T=0.1 also passed replay. The [board checks](../study/results/w7_parallel_bringup.json)
cover PL DDR recalibration and restoration, resident choices, invalid
requests and capacity at 61,440 reactions, 4,096 species, 245,760 edges,
128 blocks and 16 slots. The measured 65.79 s image bring-up is separate
from job times. An application changing images for one short job would
have to account for this cost.

Use the [published inputs](w7_activity.md#reproduction) and the
[Ethernet settings](command_reference.md) from the repository root.

```powershell
python -c "from ssafpga import build_c; build_c(lane_b=True)"
python stage2/sim_w7_ddr.py --parallel --activity third_party/catalyst_models/fceri_gamma2.net --horizon 1 --bounds sparse --no-saif
python stage2/sim_w7_ddr.py --parallel --activity third_party/catalyst_models/BCR.net --horizon 0.1 --bounds legacy --no-saif
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_w7_ddr_parallel_net --configurable 16 16
Push-Location stage3/build/img_w7_ddr_parallel_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 21
Pop-Location
./stage3/arm/build_ssab.ps1 -Parallel
```

Use an empty results directory and a verified v29 build. Only programming
uses the cable. All measurements use 10G. Omit `--archive` when the v30
bundle already exists. The final command checks both passes offline.

```powershell
python stage3/run_w7_ddr.py --overlap --load --check-capacity --slots 16 --repeats 1
python study/w7_parallel_board.py --run 29 --order forward
python stage3/run_w7_ddr.py --parallel --archive --load --check-capacity --slots 16 --repeats 1
python study/w7_parallel_board.py --run 30 --order forward
python study/w7_parallel_board.py --run 30 --order reverse
python stage3/run_w7_ddr.py --overlap --load --check-capacity --slots 16 --repeats 1
python study/w7_parallel_board.py --run 29 --order reverse
python study/w7_parallel_board.py
```
