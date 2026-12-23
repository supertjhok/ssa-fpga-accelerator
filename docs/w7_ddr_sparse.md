# W7 v28 for sparse, low-copy networks

The programmable W7 image `55C80101` uses server 28. It retains the
[v27](w7_ddr_ext.md) limits of 61,440 reactions, 4,096 species, 16
interleaved trajectories, five resident subtrees and 128 blocks.
One image accepts both policies. All species, stoichiometries,
rate constants, initial populations and dependency lists come from
the uploaded model. The image has no hypothesis about the identities of
species or the structure of the graph.

## Why the old bounds waste work

A species with one molecule in one trajectory and zero in the others
had a shared interval [0, 2]. A first-order reaction could get twice its
largest current rate. A reaction requiring two copies could be proposed
even when no trajectory contained two. When that last molecule vanished,
the new count of zero was still inside the interval. Its contribution
could stay in the selector indefinitely. In the full FcεRI model, 3,740
of 3,744 species start at zero and many complexes appear only briefly.

On v28, the sparse policy changes three operations.

1. Let *a* and *b* be the minimum and maximum across active trajectories
   at a scan. The lower bound stays at *a* − floor(*a*/10). Use *b* itself
   through seven copies. At eight or more, retain *b* + ceil(*b*/10),
   saturated to the 24-bit maximum. The same rule initializes the tree.
2. Mark a species for a scan after an accepted change to zero, even
   when the lower bound is zero. Keep the usual scan on interval exit.
   Deduplicate species across the dirty trajectories at the barrier.
3. Write the new interval even when its upper endpoint is unchanged.
   In that case skip the entire dependency row. Both the edge reader
   and the metadata prefetcher wait for this decision in sparse mode.
   Otherwise skipped tokens could contaminate the next row.

Mass-action propensities with nonnegative rates are nondecreasing in
each reactant count. The product of falling factorials evaluated at the
upper endpoints therefore dominates the actual propensity. The scan
covers all live slots, and a changed slot cannot issue a new proposal
outside its envelope before repair. If the upper endpoint is unchanged,
its contribution to every selector mass is unchanged too. The PL uses
the actual population at acceptance. The C shortcut based on lower
rates separately refreshes those rates if the minimum changes.

This retains rejection SSA with the existing fixed-point rates, time
arithmetic and random number generator. Rejections consume draws, so
changing bounds changes sample paths for the same seed. A single envelope
still combines maxima from different trajectories. For example, two
reactants may each be present in only one slot and never coexist.

## Selection and compatibility

Use `ddr.compile_model(model, T, variant=images.W7_DDR_SPARSE, bounds="auto")`
or `python stage3/run_w7_ddr.py --sparse --bounds auto`. The explicit
alternatives are `legacy` and `sparse`. Older images reject an explicit
sparse request.

The automatic classifier counts each species once if it occurs as a
reactant and some reaction changes its population. Both tests ignore
zero-rate reactions. This excludes fixed catalysts, product-only sinks
and unused species. Among these mutable reactants, multiply the **median
positive initial count** by the **fraction initially occupied**. The
median limits the effect of one abundant pool. The occupancy factor
counts initially empty complexes without letting a majority of zeros
force the score to zero. Prefer v28 sparse for scores ≤ 8 and v27 legacy
otherwise. All-empty reactants score zero. When there are no mutable
reactants, use the original mean over all species.

Inspect `copy_profile` in the DDR entry of `result.profile["board_images"]`
or in `partition(model, T)`. The classifier runs before simulation and
uses no random samples. Rate edits that enable or disable reactions can
change the score. The packed model and the planner apply the same rule.
The threshold remains empirical. The score does not weight reaction
traffic, predict rapid population changes, or account for the horizon.
It can miss a particularly fast minority of channels. The
[additional published-network measurements](w7_holdout.md) test the
frozen classifier at two horizons and examine the cost of padding
fixed species.

The fixed-ensemble supervisor and the exact-batch scheduler prefer v28
for low-copy DDR jobs and v27 for dense DDR jobs. Both check capacity
and retain fallback releases. For jobs beyond direct-lane capacity, the
exact scheduler chooses the DDR version before comparing switching and
execution costs across families. This can incur a reload even on short
jobs. Its `board_image="loaded"` override prevents switches. An aligned
EGFR ensemble can also use the five-lane array. Offline `partition`
reports the preferred DDR image and bounds without checking installation.

The launch uses bit 7 of the scale word, passed through as bit 15 of the
PL initialization command. The immutable upload and its ticket stay
the same. Switching invalidates the ARM mass tree and restore list.
The host maintains separate residency feedback for each policy.

### Automatic selection on the board

The [10G selection check](../study/w7_selection.py) restricted the device
to the ZC706 and left the image policy on `auto`. Planning left the
live image unchanged. Each run used 16 trajectories and seed 8011.
The [recorded results](../study/results/w7_selection.json) include the
live image ID, whether programming occurred and the accepted count.
Every count, species mean and sample variance matched the corresponding
fixed-point C run.

| Network | Schedule | Initial copies/species | Action | Accepted |
|---|---|---:|---|---:|
| FcεRI, T=10 | Statistical stopping | 1.82 | v27 → v28 sparse | 155,904 |
| FcεRI, T=10 | Fixed ensemble | 1.82 | Reuse v28 sparse | 155,904 |
| BCR, T=0.1 | Fixed ensemble | 1,604.28 | v28 → v27 legacy | 4,426,828 |
| EGFR, T=1 | Statistical stopping | 5,089.89 | Reuse v27 legacy | 3,308,853 |

Use `python study/w7_selection.py` to check plans against the live
board. Add `--run --output stage3/build/selection.json` to exercise
switching and compare with C. With a v27 or v28 starting image, the
check switches twice and ends with the starting image.

### Mixed populations on the ZC706 over 10G

The [paired check](../study/w7_classifier.py) used three complete,
hash-verified [Catalyst inputs](w7_ddr_ext.md) with their published
initial counts. A separate sensitivity case increased only the initial
free ligand in FcεRI from 6,000 to 60,000. All 58,276 reactions, rates
and other initial populations stayed fixed. The four occupied pools
have a median of 400 copies in both cases. The score is 400 × 4 / 3,744.
Only the modified input changes the decision relative to the old mean.

| Input | Mean copies | Score | Auto | v27 legacy | v28 sparse | Faster by |
|---|---:|---:|---|---:|---:|---:|
| BCR, T=0.1 | 1,604.28 | 1,604.28 | v27 | 95.5 ms | 116.1 ms | 1.22× |
| EGFR, T=1 | 5,089.89 | 2,359.55 | v27 | 75.2 ms | 91.5 ms | 1.22× |
| FcεRI, T=10 | 1.82 | 0.43 | v28 | 3,236.9 ms | 240.8 ms | 13.44× |
| FcεRI, 10× ligand, T=10 (sensitivity) | 16.25 | 0.43 | v28 | 7,010.7 ms | 543.2 ms | 12.91× |

Times are medians of three host-timed `ddr.run` calls per configuration
after one warm-up. Each runs 16 trajectories and returns final counts.
The releases used the same pinned blocks and seeds. Timings include 10G
submission and readback, excluding compilation, image changes, model
upload and C verification. A recalibration raised one v28 sensitivity
call to 1.949 s. All trials are in the [raw results](../study/results/w7_classifier.json).
The two releases were timed in separate blocks. With three seeds and
one sparse topology, these results establish a case the old rule missed
and leave generalization to other mixtures open.

Separate automatic runs checked live image IDs, accepted totals and
all species means and variances against C. BCR and the sensitivity case
used fixed ensembles. EGFR and published FcεRI used the stopping scheduler.
The supervisor reused v27 for the first two dense models, switched to
v28 for published FcεRI and reused it for the sensitivity case. All 24
timed runs matched their own policy's C counters, block selections and
final populations. Different policies may consume different random draws.

To repeat, start with the verified v27 server idle and the normal 10G
environment. The automatic step changes the live image and ends on v28.
The report step runs offline.

```powershell
python study/w7_classifier.py 27 stage3/build/classifier27.json
python study/w7_classifier.py auto stage3/build/classifierauto.json
python study/w7_classifier.py 28 stage3/build/classifier28.json
python study/w7_classifier.py report study/results/w7_classifier.json
```

## Validation on the complete published FcεRI network

The [source models and provenance](w7_ddr_ext.md) are unchanged. At T=1
the RTL replay of the ARM command stream matched the native C reference
for every entry of the 16 × 3,744 population matrix and all five counters
in each row below. Both policies ran with seed 73 and the same pin set.

| Envelope | Proposals | Accepted | Barriers | Scans | Dependency updates |
|---|---:|---:|---:|---:|---:|
| Legacy | 34,227 | 9,121 | 89 | 105 | 159,207 |
| Sparse | 18,483 | 9,155 | 307 | 426 | 61,827 |

The [statistical check](../study/w7_bounds.py) uses 64 independent
groups of 16 trajectories per solver per horizon, with group seeds
28001–28064. The fixed-point reference uses the staged reaction order.
The independent reference is JumpProcesses.jl RSSACR. All 3,072
fixed-point trajectories conserved the Lig, Lyn, Syk and Rec totals
(6,000, 28, 400 and 400), including molecules in complexes.

| T | C reference | Proposals | Accepted | Acceptance |
|---:|---|---:|---:|---:|
| 10 | Legacy | 2,560,581,435 | 10,157,050 | 0.397% |
| 10 | Sparse | 65,490,651 | 10,224,711 | 15.61% |
| 100 | Sparse | 2,400,934,804 | 342,552,311 | 14.27% |

For the first four free species in the input file, compare group means
and unbiased within-group variances against Julia at T=10 and T=100,
and against legacy at T=10. Also compare total accepted events per group
against legacy at T=10. The [group data and results](../study/results/w7_bounds.json)
use paired differences by seed with 63 degrees of freedom and a Bonferroni
adjustment across 25 two-sided Student intervals. All simultaneous 95%
intervals included zero. For example, the T=100 free Syk mean differed
from Julia by +0.403 copies, interval [−0.819, +1.626]. This finite check
does not establish equivalence or test every rare complex. The Julia
comparison is statistical. The C-to-RTL comparison is bit for bit.

## Board results over 10G

The full published FcεRI network has 58,276 reactions and 3,744 species.
At T=100 v28 completed a warm call in 7.30 s, down from 142.54 s on
v27. It delivered 19.01 times as many accepted events per second while
using 95.2% less board input energy per accepted event.

| T | Image | Acceptance | Accepted/s | Warm s | First s | Core µJ/event | Board µJ/event |
|---:|---|---:|---:|---:|---:|---:|---:|
| 10 | v27 | 0.376% | 50,276 | 3.049 | 8.425 | 80.205 | 315.951 |
| 10 | v28 | 15.862% | 496,495 | 0.317 | 4.167 | 6.914 | 29.898 |
| 100 | v27 | 0.291% | 38,191 | 142.539 | 353.362 | 107.406 | 424.398 |
| 100 | v28 | 14.282% | 726,123 | 7.303 | 11.891 | 4.763 | 20.335 |

Each call ran 16 trajectories through the supervisor, including transfers,
moment reduction and JSON serialization. Each warm column is an independent
median of five windows at T=10 and three at T=100. The faster T=10 runs
fit five calls per window, versus one previously. The T=100 windows each
contain one call. These use the [previous board traces](../study/results/w7_ext_raw.zip)
and [new board traces](../study/results/w7_sparse_raw.zip) from separate
sessions on the same ZC706. The [summary](../study/results/w7_sparse_report.json)
also gives PL rates, idle brackets, incremental energy and pooled results.

First is a single file-to-JSON run with empty host caches on an already
configured board. At T=100 the initial v28 energy campaign reused the
model already on the board (11.881 s). A separate cold-start audit after
BCR forced a fresh transfer (0.162 s upload, 11.891 s total) and reproduced
the same result. The table uses that audit. The v27 first call included
a thermal discard and replay. One v27 warm T=100 window also included
recalibration. Use warm throughput for the speedup comparison.

Core is measured VCCINT, including PL logic and BRAM. Board is the
GPP-3323 CH1 input, including regulators, DRAM and other peripherals.
Both are gross warm energy divided by accepted events. The ARM rail
logger sampled every 20 ms. Neither column includes the host PC.
Median idle-subtracted T=100 costs were 11.699 → 0.337 µJ/event on the
core rail and 41.640 → 0.949 µJ/event on the board. Subtracting two
similar powers makes these estimates sensitive to baseline drift.

### Isolating the policy

The T=10 audit changed the envelope on the same v28 ticket and five
pinned blocks, then switched back. Both settings matched their own C
references on every population, block selection count and work counter.
Seeds 8011 and 8101 reproduced the v27 proposal and event counts in
legacy mode. At seed 8101, with warm tables in both cases, PL throughput
rose from 45,074 to 746,782 accepted events/s at the same clock.
Proposals fell from 35,538,802 to 1,088,917 while dependency updates
rose from 334,176 to 1,972,552. Returning to sparse at seed 8011
reproduced all 59,904 populations. A separate T=100 check matched all
populations for both seeds.

The next bottleneck is repair. At T=100 the median v28 call spent
3.70 s in repair and processed 52.3 million dependency updates. A useful
next experiment is to share bounds among smaller groups of trajectories
and measure the extra storage and work per accepted event. The result
on FcεRI alone cannot predict gains on other sparse models.

### Dense controls and implementation

Both dense networks automatically used legacy bounds. At 256 trajectories
per call, all common seeds matched v27 for accepted counts and hashes of
the full mean and variance vectors (10 EGFR seeds, 6 BCR seeds).
Throughput fell by about 16%. Keep v27 available for dense networks.

| Model | Image | M accepted/s | Warm s | First s | Core nJ/event | Board nJ/event |
|---|---|---:|---:|---:|---:|---:|
| EGFR | v27 | 45.40 | 1.166 | 2.018 | 87.45 | 330.70 |
| EGFR | v28 | 38.14 | 1.388 | 2.199 | 92.30 | 378.29 |
| BCR | v27 | 45.20 | 1.567 | 3.183 | 88.05 | 331.97 |
| BCR | v28 | 38.20 | 1.854 | 3.348 | 91.70 | 376.61 |

The 200 MHz implementation missed setup by 0.108 ns, still 0.094 ns
after further optimization. The tested image uses a **fixed 166.67 MHz**
FCLK0. Vivado generated a matching PS initialization file (1 GHz IO PLL
divided by six). The tested implementation reused the first routed
checkpoint with a 6 ns FCLK0 constraint and changed the network MMCM
input period to 6 ns and multiplier to 7.5. The 125 MHz and 156.25 MHz
outputs were verified in the timing report. The supplied build sources
set those parameters directly for new builds. A fresh route can differ.
The ARM global timer remains 400 MHz. All supply settings were unchanged.

Final setup and hold slack were +0.046 and +0.020 ns. All six bus-skew
checks passed, with zero routing errors and 469 W7 RAMs checked. The
design uses 115,559 LUTs, 82,650 registers, 537 of 545 BRAM tiles and
86 DSPs. The 10G tests exercised all 128 blocks, 245,760 edges, sparse
readback and DRAM recalibration. The archived bundle includes the PS
initialization script, bitstream, firmware and version markers.

## Reproduction

Follow the [v27 build setup](w7_ddr_ext.md#reproduction) in a fresh
`stage3/build/img_w7_ddr_sparse_net` folder with the same configurable
package and `build_image.tcl -tclargs 1 2 1 61440 0 19`. From the repo root
with the normal board environment, run the following commands.

```powershell
python -c "from ssafpga.simulate import build_c; print(build_c(lane_b=True))"
.\stage3\arm\build_ssab.ps1 -Sparse
python stage2/sim_w7_ddr.py --sparse --activity third_party/catalyst_models/fceri_gamma2.net --horizon 1 --no-saif
python stage2/sim_w7_ddr.py --sparse --bounds legacy --activity third_party/catalyst_models/fceri_gamma2.net --horizon 1 --no-saif
python study/w7_bounds.py study/results/w7_bounds.json
python stage3/run_w7_ddr.py --sparse --load --archive --check-capacity --slots 16 --repeats 1 --output stage3/build/bringup28.json
python study/w7_ext.py 28 stage3/build/v28T10 fceri_gamma2 --horizon 10 --n 16 --switch-check
python study/w7_ext.py 28 stage3/build/v28T100 fceri_gamma2 --horizon 100 --n 16 --audit-first --repeat 3
python study/w7_ext.py 28 stage3/build/v28 egfr_net BCR --check
python study/w7_ext.py 28 stage3/build/v28cold fceri_gamma2 --horizon 100 --n 16 --audit-first --repeat 0 --check
```

To reproduce the summary offline, extract both raw archives under
`stage3/build` in a clean workspace. Use this order so the separate
cold audit is checked against its timed session.

```powershell
python study/w7_ext_report.py stage3/build/v27 stage3/build/fc10 stage3/build/fc100 stage3/build/v28 stage3/build/v28T10 stage3/build/v28T100 stage3/build/v28cold --output study/results/w7_sparse_report.json
python study/w7_bounds.py study/results/w7_bounds.json --recheck
```
