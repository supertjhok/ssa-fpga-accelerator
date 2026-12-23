# W7 v29 on the ZC706

The programmable v29 image (`55C90101`, ARM server 29) retains 61,440 reaction
descriptors, 4,096 species, 16 trajectory slots, 128 selector blocks and
five resident subtrees. Both bound policies use the same bitstream.
It runs at 166.67 MHz, the same frequency as [v28](w7_ddr_sparse.md).
[Dense v27](w7_ddr_ext.md) runs at 200 MHz.

On the 15 primary published network and horizon combinations, v29 cut
six-call execution time from **114.45 to 103.40 s** in aggregate. The
largest benefits came from long, repair-heavy runs. The two dense cases
lost device throughput. Automatic selection still prefers the verified
v27/v28 pair. Set `SSA_W7_OVERLAP=1` to prefer the archived v29 image
for DDR jobs. The activity classifier continues to select the bounds.

## Changes in the repair engine

1. **Barrier setup.** Previously the lane cleared 64 words of 64 species
   flags before processing each repair log. One validity bit per word
   now clears in parallel with log capture. On the first visit the word
   reads as zero, and the first mark replaces its stale contents.
2. **Row transition.** After issuing the last dependency in a row, the
   lane can immediately walk the remaining log, suppress duplicates
   and scan the next population range. These operations use resources
   independent of the in-flight propensity updates. A countdown still
   protects the next bounds write, dependency issue and selector restart
   for 49 full clocks. A dependency row still issues at most once every
   two clocks. The old drain counter now measures only the wait left
   after this overlap. Use total repair clocks to assess the savings.
3. **Block attribution.** Two 32-bit counters for each destination block
   record completed upper propensity evaluations and actual mass changes.
   The address is the high seven bits of the 19-bit selector leaf index.
   A pipelined read, add and write supports consecutive issues to the
   same block. A validity mask avoids a reset sweep. These counters
   describe the reactions *receiving* updates. They cannot identify the
   triggering reaction or charge a precise number of stall cycles to a block.

The ARM reads word addresses 512–639 and 640–767 after the lane stops.
After the 41 fixed words it returns one array each for evaluations, mass
changes and proposal counts, then the v27 population frame. Relative to
v28 this adds eight bytes per active block, at most 1,024 bytes. The
decoder checks both sums against the original launch totals. Hardware
counters wrap modulo 2³². Keep individual launches below that range for
unambiguous attribution.

The supervisor exposes `result.chunks[i]["w7"]["block_profile"]` with
`sizes`, `selections`, `block_updates` and `block_patches`, summed across
the chunk's launches. Interpret the arrays against that call's page
boundaries. [Adaptive refinement](w7_refine.md) can move the boundaries
after the survey. Its decision rule still uses measured cold and repair
time so that this comparison isolates the hardware change.

## Measurement protocol

The [runner](../study/w7_overlap_board.py) uses separate empty host caches
for each case and release. The ZC706 starts each group with the matching
verified image already idle. All jobs, model uploads, counters and results
use the 10G UDP link. Each case includes Session construction from a parsed
model, classification, any activity pilot, the bounded MFK layout pilot,
six calls with `board_runs=6`, refinement, uploads, execution, readback
and host reduction. Each call uses 16 trajectories, starting at stream
zero for seeds 8011, 8101, 8123, 9011, 9012 and 9013. EGFR and Ji use one
16-stream exact stopping batch to exercise the DDR selector.

End-to-end throughput divides accepted events by that whole interval.
Device time uses the ARM timer around the FPGA run. Warm rates are
medians of the last four calls. File parsing, process startup, image
changes and independent C validation are outside the interval. Different
horizons for one input share the same underlying network. The trimer
and tenfold ligand cases are diagnostics, excluded from primary totals.
See [input provenance and caveats](w7_holdout.md#inputs-and-interpretation).

The independent fixed-point C replay checks proposals, accepted events,
means and sample variances for every species. For v29 it also collects
per-reaction selection, evaluation and mass change counts, then sums
them into the exact page boundaries used on that call. This tests the
hardware and protocol against the implemented numerical algorithm.
It does not establish the biological accuracy of the input models.


## Board results

The [raw measurements](../study/results/w7_overlap_board.json) include
the fresh v27/v28 baseline, v29 and the repeats. Each primary arm ran
1,440 trajectories and accepted 260,388,528 events. Rates below are
millions of accepted events per second. Each time covers all six calls.
Both percentage columns compare throughput with the previous release.
The last two rows are diagnostics.

| Model | T | Prior version | Prior s | v29 s | Prior M/s | v29 M/s | End-to-end gain | Device gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BCR | 0.1 | 27 | 2.157 | 2.362 | 12.31 | 11.25 | -8.7% | -16.6% |
| EGFR | 1 | 27 | 0.919 | 0.907 | 21.6 | 21.88 | +1.3% | -16.2% |
| Gamma 2 | 10 | 28 | 5.599 | 6.606 | 0.1714 | 0.1453 | -15.2% | +14.9% |
| Ji | 10 | 28 | 0.608 | 0.688 | 0.9076 | 0.8018 | -11.7% | +19.0% |
| Lyn 745 | 10 | 28 | 0.791 | 0.848 | 0.7042 | 0.6569 | -6.7% | +17.0% |
| Fyn | 10 | 28 | 1.223 | 1.328 | 0.4579 | 0.4214 | -8.0% | +16.4% |
| Fyn Lig | 10 | 28 | 2.626 | 2.906 | 2.407 | 2.175 | -9.7% | +6.7% |
| Jak2 extended | 0.05 | 28 | 3.333 | 3.448 | 4.643 | 4.488 | -3.3% | +2.2% |
| Jak2 simplified | 0.05 | 28 | 0.775 | 0.832 | 12.99 | 12.11 | -6.8% | +2.7% |
| APC control | 100 | 28 | 5.100 | 4.419 | 8.833 | 10.19 | +15.4% | +19.6% |
| Gamma 2 | 100 | 28 | 48.071 | 42.362 | 0.6644 | 0.754 | +13.5% | +16.3% |
| Ji | 100 | 28 | 7.389 | 6.027 | 1.533 | 1.88 | +22.6% | +24.5% |
| Lyn 745 | 100 | 28 | 8.183 | 6.766 | 1.376 | 1.664 | +20.9% | +23.7% |
| Fyn | 100 | 28 | 10.142 | 8.500 | 1.095 | 1.307 | +19.3% | +22.6% |
| Fyn Lig | 100 | 28 | 17.534 | 15.399 | 3.923 | 4.467 | +13.9% | +17.6% |
| Gamma 2 (10x ligand) | 10 | 28 | 6.866 | 8.077 | 0.2836 | 0.2411 | -15.0% | +16.5% |
| Trimer | 100 | 28 | 3.659 | 4.037 | 0.000281 | 0.0002546 | -9.4% | +1.7% |

Across the primary panel the aggregate rate rose **10.7%**, from
2.275 to 2.518 M/s. Device time fell from 90.01 to 76.41 s, raising
device throughput 17.8%. The six primary T=100 cases alone improved
from 96.42 to 83.47 s, a 15.5% throughput gain. The aggregate weights
long jobs heavily. It does not predict the speedup for a typical model.

Both primary arms recorded 607,694,745 evaluations, 316,243,296 changes
and 21,935,391 repair barriers. Total repair time fell from 47.81 to
34.02 s (28.8%). Exposed drain clocks fell from 1.747 billion to
853 million (51.2%). The validity mask saves 64 clear clocks per
barrier, about 1.40 billion clocks across the panel. Device gains on
the 13 sparse cases ranged from 2.2% to 24.5%. BCR and EGFR together
spent only 10.5 ms in repair on v27. Their roughly 16% lower device
throughput on v29 tracks the clock reduction. Keep v27 for these jobs.

### What the counters reveal

During the last four BCR calls, zero-based block 9 drew 3.1% of proposals
but 95.4% of repair evaluations. Only 4.0% of those evaluations changed
a mass. The high fraction of redundant work there has little absolute
cost. In contrast, Gamma 2 at T=100 spent 16.10 s on v29 repairs. In
its last four calls, block 0 drew 5.5% of proposals and 12.9% of
evaluations, including 17,439,075 unchanged results. This is a stronger
target for testing an exact early-out, such as detecting an unchanged
zero product before launching a multiply. A low change fraction alone
does not justify skipping any evaluation.

### Repeatability and validation

* Each primary case has one six-call series per image. The seven short
  sparse cases together took 14.955 s on v28 and 16.657 s on v29. A
  second pass with image order reversed took 16.197 s on v28 and
  14.624 s on v29. Device time was stable at 2.796 versus 2.544 s
  in both passes (+9.9% throughput). Host startup varied and Fyn
  recalibrated once on v28 in the reverse pass. Short-case end-to-end
  differences are inconclusive. Repeats are separate from the primary sums.
* The first v27 BCR series after programming took 3.155 s with one
  recalibration. Both dense baselines were repeated after warm-up. The
  table uses that settled pair and retains the first pair in `initial_v27`.
  Neither primary arm recalibrated. One recalibration in the tenfold
  ligand diagnostic on v29 is included in its row.
* Across the 17 matched pairs, all 204 timed calls matched C for
  accepted events, proposals and 702,360 species moments. All 1,133
  v29 block observations matched the three C histograms. Every paired
  call matched on barriers, scans, updates, changed masses, pin choices
  and misses. The 84 reverse-order calls passed the same C checks.
* The [bring-up record](../study/results/w7_overlap_bringup.json) includes
  bundle hashes, the 65.92 s image switch, DDR recalibration and restore,
  and the maximum-size 61,440-reaction, 4,096-species capacity test with
  245,760 edges, 128 pages and up to seven outstanding reads. This
  engineering fixture is excluded from performance totals.

## Implementation and reproduction

Vivado 2026.1 routed the design using 115,743 LUTs (52.95%), 82,300
registers, 537 of 545 block RAM tiles and 86 DSPs. Setup and hold slack
were +0.177 and +0.020 ns. All 12 bus skew constraints passed with at
least 3.573 ns slack. There were zero routing errors and all 469 RAM
checks passed. The XSim replay of Gamma 2 at T=1 used 8.4% fewer run
clocks than v28 and matched C on every population and counter. BCR at
T=0.1 passed the legacy bounds replay.

Use the [published inputs](w7_activity.md#reproduction) and the
[Ethernet build settings](command_reference.md) from the repository
root. Build and test the candidate separately from the earlier bundles.

```powershell
python -c "from ssafpga import build_c; build_c(lane_b=True)"
python stage2/sim_w7_ddr.py --overlap --activity third_party/catalyst_models/fceri_gamma2.net --horizon 1 --bounds sparse --no-saif
python stage2/sim_w7_ddr.py --overlap --activity third_party/catalyst_models/BCR.net --horizon 0.1 --bounds legacy --no-saif
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_w7_ddr_overlap_net --configurable 16 16
Push-Location stage3/build/img_w7_ddr_overlap_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 20
Pop-Location
./stage3/arm/build_ssab.ps1 -Overlap
```

Use a clean output directory for each series. Only the image loader uses
the programming cable. Start with an idle v28 board, working 10G link,
and verified v27/v28 archives. The first two switches below assume a
fresh candidate build. The final report command works offline.

```powershell
python study/w7_overlap_board.py --run 28
python -c "from ssafpga import images,net,w7; link=net.Link(); w7.activate(link,variant=images.W7_DDR_EXT); link.close()"
python study/w7_overlap_board.py --run 27
python study/w7_overlap_board.py --run 27 --root stage3/build/overlap_settled
python stage3/run_w7_ddr.py --overlap --load --archive --check-capacity --slots 16 --repeats 1 --output stage3/build/bringup29.json
python study/w7_overlap_board.py --run 29
python study/w7_overlap_board.py --run 29 fceri_gamma2 fceri_ji fceri_lyn_745 fceri_fyn_archive fceri_fyn_lig gen_Barua2009 gen_JakSimple --root stage3/build/overlap_reverse
python stage3/run_w7_ddr.py --sparse --load --slots 16 --repeats 1
python study/w7_overlap_board.py --run 28 fceri_gamma2 fceri_ji fceri_lyn_745 fceri_fyn_archive fceri_fyn_lig gen_Barua2009 gen_JakSimple --root stage3/build/overlap_reverse
python study/w7_overlap_board.py --settled stage3/build/overlap_settled --reverse stage3/build/overlap_reverse
```
