# Bounding the MFK layout pilot on W7

Across 15 network and horizon combinations from ten published benchmark
inputs, **first-call time summed over the suite fell from 311.14 s
to 40.71 s (7.64×)**. Aggregate production throughput rose from
0.139 to 1.065 million accepted events/s. This is the ratio of total
events to total wall time for one cold call per input. It gives more
weight to long jobs. The median individual speedup was 3.58×, and
10 of the 15 first calls were faster.

The layout pilot accounted for **274.98 s before and 3.65 s after**.
The ten cases previously lacking a cap fell from 283.95 s to 12.11 s
in total. Fyn and APC at T=100 account for most of the aggregate
saving. For APC, the new 1.359 s first call includes 76 ms for MFK and
221 ms for the separate activity pilot. The latter still chose v28.

## First-call results

All rates are millions of accepted events per second (M/s). First-call
times include both pilots and a new layout and upload. The selected
image was already loaded. The last two rows are extra diagnostics.

| Network | T | First s before | First s after | Speedup | M/s before | M/s after |
|---|---:|---:|---:|---:|---:|---:|
| BCR | 0.1 | 3.189 | 1.993 | 1.60× | 1.388 | 2.221 |
| EGFR | 1 | 0.417 | 0.429 | 0.97× | 7.941 | 7.705 |
| Gamma 2 | 10 | 4.787 | 5.666 | 0.84× | 0.033 | 0.028 |
| Gamma 2 | 100 | 12.135 | 12.414 | 0.98× | 0.436 | 0.426 |
| JI | 10 | 1.482 | 0.413 | 3.58× | 0.063 | 0.227 |
| Lyn 745 | 10 | 3.583 | 0.605 | 5.92× | 0.026 | 0.156 |
| Fyn | 10 | 6.459 | 1.086 | 5.95× | 0.014 | 0.087 |
| Fyn Lig | 10 | 2.163 | 2.148 | 1.01× | 0.487 | 0.491 |
| Jak2 extended | 0.05 | 2.851 | 2.869 | 0.99× | 0.904 | 0.899 |
| Jak2 simplified | 0.05 | 3.363 | 0.416 | 8.09× | 0.499 | 4.035 |
| APC control | 100 | 70.054 | 1.359 | 51.53× | 0.107 | 5.524 |
| JI | 100 | 12.467 | 1.427 | 8.74× | 0.152 | 1.330 |
| Lyn 745 | 100 | 30.923 | 1.772 | 17.45× | 0.060 | 1.044 |
| Fyn | 100 | 152.015 | 2.609 | 58.26× | 0.012 | 0.711 |
| Fyn Lig | 100 | 5.250 | 5.503 | 0.95× | 2.183 | 2.083 |
| Gamma 2 (10× ligand) | 10 | 4.658 | 4.628 | 1.01× | 0.068 | 0.068 |
| Trimer (diagnostic) | 100 | 3.587 | 3.604 | 1.00× | 0.000050 | 0.000050 |

## Layout work and repeated execution

Median change in warm throughput across the main cases was −0.56%.
Seven of the 15 main payloads changed. Gamma 2, Fyn Lig and extended
Jak2 were already subject to the 64-step cap. EGFR completed the full
horizon in 24 steps. None of these workloads exhausted the derivative
budget. The fallback and interrupted-step tests exercise that limit.

| Network | T | MFK s before | MFK s after | Steps | Evaluations | Same ticket | Warm M/s before | Warm M/s after |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BCR | 0.1 | 0.654 | 0.201 | 64 | 434 | no | 38.962 | 38.877 |
| EGFR | 1 | 0.022 | 0.022 | 24 | 152 | yes | 35.702 | 35.220 |
| Gamma 2 | 10 | 0.828 | 0.854 | 64 | 452 | yes | 0.577 | 0.570 |
| Gamma 2 | 100 | 0.865 | 0.865 | 64 | 452 | yes | 0.738 | 0.737 |
| JI | 10 | 1.098 | 0.037 | 64 | 446 | yes | 2.021 | 2.131 |
| Lyn 745 | 10 | 3.077 | 0.082 | 64 | 452 | no | 1.773 | 1.855 |
| Fyn | 10 | 5.590 | 0.156 | 64 | 416 | no | 1.812 | 1.592 |
| Fyn Lig | 10 | 0.280 | 0.296 | 64 | 434 | yes | 10.692 | 10.684 |
| Jak2 extended | 0.05 | 0.441 | 0.457 | 64 | 440 | yes | 21.007 | 20.417 |
| Jak2 simplified | 0.05 | 3.034 | 0.044 | 64 | 428 | no | 21.784 | 21.348 |
| APC control | 100 | 68.740 | 0.076 | 64 | 428 | no | 10.092 | 10.005 |
| JI | 100 | 11.080 | 0.038 | 64 | 446 | yes | 1.590 | 1.585 |
| Lyn 745 | 100 | 29.222 | 0.077 | 64 | 452 | no | 1.481 | 1.472 |
| Fyn | 100 | 149.786 | 0.132 | 64 | 416 | no | 1.250 | 1.226 |
| Fyn Lig | 100 | 0.265 | 0.313 | 64 | 434 | yes | 4.808 | 4.817 |
| Gamma 2 (10× ligand) | 10 | 0.875 | 0.913 | 64 | 464 | yes | 0.707 | 0.705 |
| Trimer (diagnostic) | 100 | 0.751 | 0.740 | 64 | 434 | yes | 0.005040 | 0.005446 |

## Interpreting the timings

Single first-call measurements cannot resolve small differences reliably.
The primary comparison retains a DRAM recalibration on the original BCR
first call and one on the bounded Gamma 2 T=10 first call. A third
occurred on the last bounded JI T=100 warm call. The measured image
transitions to v27 and back to v28 took 68.79 and 69.77 s respectively,
outside the case timings. Switching images between short jobs can cost
much more than planning.

To check the two affected first calls, we ran another network first
on each image, then repeated the comparison with fresh layouts and
uploads. Neither repeat recalibrated on the target workload.

| Network | First s before | First s after | M/s before | M/s after |
|---|---:|---:|---:|---:|
| BCR | 2.014 | 1.509 | 2.197 | 2.934 |
| Gamma 2, T=10 | 4.545 | 4.555 | 0.0343 | 0.0342 |

BCR improved 1.34×, consistent with the 486 ms saved in the pilot.
Gamma 2 changed by 0.2%. Replacing just these two cases with the
repeats would give a 7.92× aggregate speedup. The headline uses the
complete first pass.

### Fyn short-run tradeoff

For Fyn at T=10 the planner changed the layout from 14 blocks ranked
by firing activity to 11 ranked by estimated interval exits. The
three-seed result showed a 12.1% drop in warm throughput. In a separate
check with seeds 9011–9026, median warm throughput fell **5.8%**, from
1.734 to 1.634 M/s, with no recalibrations on those warm calls. Median
time rose from 53.37 to 56.97 ms. Over these 16 seeds, total accepted
events divided by total warm time fell from 1.797 to 1.634 M/s. The
first-call saving of 5.37 s would cover roughly 1,500 further calls at
the difference in median times. This estimate assumes the median cost
difference persists. For workloads with many repeated calls, a useful
next experiment is to refine the layout from observed proposals and repairs.

The main pass covered 170 calls. The additional calibration controls
and Fyn check bring the total to 246 calls, 519,338,324 accepted events
including repeated seeds, and 841,052 species moment checks. All passed.

## What changed

The [DDR planner](../study/w7_partition.py) formerly limited diagonal
MFK to 64 accepted RK45 steps only above 2,048 species. Smaller stiff
models could require many thousands of integration steps. The limit
now applies at every size. A separate cap of 512 derivative evaluations
also bounds rejected trials within a step. Whichever comes first ends
the pilot. These are limits on numerical work. Per-step time still
depends on network size and the host.

Only accepted states contribute to the trapezoidal integrals. For a
prefix ending at t < T, scale the integrated firings and interval exits
by T/t. The estimate ranks candidate layouts and helps choose the
initial resident pages. It can miss late changes in activity. If no
step is accepted, integration fails or the chemistry exceeds the
second-order MFK approximation, use the existing topology fallback.
The W7 order limit and production horizon are unchanged. The pilot has
no stochastic samples. The separate [activity classifier](w7_activity.md)
can still use an independently seeded C pilot to choose the image.

The DDR cache key already hashes the planner source, so older layouts
automatically miss. On a hit, the stored planning duration describes
the originating cache miss. The ordinary MFK solver is unchanged.

## Board protocol

The [measurement driver](../study/w7_layout_board.py) ran the previous
planner from `d12d0a1` and the bounded planner on the same ZC706 via
10G. Each pass used its own empty cache, the same inputs, horizons,
16 trajectories and automatic image choice. The matching image was
loaded before each group. First calls had to miss the layout cache,
upload the model and start with cold device tables. The host also
checked the live image, bounds and stream offsets. EGFR and JI used
one 16-path exact stopping batch to select DDR. Other schedules were
fixed ensembles.

- **First** starts before the Session copies the parsed model and ends
  when the first call returns its moments. It includes classification,
  both pilots when needed, partitioning, upload, board execution, 10G
  transfer and host reduction. File parsing, image programming and the
  independent correctness replay are outside this interval.
- **Fresh** is a separate Session's first run on a cached layout with
  the model staged. It pays the classifier cost again. Its construction
  time is recorded separately. Both first and fresh use seed 8011.
- **Warm** is the median of three subsequent calls on that Session,
  with seeds 8011, 8101 and 8123. Median rates use the individual
  accepted production event counts divided by the respective wall
  times. Pilot work never contributes to the numerator.

The full network is always simulated to T. Reordering reactions can
change which event is selected by a random variate, so elapsed-time
speedup and throughput ratio can differ. Each board call is checked
against a fixed-point C replay using its own packed order. The runner
requires matching proposal and acceptance counts and matching means
and sample variances for every species. The offline comparison also
checks equal counts across both planners when payload tickets match.

## Reproduction

Use the [input preparation and C build commands](w7_activity.md#reproduction)
and the usual 10G environment. For a baseline, use the previous solver
at `d12d0a1` with the two study scripts `w7_layout_board.py` and
`w7_activity_board.py` from this change. The only solver difference
needed for the bounded pass is the new `study/w7_partition.py`. Choose
new output directories for a repeat. The group commands can switch an
idle board. The report and regression tests run offline.

```powershell
# Previous planner
python study/w7_layout_board.py stage3/build/layout_before 28
python study/w7_layout_board.py stage3/build/layout_before 27
# Bounded planner
python study/w7_layout_board.py stage3/build/layout_after 27
python study/w7_layout_board.py stage3/build/layout_after 28
# Run once per planner. Set $controls to "layout_control_after" for the bounded pass.
$controls = "layout_control_before"
python study/w7_layout_board.py stage3/build/$controls 28 fceri_trimer fceri_gamma2
python study/w7_layout_board.py stage3/build/$controls 27 egfr_net BCR
python study/w7_layout_board.py --extra-seeds stage3/build/$controls 28 fceri_fyn_archive

python study/w7_layout_board.py stage3/build/layout_before --report stage3/build/layout_after --controls stage3/build/layout_control_before stage3/build/layout_control_after
python -m pytest tests/test_w7_partition.py tests/test_w7_layout_board.py -q
```

Each comparison uses identical case order within a release. For the
additional controls in the recorded run, the two planners were run
back-to-back on each release before switching. The previous planner
was loaded from an isolated copy of the original module. This avoids
sharing any cached layouts or pin feedback between controls.

The [raw report](../study/results/w7_layout_board.json) contains each
timing, prefix endpoint and evaluation count, layout ticket, page sizes,
pins, image ID, seeds, counters and verification totals. See the
[network provenance](w7_holdout.md#inputs-and-interpretation) for the
modern Fyn Lig expansion, mixed units of Jak2 and the deterministic
origin of APC. Tenfold ligand and the trimer with unit initial pools
are diagnostics and are excluded from the main aggregate.
