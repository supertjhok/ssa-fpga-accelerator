# Choosing W7 thinning intervals from measured work

The new Python selector runs on the existing [v34 server](w7_envelope.md)
and v33 FPGA bitstream. It uses one interval for EGFR, FcεRI Gamma 2,
Lu and Jia on this panel. On ST it starts with one interval, tries 16,
then settles on 32. Subsequent ensembles with matching history start at
32. There are no model names or reaction identities in the decision rule.

[Raw timings and counters](../study/results/w7_interval_board.json) ·
[Runner](../study/w7_interval_board.py) ·
[Selection code](../ssafpga/w7_intervals.py) ·
[Model definitions and sources](w7_volume.md)

## Measurements on the ZC706 over 10G

Each cell gives **seconds / million accepted events per second**. First
use includes all learning and counter writes. Repeat use starts with
saved counters from independent groups and includes reading the history.
The original v34 rule is rerun on the same board.

| Model | Original v34 | First use | Repeat use |
|---|---:|---:|---:|
| EGFR | 0.649 / 25.89 | 0.622 / 27.00 | 0.623 / 26.99 |
| FcεRI Gamma 2 | 1.873 / 0.476 | 1.830 / 0.487 | 1.840 / 0.484 |
| ST | 3.189 / 7.82 | 3.085 / 8.09 | 2.850 / 8.76 |
| Lu | 0.610 / 3.38 | 0.624 / 3.30 | 0.619 / 3.33 |
| Jia | 0.663 / 0.100 | 0.802 / 0.083 | 0.571 / 0.117 |
| Three signalling networks combined | 5.711 / 7.47 | 5.538 / 7.70 | 5.313 / 8.03 |

**ST accounts for most of the improvement.** Its proposal count fell
from 161.92 million to 146.48 million on first use and 130.72 million
with history. The latter reduced device time from 3.089 to 2.550 s.
Setup rose from 27 to 113 ms. The net result was 10.6% less end-to-end
time and 12.0% higher throughput. The two repeat-use timings were
2.844 and 2.856 s. A separate fixed-count check took 2.952 s with 16
intervals and 2.840 s with 32. The fixed 32-interval run reproduced
the repeat-use population digest.

**EGFR trades some device work for less setup.** The original rule
switched to two intervals after one group. Keeping one interval raised
device time from 483 to 528 ms but reduced setup from 64 to 14 ms.
Only about 5 ms of the observed wall-time improvement comes from the
sum of these two timers.

**FcεRI, Lu and Jia used the same interval sequence and returned the
same populations under all three policies.** Their time differences do
not demonstrate an interval-selection gain. In particular, the two Jia
first-use measurements were 0.587 and 1.016 s even though both spent
about 12 ms on device and 57 ms in setup. This variation occurred mostly
outside those timers, across 256 submissions. Summed over all five models,
the respective times were 6.984, 6.964 and 6.503 s.

## Algorithm

1. On a history miss, start with one full-horizon thinning group. This
   group contributes its trajectories to the requested ensemble.
2. Estimate avoidable proposals using the smaller of observed rejections
   and the largest class-specific envelope excess times the proposal
   count. For multiplier f, excess is 1 − mean(f)/max(f).
3. Predict proposal savings at 18 ns per avoided proposal, scaling by
   1 − 1/n for n intervals. Charge 90 ns per observed setup beat for
   losing the reusable prefix. Each boundary also costs an estimated
   40 µs plus 160 µs per class, 0.8 µs per reaction and 1 µs per species.
   Keep one interval unless the predicted net saving exceeds 8% of
   proposal cost.
4. After a split, replace the prediction with observed proposal counts
   and setup traffic. For groups with at least 1,000 accepted events in
   both samples, normalize proposals to the initial group's accepted
   work. Each additional boundary costs 85 ns per observed setup beat
   plus 160 µs per class. If savings are below 8%, return to one interval.
   Otherwise try twice the count once, if it fits. Keep the higher count
   only if its estimated cost is at least 1% lower. No group is rerun or
   dropped based on its result.
5. Store at most three counter records per configuration. Reconstruct
   the decision from those counters on the next ensemble. A partial
   history resumes the remaining comparisons. The coefficients are
   estimates for this host and board. A single unusual group can still
   affect the choice. The rule explores a bounded subset of the counts
   and does not establish a global optimum.

The allowed counts are powers of two from 1 to 32, subject to clock
resolution, numerical range and the 49,152-word mailbox. At full
network capacity with three varying classes, 32 intervals do not fit.
The acceptance law is still evaluated at each proposal. Smaller
intervals tighten its envelope and reset population bounds. Different
schedules consume different random streams and may yield different
trajectories. The numerical assumptions and limitations in the
[v34 report](w7_envelope.md) still apply.

## API and reproducibility

```python
from ssafpga import ddr, w7_envelope

plan = w7_envelope.compile_model(model, T)
ddr.upload(link, plan.program)
for seed in (8011, 8101, 8123, 9011):
    row, populations = plan.run(link, seed=seed, slots=16)
    print(row["selection"], row["intervals"], row["next_intervals"])
    plan.verify(row, populations)  # optional, outside timing
```

The default history directory is `.ssa_cache/ddr/intervals`, or
`intervals` under `SSA_MODEL_CACHE`. A record is keyed by the compiled
program, rate tables and assignments, time format, bound policy, server,
pinned pages, volume laws and slot count. It contains only a key and
work counters. Missing, invalid or unwritable history does not prevent
execution. Use independent seeds or reserve 32 × slots disjoint stream
indices per call when reusing a seed.

- `history=False` starts fresh for each compiled ensemble and disables
  disk updates. `SSA_MODEL_CACHE=off` disables the default store.
- `history=path` uses a separate directory.
- `selector="v34"` retains the original first-group rule.
- `steps=16` or another supported count forces a fixed schedule. Use
  this for replay independent of prior work, together with fixed seeds.

## Experimental design

The three signalling experiments use the previously documented volume
perturbations on published networks. Lu and Jia use published growth
laws before discrete cell-cycle events. Each timing pass uses 96
trajectories per signalling model and 4,096 per growth model. The
second pass reverses model and policy order, repeating the same seeds.
Time averages use two observations. Throughput divides summed accepted
events by summed time. The timer includes uncached compilation, layout,
model upload, interval selection, table generation, 10G transport,
execution, readback and reduction. Parsing, image changes and reference
replay are outside it.

For the repeat-use comparison the runner creates an isolated history
with three groups of 16 on separate seeds per case and pass. These
jobs are timed separately in `training`. For ST they took 1.628 and
1.644 s including compilation and upload. This is a measurement of
prior work, not a required extra warm-up. For a single new workload use
the first-use column. A normal first ensemble collects the history
during production.

All 30 timed series and both fixed-count checks passed fixed-point C
replay for 51,072 trajectories including repeats. The two passes made
identical choices and reproduced final population digests. There were
no UDP retries or DRAM recalibrations in those series. The six endpoint
means under both new modes were within 1.27 standard errors of the
[continuous references](w7_boundary.md). This checks selected means.
It cannot rule out smaller bias or establish distributional equivalence.

With the v34 server live, the current C mirror built and an empty
results directory, run these commands from the repository root.

```powershell
python study/w7_interval_board.py --run sweep
python study/w7_interval_board.py --run forward
python study/w7_interval_board.py --run reverse
python study/w7_interval_board.py
```
