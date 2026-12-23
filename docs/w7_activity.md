# Reaction activity and W7 image selection

On the ZC706 over 10G, the supervisor selected the faster previously
measured release in all **15 published-input and horizon combinations**
from ten large benchmark inputs. It also matched the previous winner
on the tenfold-ligand sensitivity case. The three changes from the
[population-only policy](w7_holdout.md) were Jak2 simplified, Jak2
extended and APC/β-catenin. All three moved from v27 to v28.

These are retrospective tests. The policy was developed against the
earlier results, including the choice of pilot length for APC. The new
runs measure automatic dispatch and its overhead. The faster-image
labels come from the earlier [mixed-network pairs](../study/results/w7_holdout.json),
[controls](../study/results/w7_classifier.json) and [Gamma 2 comparison](../study/results/w7_sparse_report.json).
They describe staged throughput. A faster image may lose on the first
call if programming or planning is required. Related FcεRI variants
and multiple horizons are correlated tests.

## How the supervisor chooses

Both images remain fully programmable. No input names, benchmark
measurements or model-specific logic enter the [classifier](../ssafpga/w7_activity.py).

1. Keep the [population score](w7_ddr_sparse.md#selection-and-compatibility).
   A score ≤ 8 picks v28. Below 512 reactions use the population rule alone.
2. For remaining v27 candidates, compute the total initial upper
   propensity under each policy, including fixed reactants. Each term is
   the stochastic rate times the product of binomial coefficients for
   the padded counts and reactant multiplicities. If the legacy total
   exceeds the sparse total by a factor greater than 1.26 (200/166.67 MHz
   with a 5% margin), choose v28. The ratios are 1.94 for Jak2 simplified
   and 1.46 for Jak2 extended. Both avoid the pilot.
3. If the combined rates of first-order reactions with empty reactants
   exceed the positive legacy total, run two bounded prefixes in the
   [C reference](../stage1/c/lane_b.c). This tests whether populations
   that become active later cause excessive rejections. Use 16 streams,
   seed 90210 and input order before DDR packing for both policies.
   The pilot discards its samples and leaves production streams untouched.
4. Compare estimated cost per acceptance, using four clocks per candidate,
   two per dependency update, 80 per repair barrier and 16 per population
   scan, divided by clock rate and accepted events. Prefer v28 if the
   legacy estimate exceeds the sparse estimate by more than 5%. These
   weights rank alternatives. They do not predict absolute runtime.

Each prefix stops at the horizon or a slot boundary after 524,288
acceptances, 2,097,152 proposals or 1,048,576 dependency updates.
The last repair can cross the update threshold. A five-second timeout
per process, an unavailable C binary or fewer than 256 acceptances
in either prefix retains the population decision. This one-sided test
cannot correct a population rule that incorrectly favored v28.
A short prefix can also miss late changes. On APC, 32,768 and 131,072
acceptances proved too short during development.

## Measurements

All throughputs count accepted production events per second. Each call
ran 16 trajectories with automatic image selection and the board as
the only device. EGFR and JI used a single 16-path stopping batch so
their schedules required DDR. The other cases used fixed ensembles.

- **First** includes constructing a Session from an already parsed model,
  classification, DDR layout planning on a cache miss, any image switch
  and upload, execution, transfer and moment reduction. **MFK** is the
  existing layout pilot included in that time. It is separate from image
  selection.
- **Fresh** times the first `Session.run` on a second Session with a
  cached layout and staged board. It includes a new classification,
  any C pilot, cache lookup, host work and 10G service. Session construction
  is recorded separately as `reopen_s`. **Class** is the measured part
  of Fresh spent on classification, including the C pilot.
- **Warm** is the median of three further calls reusing that decision.
  **Device** uses firmware execution time for the same three calls.
  Each median rate is computed from individual rates. First and Fresh
  use seed 8011. Warm uses 8011, 8101 and 8123.

### Classifier cost and staged throughput

Rates are millions of accepted events/s (M/s). Class is in milliseconds.

| Network | T | Reactions | W7 | Class ms | Fresh s | Fresh M/s | Warm M/s | Device M/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BCR | 0.1 | 24388 | 27 | 12.65 | 0.3158 | 14.018 | 39.937 | 51.148 |
| EGFR | 1 | 3749 | 27 | 1.96 | 0.1475 | 22.430 | 36.232 | 48.237 |
| Gamma 2 | 10 | 58276 | 28 | 19.83 | 0.7005 | 0.223 | 0.567 | 0.680 |
| Gamma 2 | 100 | 58276 | 28 | 18.91 | 15.5541 | 0.340 | 0.738 | 0.743 |
| Gamma 2 (10x ligand) | 10 | 58276 | 28 | 17.95 | 0.6954 | 0.455 | 0.707 | 0.790 |
| Trimer (diagnostic) | 100 | 49948 | 28 | 14.95 | 0.4676 | 0.000385 | 0.005049 | 0.173 |
| JI | 10 | 3680 | 28 | 1.82 | 0.1163 | 0.808 | 2.091 | 5.799 |
| Lyn 745 | 10 | 8620 | 28 | 2.97 | 0.1668 | 0.557 | 1.709 | 3.168 |
| Fyn | 10 | 15256 | 28 | 6.26 | 0.1544 | 0.596 | 1.842 | 3.748 |
| Fyn Lig | 10 | 32920 | 28 | 10.09 | 0.4080 | 2.583 | 10.927 | 17.757 |
| Jak2 extended | 0.05 | 41233 | 28 | 24.86 | 0.4676 | 5.514 | 20.702 | 30.116 |
| Jak2 simplified | 0.05 | 5033 | 28 | 3.02 | 0.1390 | 12.072 | 20.999 | 29.559 |
| APC control | 100 | 5797 | 28 | 262.02 | 1.0816 | 6.938 | 10.082 | 10.442 |
| JI | 100 | 3680 | 28 | 1.14 | 1.2583 | 1.508 | 1.589 | 1.627 |
| Lyn 745 | 100 | 8620 | 28 | 3.35 | 1.3509 | 1.377 | 1.482 | 1.510 |
| Fyn | 100 | 15256 | 28 | 6.56 | 1.6146 | 1.140 | 1.251 | 1.274 |
| Fyn Lig | 100 | 32920 | 28 | 10.19 | 2.6573 | 4.313 | 4.812 | 4.897 |

Only APC ran the C pilot. It took **235.7 ms** on the first call and
**259.0 ms** in the fresh session, 24% of that 1.082 s call. The two
prefixes each accepted 524,288 events. Legacy needed 1,899,883 proposals
and sparse needed 737,632. Sparse had more dependency updates (63,813
versus 23,557) but lower estimated cost (44.3 versus 73.8 ns/event).
The warm supervisor call took 0.744 s. The classifier accounts for
only part of the difference between fresh and warm timings.

### First invocation including layout and switching

| Network | T | First s | Of which MFK s | First M/s |
|---|---:|---:|---:|---:|
| BCR | 0.1 | 3.115 | 0.606 | 1.421 |
| EGFR | 1 | 0.434 | 0.023 | 7.617 |
| Gamma 2 | 10 | 89.190 | 0.806 | 0.001748 |
| Gamma 2 | 100 | 12.202 | 0.882 | 0.433 |
| Gamma 2 (10x ligand) | 10 | 1.261 | 0.000 | 0.251 |
| Trimer (diagnostic) | 100 | 3.890 | 0.720 | 0.000046 |
| JI | 10 | 1.493 | 1.133 | 0.063 |
| Lyn 745 | 10 | 3.389 | 2.915 | 0.027 |
| Fyn | 10 | 6.541 | 5.659 | 0.014 |
| Fyn Lig | 10 | 2.096 | 0.321 | 0.503 |
| Jak2 extended | 0.05 | 2.914 | 0.398 | 0.885 |
| Jak2 simplified | 0.05 | 3.349 | 2.995 | 0.501 |
| APC control | 100 | 69.819 | 68.508 | 0.107 |
| JI | 100 | 13.107 | 11.716 | 0.145 |
| Lyn 745 | 100 | 31.986 | 30.234 | 0.058 |
| Fyn | 100 | 158.726 | 156.454 | 0.012 |
| Fyn Lig | 100 | 5.371 | 0.336 | 2.134 |

The board started on v27 and switched once, for Gamma 2 at T=10.
The 89.190 s first call includes that reload. Recalibrations occurred
on the first BCR and Gamma 2 T=10 calls and the fresh Gamma 2 T=100
call. The latter took 15.554 s, including 7.157 s of device execution.
All observations are retained. The tenfold-ligand repeat reused a
cached layout. Every other first call missed the host layout cache.

The layout pilot took 156.45 of 158.73 s for Fyn at T=100 and 68.51
of 69.82 s for APC. For one-off jobs on these inputs, bounding layout
work is a larger opportunity than shortening the activity pilot.
The [follow-up experiment](w7_layout.md) measures a bounded layout
pilot against a new run of this baseline with matching image and cache states.

## Verification and scope

The [runner](../study/w7_activity_board.py) checked the selected release
against the live image ID, bounds, programming status, DDR path and 10G
transport on all 85 calls (218,497,409 accepted events, including repeated seeds).
All 45 warm runs with matching three-seed archives from the holdout and
control studies reproduced their chosen release's proposal and acceptance
counts. The previous staged timings used different host paths and
residency decisions, so comparing those rates directly with these
supervisor timings would confound the cost of selection. First, Fresh and Warm with the same seed
returned identical accepted and proposed counts. Outside the timings,
the fixed-point C reference verified both counts and every species'
mean and sample variance. The first four cases used NumPy with absolute
and relative tolerances of 1e-12. In the sensitivity run a variance
differed by 1.3 × 10⁻¹¹ due to reduction order. That case was repeated.
From there on the checks required exact equality using the supervisor's
merge order plus a NumPy check with 1e-8 absolute and 1e-12 relative
tolerance. The [recorded measurements](../study/results/w7_activity.json)
retain the individual calls, timing breakdown and both pilot profiles.

The [Catalyst inputs](w7_ddr_ext.md) and [seven additional inputs](w7_holdout.md#inputs-and-interpretation)
are unchanged. The modern Fyn Lig expansion differs in size from the
publication. The Jak2 inputs use the source files' numeric ligand values
despite mixed units, and APC originated as a deterministic model.
These are computational benchmarks. The runs do not validate a biological
interpretation. Tenfold ligand is a sensitivity check. Trimer initializes
four pools to one and produced only 180 events at seed 8011. It has
no prior paired comparison and is excluded from the selection score.

## Reproduction

Follow the [input setup](w7_holdout.md#reproduction) for BioNetGen and Perl.
Use the normal 10G environment with v27 idle and both bundles installed.
`--run` can reprogram the board. Use a new `--folder` on both study
commands to start with an empty layout cache. The report reads that
cache and the per-case JSON files and does not contact the board.

```powershell
python stage0/fetch_third_party.py
python study/w7_holdout_inputs.py --perl "C:\Program Files\Git\usr\bin\perl.exe"
python study/w7_holdout_inputs.py --perl "C:\Program Files\Git\usr\bin\perl.exe" fceri_trimer
python -c "from ssafpga import build_c; build_c(lane_b=True)"
python study/w7_activity_board.py --run
python study/w7_activity_board.py
python -m pytest tests/test_w7_activity.py -q
```
