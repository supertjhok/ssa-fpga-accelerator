# Adaptive W7 partition refinement on the ZC706

The largest improvements were in repeated short FcεRI runs. At T=10
median warm throughput rose 33.9% for Lyn 745, 26.9% for Fyn and 13.9%
for Gamma 2. **All three gains came from pinning different blocks.**
A change to the partition boundaries improved Gamma 2 at T=100 by
1.6% warm and 0.8% across six calls. The second repartition, Fyn Lig
at T=100, recovered the same boundaries as the original layout.

Across the 15 primary cases, each arm completed 260,388,528 accepted
events. Total wall time went from 115.395 to 114.479 s (2.256 to
2.275 M/s). The measured **0.8%** difference is too small to establish
a general speedup. The three single-block controls alone account for
0.38 s of the 0.92 s difference, even though the optimization bypasses
them. Excluding those controls leaves a 0.5% gain. The median warm
rate change across the 15 cases was +0.34%.

## Running a reusable session

```python
from ssafpga import Model, Preferences, Session

model = Model.load("third_party/catalyst_models/fceri_gamma2.net")
prefs = Preferences(n=16, devices=("board",), accuracy=0., board_runs=6)
with Session(model, 10., prefs) as session:
    for seed in (8011, 8101, 8123, 9011, 9012, 9013):
        result = session.run(seed)
        print(result.chunks[0]["w7"].get("refinement"))
```

Set `board_runs` to the expected number of calls on that image. The
default of one keeps the [bounded MFK layout](w7_layout.md) and ordinary
proposal-based pin selection. Values of two or more also enable one
online decision for multi-block DDR work in a reusable Session on v27 or
v28. Single-use calls, rate-patched programs and earlier images bypass
the new policy. A new Session starts from the base layout. Rate edits
keep the existing reaction order. Offline planning does not launch any
streams.

## What the counters drive

The [controller](../ssafpga/w7_refine.py) uses the existing programmable
images. Hardware returns a proposal histogram by block, exposed cold
selector cycles and launch-wide repair counters. It cannot identify
repair costs for individual reactions. A miss here means the proposal
needed an off-chip descriptor. It does not indicate rejection of an event.

1. **Survey.** Count proposals during the first production call. Keep
   the initially resident pages intact. Above 20,480 reactions the planner
   may split other pages into tiles of up to 1,024 reactions. This yields
   finer counters without a separate pilot trajectory. The 128-block limit
   still applies. The survey skips splitting unless the remaining expected
   firings at 0.11 µs per miss could cover 2.5 µs per reaction of upload
   cost. Those priors are estimates. A topology-only plan stays coarse.
2. **Decide.** On the next dispatch, compare keeping the survey layout,
   pinning the five busiest available blocks, and changing boundaries.
   Dynamic programming finds up to five disjoint contiguous intervals
   maximizing observed proposal coverage with at most 4,096 reactions
   each. Cold gaps are packed separately. The algorithm preserves all
   reaction descriptors and their order, rates, random streams and T.
3. **Charge for changes.** Price each avoided miss using observed cold
   stall seconds per miss times remaining calls. Discount by dividing
   by `1 + repair / (repair + cold)`, using FPGA repair launch and drain
   cycles. Charge the larger of measured load time and 1.25 µs per
   reaction for a pin change. For new boundaries also charge the larger
   of the upload measurement and 2.5 µs per reaction. These are heuristic
   scores relative to the observed survey pins. The baseline can already
   improve those pins on its own.
4. **Reuse.** Keep the private layout and pins for the session after a
   change. The DDR ticket changes only if the payload changes. A mixed
   pin map within the survey suppresses the decision. A coarse unchanged
   plan can continue ordinary residency learning. The refined payload
   never replaces the cached base layout.

## End-to-end measurements

The [runner](../study/w7_refine_board.py) used the real ZC706 over 10G.
Each comparison starts with separate empty host caches, matching FPGA
images already loaded and 16 trajectories per call. The baseline uses
the policy from `1033314` with `board_runs=1`. Both arms run six times
in one Session, with `board_runs=6` in the adaptive arm. Seeds were
8011, 8101, 8123, 9011, 9012 and 9013. EGFR and JI used one exact
16-stream stopping batch per call to request DDR. BCR and EGFR used
v27 and the rest used v28.

Each time includes Session construction from a parsed model and all six
`Session.run` calls. It covers classification, the optional C activity pilot,
MFK, initial partitioning, counter processing, refinement, every upload,
board execution, 10G transfer and host moment reduction. Initial file
parsing, image switching and separate C verification are excluded.
Throughput is total accepted production events divided by this time in
millions per second. The last two rows are diagnostics outside the
aggregate.

| Network | T | Decision | Base s | Adaptive s | Base M/s | Adaptive M/s | Rate change |
|---|---:|---:|---:|---:|---:|---:|---:|
| BCR | 0.1 | keep | 2.174 | 2.114 | 12.215 | 12.566 | 2.9% |
| EGFR | 1 | single | 1.000 | 0.807 | 19.845 | 24.614 | 24.0% |
| Gamma 2 | 10 | pin | 5.758 | 5.611 | 0.167 | 0.171 | 2.6% |
| Gamma 2 | 100 | repartition | 48.598 | 48.205 | 0.657 | 0.663 | 0.8% |
| JI | 10 | single | 0.561 | 0.498 | 0.983 | 1.109 | 12.8% |
| Lyn 745 | 10 | pin | 0.821 | 0.773 | 0.678 | 0.721 | 6.3% |
| Fyn | 10 | pin | 1.344 | 1.354 | 0.417 | 0.413 | -0.7% |
| Fyn Lig | 10 | keep | 2.561 | 2.556 | 2.468 | 2.473 | 0.2% |
| Jak2 extended | 0.05 | keep | 3.477 | 3.450 | 4.451 | 4.487 | 0.8% |
| Jak2 simplified | 0.05 | keep | 0.751 | 0.773 | 13.417 | 13.021 | -3.0% |
| APC control | 100 | keep | 5.016 | 5.044 | 8.981 | 8.931 | -0.6% |
| JI | 100 | single | 7.507 | 7.382 | 1.509 | 1.534 | 1.7% |
| Lyn 745 | 100 | keep | 8.153 | 8.175 | 1.381 | 1.378 | -0.3% |
| Fyn | 100 | pin | 10.167 | 10.174 | 1.093 | 1.092 | -0.1% |
| Fyn Lig | 100 | repartition | 17.505 | 17.564 | 3.930 | 3.917 | -0.3% |
| Gamma 2 (10× ligand) | 10 | pin | 6.804 | 6.802 | 0.286 | 0.286 | 0.0% |
| Trimer | 100 | keep | 3.573 | 3.788 | 0.000288 | 0.000271 | -5.7% |

## Warm measurements

Warm throughput is the median of calls 3–6. Misses are summed over
those four calls. Block counts show the original layout, survey layout
and final layout. `keep` retains the survey layout. `pin` changes
residency without changing the survey boundaries. `single` is the
single-block bypass.

| Network | T | Blocks | Base M/s | Adaptive M/s | Rate change | Base misses | Adaptive misses |
|---|---:|---:|---:|---:|---:|---:|---:|
| BCR | 0.1 | 12 → 23 → 23 | 38.282 | 40.072 | 4.7% | 0 | 0 |
| EGFR | 1 | 1 → 1 → 1 | 34.159 | 34.084 | -0.2% | 0 | 0 |
| Gamma 2 | 10 | 15 → 15 → 15 | 0.564 | 0.643 | 13.9% | 3126680 | 1308344 |
| Gamma 2 | 100 | 15 → 45 → 16 | 0.735 | 0.747 | 1.6% | 50837430 | 45298831 |
| JI | 10 | 1 → 1 → 1 | 2.472 | 2.508 | 1.4% | 0 | 0 |
| Lyn 745 | 10 | 5 → 5 → 5 | 1.910 | 2.557 | 33.9% | 148816 | 45 |
| Fyn | 10 | 11 → 11 → 11 | 1.614 | 2.048 | 26.9% | 281430 | 339 |
| Fyn Lig | 10 | 9 → 21 → 21 | 10.065 | 9.733 | -3.3% | 228976 | 228976 |
| Jak2 extended | 0.05 | 11 → 29 → 29 | 20.514 | 20.660 | 0.7% | 0 | 0 |
| Jak2 simplified | 0.05 | 2 → 2 → 2 | 21.685 | 21.618 | -0.3% | 0 | 0 |
| APC control | 100 | 4 → 4 → 4 | 10.100 | 10.077 | -0.2% | 0 | 0 |
| JI | 100 | 1 → 1 → 1 | 1.576 | 1.578 | 0.1% | 0 | 0 |
| Lyn 745 | 100 | 5 → 5 → 5 | 1.473 | 1.468 | -0.3% | 0 | 0 |
| Fyn | 100 | 11 → 11 → 11 | 1.230 | 1.234 | 0.3% | 294895 | 294895 |
| Fyn Lig | 100 | 9 → 21 → 9 | 4.752 | 4.753 | 0.0% | 1944267 | 1944267 |
| Gamma 2 (10× ligand) | 10 | 15 → 15 → 15 | 0.704 | 0.705 | 0.2% | 1982421 | 1982421 |
| Trimer | 100 | 13 → 13 → 13 | 0.004424 | 0.004283 | -3.2% | 0 | 0 |

Warm misses fell 13.7%, from 56,862,494 to 49,075,697. Reduced descriptor
traffic leaves the repair pipeline and fixed service costs in place.
For long Gamma 2, the new 16-block layout cut warm misses by 10.9%.
It cost 202 ms to upload on call two. On long Fyn Lig the 111 ms upload
returned to the same nine blocks and gave no warm advantage. The two
uploads cost 314 ms in total. Host refinement decisions and page setup
took another 53 ms across the 15 cases. The short Fyn warm gain did
not offset the measured startup difference within six calls.

## Checks and limitations

Each arm ran the full stochastic network. All 204 reported board calls
matched the fixed-point C replay for proposal and acceptance counts
and all 702,360 checked species moments. The paired arms also matched
each other's event, candidate and dependency update totals per seed.
There were no DRAM recalibrations in these timed calls. One paired
six-call series per case limits precision, particularly for subsecond
runs. Related inputs and horizons are correlated.

The [raw report](../study/results/w7_refine_board.json) retains six
preliminary comparisons separately. An initial fine survey lost 5.3%
warm on the high-ligand sensitivity case. Adding the survey cost check
kept coarse pages there and the repeated difference was +0.2%. We
repeated all three inputs affected by this check, plus Lyn 745 and Fyn
at T=10 and JI at T=100 to control for startup and payload reuse.
The results include this policy tuning. They are not independent
validation on unseen networks. See the [model provenance and limitations](w7_holdout.md#inputs-and-interpretation)
for the modern Fyn Lig expansion, Jak2 mixed units and deterministic APC
source.

## Reproduce

Use the [same inputs and C build](w7_activity.md#reproduction), an idle
v28 image, both verified bundles and an empty output root. The release
argument permits reprogramming. The last command is offline. The
original campaign used separate release groups and a BCR warm-up
after switching images. Keep cases with identical packed payloads apart
to force a fresh model upload.

```powershell
python study/w7_refine_board.py 28 fceri_trimer fceri_lyn_745 fceri_ji_long fceri_gamma2 ligand10 fceri_fyn_archive
python study/w7_refine_board.py 28 fceri_ji gen_Barua2009 fceri_lyn_745_long fceri_fyn_archive_long fceri_fyn_lig_long fceri_gamma2_long
python study/w7_refine_board.py 28 fceri_fyn_lig gen_JakSimple gen_Barua2013
python study/w7_refine_board.py 27 egfr_net BCR
python study/w7_refine_board.py
```

For repeats, supply a separate `--root` to the board command and pass
it as `--repeats` to the offline command. The earlier pairs are retained
under `preliminary`. The planner and offline record tests are in
[tests/test_w7_refine.py](../tests/test_w7_refine.py).
