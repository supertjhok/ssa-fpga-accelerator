# W7 image selection on additional published networks

The [classifier at 0a41142](https://github.com/supertjhok/ssa-fpga-accelerator/commit/0a41142dc5778300b4fb3a6a880a948cc93398ba)
was held fixed. Its [score](w7_ddr_sparse.md#selection-and-compatibility)
is the median positive count among mutable reactants multiplied by their
initial occupied fraction. Scores up to eight favor sparse v28. The
previous rule used the mean over all species, with the same cutoff.

## Results on the ZC706 over 10G

**v28 delivered the highest staged throughput in all 11 cases**, including
each of the 33 paired seeds. The classifier picked it for eight cases.
The old mean would have selected it for four. JI and Lyn 745 account
for all four improvements. A policy always choosing v28 would win on
this set, but [earlier BCR and EGFR runs](w7_ddr_sparse.md#mixed-populations-on-the-zc706-over-10g)
favored v27. The cases share networks and initial conditions, so these
fractions are descriptive and cannot estimate general accuracy.

All rates below are **millions of accepted events per second**.
The two time columns give staged host milliseconds per 16 trajectories.
Gain is the ratio of v28 to v27 median host throughput. The automatic
policy picked legacy bounds on v27 and sparse bounds on v28.

| Network | T | Auto | v27 host | v28 host | Gain | v27 device | v28 device | v27 ms | v28 ms |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| JI | 10 | v28 | 1.664 | 4.052 | 2.43x | 1.886 | 5.799 | 56.9 | 22.6 |
| Lyn 745 | 10 | v28 | 1.325 | 3.365 | 2.54x | 1.521 | 4.843 | 70.0 | 27.5 |
| Fyn | 10 | v28 | 1.086 | 2.738 | 2.52x | 1.321 | 5.094 | 85.0 | 33.7 |
| Fyn Lig (modern) | 10 | v28 | 2.141 | 14.564 | 6.80x | 2.259 | 18.996 | 492.8 | 72.3 |
| JI | 100 | v28 | 0.902 | 1.618 | 1.79x | 0.905 | 1.627 | 2,080.1 | 1,172.6 |
| Lyn 745 | 100 | v28 | 0.481 | 1.497 | 3.11x | 0.483 | 1.510 | 3,911.5 | 1,242.3 |
| Fyn | 100 | v28 | 0.246 | 1.263 | 5.13x | 0.246 | 1.274 | 7,623.7 | 1,469.3 |
| Fyn Lig (modern) | 100 | v28 | 0.253 | 3.734 | 14.73x | 0.254 | 3.768 | 45,265.5 | 3,069.6 |
| Jak2 extended | 0.05 | v27 | 19.779 | 23.527 | 1.19x | 23.284 | 30.116 | 130.3 | 109.7 |
| Jak2 simplified | 0.05 | v27 | 17.962 | 26.771 | 1.49x | 19.557 | 29.559 | 93.6 | 62.7 |
| APC control | 100 | v27 | 1.457 | 10.328 | 7.09x | 1.459 | 10.442 | 5,144.2 | 726.4 |

The [recorded results](../study/results/w7_holdout.json) include all 11
verified automatic dispatches and 66 paired-run samples. Actual dispatch
matched the plan in every case. Both releases matched their C references
for all 1,305,696 final counts. Every recorded trial used warm tables
and reported zero retries and no recalibration. The board rejected a
launch during the first v27 Fyn T=100 series because its model was no
longer staged. The cause was not established. The entire three-seed
series was repeated after reloading. Only the complete rerun is included.
The host regression suite overlapped part of the first v27 pass.

## Inputs and interpretation

The [NFsim supplementary information, Table 2](https://emonet.biology.yale.edu/assets/papers/past/2011_nature_methods_supp.pdf#page=10)
lists several FcεRI models with distinct reaction graphs. These are
related tests of transfer within a model family. None is the Gamma 2
network used during classifier development. In all four, ligand starts
at 6,000, Lyn at 28, and Syk and receptor at 400 each. Fyn, when present,
also starts at 400. These are the counts from the pinned
[BioNetGen files](https://github.com/RuleWorld/bionetgen/tree/391732d6a2195b7b8a3ae2a343dae6eb4e639ef4/bng2/Models2/FceriModels).
No count, rate or network size was tuned for the board.

| Network | Species | Reactions | Mean | Score | Old → current |
|---|---:|---:|---:|---:|---|
| FcεRI JI | 354 | 3,680 | 19.29 | 4.52 | v27 → v28 |
| FcεRI Lyn 745 | 745 | 8,620 | 9.17 | 2.15 | v27 → v28 |
| FcεRI Fyn | 1,281 | 15,256 | 5.64 | 1.56 | v28 → v28 |
| FcεRI Fyn Lig, modern expansion | 2,506 | 32,920 | 2.88 | 0.80 | v28 → v28 |
| Jak2 simplified | 471 | 5,033 | 138.20 | 143.95 | v27 → v27 |
| Jak2 extended | 2,562 | 41,233 | 148.51 | 61.67 | v27 → v27 |
| APC/β-catenin control | 796 | 5,797 | 176.28 | 239.54 | v27 → v27 |

- JI and Lyn 745 were expanded with BioNetGen 2.9.7. Fyn used the
  archived `.net` file because a fresh expansion yielded 15,328 reactions.
  These three inputs match the published dimensions. The **Fyn Lig**
  result is separate. Expanding the archived rules with 2.9.7 gave
  different dimensions from the published 2,562 species and 32,776
  reactions. The trimer file was excluded because it actually initializes
  all four pools to one despite declaring larger parameters.
- The [Barua et al. Jak2 models](https://doi.org/10.1371/journal.pcbi.1000364)
  use [RuleHub files S005 and S006](https://github.com/RuleWorld/RuleHub/tree/c9860e94da93a3577e1b076f34e72a58616846dd/Published/Barua2009).
  These files mix ligand concentration (10 nM) with intracellular counts
  (2,000 to 315,400). W7 uses their integer values as discrete
  populations. Treat these as **numerical workload tests**. The runs
  cannot establish physical copy-number statistics for the ligand.
  A constant one-unit source appears in the species count and is
  excluded by the classifier. The reaction counts match the paper.
  The legacy observable received the required `Molecules` type for
  modern BioNetGen. Observables do not enter the W7 calculation.
- The [APC truncation study](https://doi.org/10.1371/journal.pcbi.1003217)
  supplied [the β-catenin model](https://github.com/RuleWorld/RuleHub/blob/c9860e94da93a3577e1b076f34e72a58616846dd/Published/Barua2013/1003217.s007.txt.bngl).
  Only the constant source starts at one. The six occupied mutable
  reactants start at 3,154 to 31,540. This is a dense control.
  Both Barua studies supplied deterministic models. The runs benchmark
  their mass-action networks under W7, with benchmark horizons chosen
  here, without reproducing their experimental protocols.

## Measurement

The ZC706 used the verified programmable v27 (55C70101, 200 MHz)
and v28 (55C80101, 166.67 MHz) bundles. All simulation traffic used
the 10G mailbox. Automatic dispatch used board-only sessions with
`board_image="auto"`. JI fits the five-lane array, so a 16-stream
exact stopping schedule exercised the DDR choice. All other inputs
exceeded array capacity and used fixed 16-trajectory ensembles.
The planner had to leave the board untouched. Dispatch checked the
live image, launch policy, programming flag, accepted count and all
species means and sample variances against the policy-specific C reference.

Paired measurements forced legacy bounds on v27 and sparse bounds on v28.
Each used the same pinned blocks, one untimed warm-up (seed 8000)
and three 16-stream calls (8011, 8101, 8123). Every timed call was
checked against C for counters, per-block selections and the full
terminal population matrix. Changing the bounds changes random draw
consumption, so event counts can differ across images.

Throughput is the median of the three accepted counts divided by their
respective times. Host timing covers the staged `ddr.run` call, including
10G submission and final population readback. Device timing uses board
counters. Both exclude compilation, switching, model staging and C checks.
A reload can dominate a one-off run. The images were measured in separate
blocks, with v28 first. Three seeds give limited precision for small gaps.

## What the initial counts miss

In the two Jak2 networks, a constant source `I` stays at one.
The classifier excludes it because no reaction changes it. Its value
still enters three propensities. The legacy upper bound of two doubles
the contribution of each of those channels relative to using the exact
source count. At the initial ligand upper bound of 11, the excess rate
is 10 + 100,000 × 10 + 100,000 × 11 = 2,100,010 per model time unit.
For β-catenin the corresponding excess is only four.

| Input | Initial total rate | Legacy upper total | Sparse upper total | Legacy with fixed species exact |
|---|---:|---:|---:|---:|
| Jak2 simplified | 2,108,634 | 4,331,455 | 2,231,445 | 2,231,445 |
| Jak2 extended | 4,000,988 | 6,621,203 | 4,521,193 | 4,521,193 |
| APC/β-catenin | 3,260 | 3,948 | 3,944 | 3,944 |

The final column is an offline calculation using compiled fixed-point
propensities. No experimental image was used. The same calculation gives
identical initial sparse and legacy totals for every FcεRI input because
the rare complexes start empty. That family benefits as small populations
appear during simulation. Measuring only the initial total rates would
miss this behavior.

The fixed-point C replay of seed 8011 identifies which channels were
proposed. The board verifies proposals per block and the total. The
channel-level breakdown below comes from the replay.

| Model and channel group | v27 group / all proposals | v28 group / all proposals |
|---|---:|---:|
| Jak2 simplified, fixed reactant | 4,978,780 / 5,084,451 | 2,538,047 / 2,643,451 |
| Jak2 extended, fixed reactant | 5,079,996 / 6,461,686 | 2,473,197 / 3,832,492 |
| APC/β-catenin, initially empty first-order channels with rate 1,000 | 304,874,496 / 324,294,556 | 56,396 / 12,893,705 |

In the APC case, 624 channels that start with no reactant account for
94% of v27 proposals. Once rare intermediates form, the legacy one-copy
pad can keep a high upper rate after they vanish. Sparse bounds rescan
on disappearance. Here, median proposals per accepted event fell from
43.78 to 1.72. This is a different failure mode from the Jak2 cases.

The [follow-up board run](w7_activity.md) measures the cost of checking
initial padding and running a separate pilot for dormant channels.
The paired measurements above predate that change.

## Reproduction

[Input preparation](../study/w7_holdout_inputs.py) verifies the downloaded
sources before expansion and [the runner](../study/w7_holdout.py) verifies
the SHA-256 of each complete network. The test setup used the Windows
BioNetGen 2.9.7 distribution from the bionetgen 0.8.9 Python wheel and
Git for Windows Perl 5.42.3. The default BNG2.pl path is relative to
`stage3/build/mixed`. Input expansion and initial layout planning can
take minutes. The generated files and cache remain under the build tree.

Use commit `bce94ef` to reproduce the population-only automatic pass.
Start with v28 idle and use the normal 10G environment. That pass ends
on v27. With the newer classifier, load v27 before the forced v27 pass.
The report step needs only the recorded JSON
files. Explicit case names after a mode permit resuming a subset.

```powershell
python study/w7_holdout_inputs.py --perl "C:\Program Files\Git\usr\bin\perl.exe"
python study/w7_holdout.py 28
python study/w7_holdout.py auto
python study/w7_holdout.py 27
python study/w7_holdout.py report
python study/w7_holdout.py diagnose
python study/w7_holdout.py replay gen_JakSimple gen_Barua2009 gen_Barua2013
python -m pytest tests/test_w7_holdout.py -q
```
