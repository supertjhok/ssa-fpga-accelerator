# Programmable W7 v31 volume experiment

**Result.** Sixteen rate windows brought all four chosen endpoint means
on three signalling networks within one combined standard error of
continuous-time CPU thinning. That resolution cost 10.26 s of setup on
the 58,276-reaction FcεRI model. On the smaller compartmental ST model,
additional boundaries reduced the number of proposals enough to improve
throughput. There is no single best window count across the panel.

[Raw ZC706 results](../study/results/w7_volume_board.json) ·
[Bring-up and capacity checks](../study/results/w7_volume_bringup.json) ·
[Runner](../study/w7_volume_board.py) ·
[Python interface](../ssafpga/w7_volume.py)

## What runs where

The v31 ARM server shares the verified [v30 bitstream](w7_ddr_parallel.md)
(`55CA0101`). The pair of image ID and server version distinguishes the
two releases. The FPGA still runs selection, random draws, time advance,
acceptance, population updates and bound repair. The ARM owns the
boundaries. No reaction, volume law, group assignment or numerical
parameter is wired into either processor. The 10G startup checks passed
at 61,440 reactions, 4,096 species, 245,760 edges, 128 blocks and 16
slots. That capacity check used a static launch. The largest changing
volume experiment had 58,276 reactions and 3,744 species.

For a base count rate c and an assigned power p, the rate is
`c (V(t)/V(0))^p`. For conventional local mass action p is one minus
the reaction order. Effective rates and cross-compartment interactions
need explicit assignments. Unmapped rates stay fixed. The Python compiler
uses analytical integrals of the power for positive linear and
exponential volumes. For example, doubling linearly over the horizon
gives the reciprocal-volume factor log(2) averaged over the full run.
Using the reciprocal of the average volume would give 2/3 instead.

The compiler partitions time into equal windows to within a W7 tick.
The ARM multiplies each original 24-bit coefficient by the appropriate
normalized window factor, rounds once and rebuilds all trees. It
preserves every slot's counts and recomputes population bounds across
slots. A proposal beyond the boundary is discarded. Independent jumped
RNG streams start the next window. Each schedule uses a single 10G job,
with per-window counters and population checksums plus full final counts.
Ranges of streams start at `first + i*slots` for window i. Use a distinct
seed or non-overlapping ranges for independent calls.

For mixed powers this is a **piecewise-constant approximation** to the
continuous process. It preserves integrated hazards for a fixed state
inside a window. Reaction order and subsequent hazards can change when
a reaction fires in that interval. If every propensity has one common
time factor, integrating it is a deterministic time change and one
window suffices for an endpoint in ideal arithmetic. The board also has
the usual fixed-point and coefficient quantization errors.

The prototype accepts up to 255 distinct volume and power combinations
and up to 512 windows, subject to the 49,152-word mailbox. The request
uses 4 + ceil(reactions/4) + windows × (14 + 4 × slots + classes) words.
The IR path accepts one varying volume per rate, with different rates
free to reference different compartments. It rejects division, events,
continuous rate rules, arbitrary programs, lattices and IR observables.
It returns endpoint counts for host reduction. Exact continuous-time
jobs retain the existing CPU/GPU routes. W7 volume schedules are opt-in.

## Published growth laws

Two systems have closed equations for the moments of the binary promoter
S and product count X. We integrated E[S], E[X], E[S X] and E[X²] in
double precision with DOP853, once with continuous rates and again
with the window averages. This isolates discretization bias from
Monte Carlo noise. Both experiments start OFF with zero product, a
benchmark choice. We stop before the first discrete cell-cycle event.

* [Lu et al. (2004), Table 1 and Fig. 3f](https://biodynamics.ucsd.edu/wp-content/uploads/pubs/articles/Lu04.pdf)
  use V = 2^t. Activation is 10/V, deactivation 10, OFF and ON protein
  synthesis rates 100 and 500, and degradation 10 per molecule.
  We stop at T = 1 just before division and report protein count.
* [Jia and Grima, Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9813732/)
  use V = exp(t). Before replication the activation and deactivation
  rates are 3 and 1.5. Active transcription is 120 V and mRNA decay is
  5 per molecule. We stop at T = 0.4 log(2) just before replication.
  These are pre-event experiments, without partitioning or lineage claims.

Each row uses 4,096 trajectories in 256 groups. Fixed holds the birth
volume constant. One window uses the integrated rate. The bias column
compares the calculated mean to the continuous model, **independent of
the sampled board mean**. The continuous means are 24.36825 protein
molecules and 7.38388 mRNAs. Throughput is millions of accepted events
per second, including setup.

| Model | Windows | Board mean | Calculated mean | Mean bias | End-to-end s | M/s |
|---|---:|---:|---:|---:|---:|---:|
| Lu | fixed | 30.141 | 29.99773 | +23.10% | 0.636 | 3.609 |
| Lu | 1 | 26.839 | 26.76012 | +9.82% | 0.792 | 2.568 |
| Lu | 4 | 24.478 | 24.46847 | +0.411% | 1.595 | 1.289 |
| Lu | 16 | 23.864 | 24.37009 | +0.0076% | 4.297 | 0.477 |
| Lu | 64 | 24.238 | 24.36834 | +0.00037% | 15.879 | 0.131 |
| Jia | fixed | 6.144 | 6.05207 | −18.04% | 0.605 | 0.0934 |
| Jia | 1 | 7.091 | 6.97429 | −5.55% | 0.650 | 0.0995 |
| Jia | 4 | 7.466 | 7.35682 | −0.367% | 1.444 | 0.0461 |
| Jia | 16 | 7.444 | 7.38219 | −0.0230% | 4.323 | 0.0153 |
| Jia | 64 | 7.278 | 7.38378 | −0.00144% | 17.190 | 0.00377 |

The largest sampled deviation in product mean was −2.49 reference
standard errors on Lu at 16 windows. That run's promoter ON fraction
was 0.3201 versus 0.3444 predicted, about −3.27 standard errors.
The 64-window fraction was 0.3435 versus 0.3436 predicted. These
checks do not certify the entire distribution or set a general error
bound. The fixed-point C replay uses the same implemented schedule.

## Published networks with additional volume perturbations

The following are **new sensitivity experiments** on published networks.
The authors supplied the networks. We chose the volume perturbations.
The settings probe numerical behavior without claiming measured cell
growth over these horizons.

* [EGFR and FcεRI Gamma 2](w7_holdout.md#inputs-and-interpretation)
  start with their original populations. We linearly doubled the external
  ligand volume at T = 1 and T = 10 respectively, holding molecule counts
  unchanged at boundaries. Only free-ligand association changes, with
  power −1 on 24 EGFR and 84 FcεRI reactions. Surface cross-linking and
  all intracellular coefficients stay fixed.
* [Harris, Hogg and Faeder ST](w7_compartments.md) runs to T = 200.
  Cytoplasmic volume doubles exponentially and nuclear volume increases
  by 50% linearly. We rescale 36 cytoplasmic and 12 nuclear rates whose
  source expressions explicitly divide by those volumes. Effective
  surface volumes, endosomes and extracellular volume remain fixed.

Each row averages two passes in opposite resolution order using six
groups of 16 trajectories with the same seeds. Rates pool work and
time across passes. Fixed controls use the ordinary v31 static command.
Work changes with the chemistry, so elapsed-time differences alone do
not represent acceleration. Load includes the ARM preparation and
programming of the FPGA tables. Device measures FPGA execution with
the ARM timer. Times are seconds and rates are millions of accepted
events per second.

| Network | Windows | Events per pass | Load s | Device s | End-to-end s | Device M/s | End-to-end M/s |
|---|---:|---:|---:|---:|---:|---:|---:|
| EGFR | fixed | 19,852,983 | 0.014 | 0.491 | 1.134 | 40.47 | 17.501 |
| EGFR | 1 | 16,258,306 | 0.047 | 0.406 | 0.645 | 40.03 | 25.213 |
| EGFR | 4 | 16,772,103 | 0.201 | 0.410 | 0.811 | 40.88 | 20.688 |
| EGFR | 16 | 16,797,163 | 0.816 | 0.409 | 1.531 | 41.04 | 10.972 |
| FcεRI | fixed | 959,739 | 0.183 | 1.025 | 4.240 | 0.936 | 0.2264 |
| FcεRI | 1 | 853,000 | 0.613 | 0.838 | 4.562 | 1.018 | 0.1870 |
| FcεRI | 4 | 922,242 | 2.544 | 0.973 | 6.836 | 0.948 | 0.1349 |
| FcεRI | 16 | 880,577 | 10.265 | 0.920 | 15.365 | 0.957 | 0.0573 |
| ST | fixed | 25,444,251 | 0.004 | 3.974 | 4.038 | 6.40 | 6.302 |
| ST | 1 | 24,980,862 | 0.008 | 3.839 | 3.913 | 6.51 | 6.384 |
| ST | 4 | 24,950,577 | 0.038 | 3.149 | 3.263 | 7.92 | 7.646 |
| ST | 16 | 24,952,449 | 0.157 | 2.712 | 3.011 | 9.20 | 8.288 |

The fixed EGFR control included a recalibration in the first pass
(1.600 s versus 0.669 s in reverse). On ST the change from one window
to 16 reduced proposals from 203.0 to 140.7 million while accepted
events stayed near 25 million. The solver refreshes the entire bound
set at every boundary. On FcεRI, table setup consumed 67% of total time
at 16 windows. The priority for the next implementation is to retain
descriptors, edges and populations on the board and update only changed
bounds and affected rates at a boundary.

### Comparison with continuous-time thinning

The existing CPU RSSA engine used the same volume laws and 384 independent
trajectories. Its thinning step evaluates the changing hazard at candidate
time. The last column uses the difference in means divided by the square
root of the sum of the two sample variances divided by their respective
sample sizes. These checks cover selected endpoints only.

| Endpoint count | 1 window | 4 windows | 16 windows | CPU continuous | 16-window difference in SE |
|---|---:|---:|---:|---:|---:|
| EGFR free EGF | 1,071,950.49 | 1,072,248.47 | 1,072,283.68 | 1,072,277.22 | +0.29 |
| FcεRI free ligand | 5960.56 | 5959.71 | 5959.86 | 5960.18 | −0.50 |
| ST cytoplasmic TF dimer | 10.96 | 8.23 | 7.44 | 7.40 | +0.13 |
| ST nuclear TF dimer | 19.35 | 18.46 | 18.06 | 18.40 | −0.88 |

### Timing and replay

End-to-end time starts with a parsed model, open link and idle v31
server. It includes uncached classification, MFK layout, compilation,
schedule construction, upload, 10G submission, all windows, final
readback and observable reduction. Parsing, process startup, the
79.57 s image change and reference calculations are excluded.
For each resolution and pass, the first 16 trajectories were replayed
in fixed-point C. Scheduled runs compare events, proposals, updates
and a checksum of populations at every boundary and every final count
directly. The remaining groups have transport and counter checks.
Reversing the order repeated the same seeds, so it adds timing evidence
without increasing the statistical sample size.

Across all 34 timed series, including repeated work, the ZC706 executed
43,264 trajectories and 358,075,110 accepted events. The C audits
covered 304 interval endpoints across 34 groups and checked 535,264
final species counts directly. A separate four-window run through the
IR interface reproduced the first group's counters and population
checksums on all five inputs. A single window at constant unit volume
also reproduced the static Lu run, including all final populations.

## Python use

Given a mass-action `model` with initial volume rates and an open 10G
`link` serving v31, the following prescribes one doubling by T without
division. For explicit reaction assignments, use `schedule(program,
{index: (Volume(fold, kind), power)}, windows)` on a v31 base program.

```python
from math import log
from ssafpga import ddr, w7_volume

growing = model.with_growth(log(2) / T, divide_at=None)
plan = w7_volume.compile_model(growing, T, windows=16, cache=False)
ddr.upload(link, plan.program)
row, counts = plan.run(link, seed=8011, slots=16)
plan.verify(row, counts)
```

## Reproduction

Use the [v30 archive](w7_ddr_parallel.md), [ST source preparation](w7_compartments.md),
the local study/hybrid executable and the usual 10G environment. Use a
fresh results directory. The runner skips files already present to
resume interrupted runs. Only the loader and the two `--run` commands
need the board. Reuse the existing v31 archive when available.

```powershell
python -c "from ssafpga import build_c; build_c(lane_b=True)"
./stage3/arm/build_ssab.ps1 -Volume
python stage3/run_w7_ddr.py --volume --load --check-capacity --slots 16 --repeats 1 --output stage3/build/volume_init31.json
python study/w7_volume_board.py --run egfr_net fceri_gamma2 ST Lu Jia
python study/w7_volume_board.py --run ST fceri_gamma2 egfr_net --reverse
python study/w7_volume_board.py --reference
python study/w7_volume_board.py
```
