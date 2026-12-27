# Nonlinear rate laws on the direct lanes: rate tables

A reaction slot of a direct lane ([lane_a](../stage2/rtl/lane_a.sv)) computes its propensity by mass action. In an
image built with **rate tables**, the first few slots of every lane can instead read their propensity from a table
of one species count. The lane still makes one attempt per clock.

- **What it covers:** any nonnegative law f(x) of **one** count, times a rate that may change in time. Examples are
  Hill activation and repression (the exponent need not be an integer), Michaelis-Menten and substrate inhibition.
- **What it does not cover:**
  - laws of two or more changing counts, such as k E S / (K + S) with E variable, or competitive inhibition;
  - laws whose shape changes in time (a growing volume inside the law, or a constant that an event changes);
  - more nonlinear laws than the image has tables per lane;
  - very steep laws above 127 counts (see Limits).
- **Parameters are data.** The host computes the table contents and loads them with the model. No synthesis is needed.

## Why a table and not a Hill datapath

[rat_unit.sv](../stage2/rtl/rat_unit.sv) computes c xⁿ/(Kⁿ + xⁿ) directly ([cost study](board_tier1.md#6-rational-laws-r3-cost-first)).
It needs 14 DSPs and 34 cycles. A lane has 64 slots, and a slot must be written back before its next turn. The lane had
7 spare cycles, and that unit needs more than 20 extra. The table needs 3 extra cycles and 2 DSPs, and covers more laws.

## Specification

[rate_table.py](../stage1/ssa_model/rate_table.py) is the specification. [rate_table.sv](../stage2/rtl/rate_table.sv) and
[lane_a.c](../stage1/c/lane_a.c) (`LANE_A 7` files) reproduce it bit for bit.

- **Address.** Counts have 17 bits. Counts below 64 address their own entry. Above that, each octave has 64 segments.
  So every count up to 127 has its own entry, and larger counts are interpolated. 768 entries in all.
- **Entry.** 72 bits: a quadratic (25, 23 and 17 bits) and an exponent (7 bits).
- **Value.** f(x) = m · 2^(s − bias), with m below 2²⁴. In the lane, m takes the place of the rounded count product,
  s adds to the reaction's exponent, and the host subtracts the bias from that exponent.
- **Rate.** The law itself is in the table, so the reaction's rate constant is 1 (exact), or its factor in each time window.

**Fit error**, checked against the exact law at every count from 0 to 131,071 (`errors` below):

| Law | Largest relative error | At count | Counts 0 to 127 |
|---|---:|---:|---:|
| Example: transcription (below) | 5.3 × 10⁻⁷ | 66,309 | 7.5 × 10⁻⁸ |
| Example: repressor decay (below) | 1.3 × 10⁻⁷ | 927 | 8.7 × 10⁻⁸ |
| Repression, n = 2, K = 40 | 5.3 × 10⁻⁷ | 34,814 | 7.2 × 10⁻⁸ |
| Activation, n = 2, K = 40 | 8.8 × 10⁻⁸ | 59,904 | 7.6 × 10⁻⁸ |
| Activation, n = 2, K = 5000 | 1.3 × 10⁻⁷ | 3,005 | 8.5 × 10⁻⁸ |
| Activation, n = 4, K = 40 | 8.9 × 10⁻⁸ | 1,872 | 7.4 × 10⁻⁸ |
| Activation, n = 4, K = 5000 | 4.2 × 10⁻⁷ | 4,140 | 8.2 × 10⁻⁸ |
| Michaelis-Menten, K = 40 | 9.1 × 10⁻⁸ | 113,655 | 7.8 × 10⁻⁸ |
| Michaelis-Menten, K = 5000 | 1.2 × 10⁻⁷ | 13,693 | 7.3 × 10⁻⁸ |

At small counts an activation law is itself small, but each entry has its own exponent, so its relative error stays the
same; at count 0 it is exactly zero. In the example the repressors visited counts from 0 to 9,127 (256 trajectories
sampled every 0.1 min), where the largest errors are 5.0 × 10⁻⁷ and 1.3 × 10⁻⁷.

For comparison, the lane rounds an ordinary rate constant to 17 bits, a relative error of up to 3.8 × 10⁻⁶.

**Limits.** Above 127 counts, an entry holds a change of at most 1/8 across its segment. The compiler refuses a steeper law
and names the count. Repression with n = 5 was accepted, n = 8 was refused.

## Use

`compile_tl(ir, T, times, tables=6)` in [lane_w5.py](../ssafpga/lane_w5.py) finds the laws that qualify, fits their tables and
moves those reactions to slots 0, 1, … The host loads entries with command 13 ([ssa_regs.sv](../stage2/rtl/ssa_regs.sv)).
Build an image with a fourth field, the tables per lane:

```
sh stage3/synth/run_net_builds.sh img_8x16x16_rt6_net:8:16:6
```

Its identity is `55A4LLMM` (revision 4, lanes, reactions); such images have six tables per lane.
The 8-lane image is among the [saved images](fpga_images.md#direct-and-spatial-images) as `img_8x16x16_rt6_net`, with job server v5:

```
python study/rational_lane.py load        # JTAG; the board is shared
```

| Image, routed at 200 MHz | LUT | FF | DSP | Block RAM tiles | WNS |
|---|---:|---:|---:|---:|---:|
| 8 lanes, 6 tables each | 190,606 (87%) | 175,650 (40%) | 552 (61%) | 408 (75%) | +0.100 ns |
| One table (difference of 4- and 6-table lanes) | about 260 | about 250 | 2 | 2 | | Lanes built without tables are unchanged.

## In the supervisor

A model with nonlinear laws needs no option. The supervisor lists the board next to the CPU and GPU engines, prices it (with the time
to load the image, if another one is running) and picks by time and energy as for any model. `force="board"` asks for it.

**A model qualifies if** it fits 16 reactions and 16 species and has at most six nonlinear laws, each of which

- reads **one count that changes**. Counts that never change, such as a fixed amount of enzyme, are constants;
- does not read the time, a growing volume, or a parameter that an event changes;
- belongs to a reaction that consumes nothing but that species, and is zero when there is too little of it. Otherwise a count could
  pass zero;
- is followed by its table to within 10⁻⁵ at **every** count from 0 to 131,071. A law that jumps above 127 counts fails this.

Everything else a direct lane does can be in the same model: an output grid, observables, doses and parameter steps in the other
reactions, one linear ramp, one count threshold, growth and division. A model that does not qualify runs on the CPU or the GPU, and
the report gives the reason, with the reaction's name.

**What the report says about noise.** Every engine samples a law as written, so their agreement does not test the law. A result with
nonlinear laws carries a note that points to the section below.

**Checks on the board** (`net_tl_check.py`, job server v5):

| Check | Result |
|---|---|
| Six tables with a dose, a ramp, a threshold, growth and division; the three earlier models | 7 of 7 cases: records identical to the C copy's, moments equal to rounding |
| Six Michaelis-Menten laws through the supervisor, 131,072 trajectories, against the master equation | largest gap 1.72 standard errors of 8 |
| An SBML file with a Michaelis-Menten law, 400,000 trajectories, against the CPU's | largest \|z\| 1.58 of 6 means, 1.20 of 6 variances |
| Plain model, then the example, in one process | the supervisor loaded each model's image itself |
| The example, engine against the study's own path, same seed | equal event counts and moments, bit for bit |

```
python stage3/net_tl_check.py --image <image folder> --observables \
    --cases repressor laws totals laws_dose laws_ramp laws_threshold laws_division
```

Six tables add about 35 ms to a board call. They are sent every time, because nothing tells whether the lanes still hold them.


## Is the noise of such a law right?

**The lane simulates the given law exactly** (up to the table error). Whether the law itself has the right noise is a
separate question, and agreement with another simulator of the same law does not answer it.

A Hill or Michaelis-Menten law stands for several elementary steps. Used as a propensity, it is accurate only if:

1. **The hidden steps are fast** compared with the reactions they control. Fast steps alone are not sufficient
   ([Kim et al. 2014](https://arxiv.org/abs/1406.2244)).
2. **Its argument is the total count** (free and bound), which stays constant while molecules bind and unbind.
   Laws in the free count ignore the bound molecules
   ([Holehouse and Grima 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6818172/)).
3. **It is the average over the discrete binding states**, not the solution of the deterministic equations. For tight binding of
   similar numbers of molecules the two differ up to tenfold
   ([Song et al. 2021](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1008952)).

If the first condition holds, a table can hold a law that meets the other two, provided it depends on one total count.
**A table cannot restore the noise of slow binding.** That needs the binding steps as explicit reactions.

**Enzymes** (`enzyme`, computed from the master equation, half saturation, 5 enzymes, K_M = 500). The Michaelis-Menten law
overstates the variance of the substrate unless release is much faster than catalysis:

| Catalysis / release rate | 0.01 | 0.1 | 1 | 10 | 100 |
|---|---:|---:|---:|---:|---:|
| Error of the variance | +0.0% | +2.1% | +14% | +29% | +32% |

## Example: the repressilator

Six species and 15 reactions, time in minutes: three repressed transcriptions, three leaky transcriptions,
three translations, three mRNA decays and three repressor decays. The transcriptions and the repressor decays use tables (six per lane).

| Parameter | Value | Source |
|---|---|---|
| Transcripts per promoter per second, free / repressed | 0.5 / 5 × 10⁻⁴ | Elowitz and Leibler, *Nature* 403, 335 (2000), stochastic model, p. 337 |
| Translation | 0.167 per mRNA per second | stochastic model, p. 337 |
| Half-life, protein / mRNA | 10 min / 2 min | same |
| Repressor binding to each of two operator sites | 1 nM⁻¹ s⁻¹ | same |
| Unbinding, one site / both sites occupied | 224 / 9 s⁻¹ | same |
| Initial counts | 20 TetR mRNA, all others 0 | BioModels BIOMD0000000012 |

The paper takes one molecule per cell as about 1 nM; nothing is rescaled. The paper's
numbers do not agree with each other in one point: 0.167 per second and a 2 min *half-life* give 28.9 proteins per transcript, while its
continuous model has 20 (which 0.167 gives for a 2 min mean *lifetime*). We follow the text of the stochastic model, which says half-life. **Two assumptions are ours**, because the paper does not state them:
bound repressors do not decay, and with both sites occupied each repressor leaves at 9 s⁻¹ (18 s⁻¹ in total).

**The law.** For a total of N repressors, the operator has 0, 1 or 2 of them bound with weights 1, 2N/K₁ and N(N − 1)/(K₁K₂),
where K₁ = 224 and K₂ = 9. With W their sum:

- repressed transcription: 60 (0.5 − 0.0005) / W per minute (the leak adds 60 × 0.0005);
- repressor decay: (ln 2 / 10) (N − mean number bound).

**Against explicit binding** (`promoter`). The operator's steps are simulated one by one (27 reactions, 3.3 million events per
trajectory, 6,000 trajectories; 40,000 for each law). Errors are over the mRNA counts of 3 genes at 10 times. Sampling alone gives
about 1.8% in the mean.

| Law | Error of the mean | Error of the SD | Largest \|z\| of 60 |
|---|---:|---:|---:|
| Total count (used here) | 1.0% | 1.5% | 2.4 |
| Same average, free count | 3.5% | 3.2% | 4.0 |
| Hill law, n = 2, K_M = 40 (the paper's continuous model) | 35% | 33% | 34 |

The Hill law fails here mainly because its curve differs from the one that the binding rates imply. **The total-count law needs fast
binding.** With binding and unbinding slower than published, its errors are:

| Binding slower by | Error of the mean | Error of the SD | Sampling (mean) | Largest \|z\| of 60 |
|---|---:|---:|---:|---:|
| 10 | 1.8% | 2.4% | 1.6% | 3.1 |
| 100 | 5.2% | 5.6% | 1.1% | 12 |
| 1,000 | 38% | 34% | 1.3% | 51 |

## Checks in simulation

XSIM against the C copy, every field of every record:

| Lanes | Networks | Result |
|---|---|---|
| With 4 or 6 tables, 2 lanes | the repressilator (both laws above); four laws at once (repression n = 4, activation n = 3.5, Michaelis-Menten, substrate inhibition) with rates that change in time | bit-exact |
| With 4 tables, mass action only | time grid, stepped rates, division, dosing, threshold | bit-exact |
| Without tables | the same kinds of timeline networks, dimerisation, Vilar oscillator, two lanes with refill and DMA, voxel lanes | bit-exact |

**C copy against an exact solver.** 40,000 trajectories each of the C copy and `rssa_cpu`, which evaluates the law itself, to
T = 300 min (about 112,000 events per trajectory). Over 120 comparisons (means and variances of 6 species at 10 times), the
largest |z| is 2.53 for means and 3.24 for variances. A repeat with new seeds and 80,000 trajectories gave 2.59 and 2.00,
and the entry with 3.24 gave −0.16. This checks the lane, not the law.

## Completion time

A lane gives each of its 64 slots one attempt every 64 clocks. A trajectory uses one attempt per event and one per stop
(here 10 output times). With one trajectory per slot, trajectory i runs in slot i mod 64 of lane i div 64, and the job takes

    max over i of 64 (attempts_i - 1) + (i mod 64), plus a constant

clocks. The number of attempts is random, so the time of a job depends on its seed. It can be predicted from a pilot in software:

```
python study/rational_lane.py pilot 20000       # C copy, seed 900002, streams 0 to 19999
python study/rational_lane.py timing            # board: seeds 100000 to 100999 once each, then 1,000 repeats of seed 200000
```

## On the board

Image `img_8x16x16_rt6_net`, 8 lanes. The checks ran with job servers v4 and v5, with the same results; the timed jobs ran with v4.

| Check | Result |
|---|---|
| Records of 4 jobs (2,048 trajectories) against the C copy | 6,144 of 6,144 identical |
| 80,000 trajectories against explicit binding (6,000), mRNA means and variances | largest \|z\| 2.55 of 60; mean 0.9%, SD 1.1% apart, sampling 1.7% |
| 80,000 trajectories against `rssa_cpu` (80,000), all species | largest \|z\| 2.58 of 120 |
| Mass-action timelines (grid, windows, division, doses, ramps, thresholds) | 9 of 9 bit-exact |

**Time of a job.** 1,000 jobs of 512 trajectories, each with its own seed, took 57 to 85 ms from the start command to the last record.
None failed, and the C copy gives the same number of events for every job. The time was the formula above plus 1,971 to 2,133 clocks
(9.9 to 10.7 µs), a constant to within 0.8 µs. It does not follow the job's total number of events (correlation 0.17), because
the busiest slot sets it. 1,000 repeats of one job gave one result, in 62.072 ms with a range of 0.8 µs.

**Speed and energy** (`devices board dm_gpu`). Whole jobs called from Python, three rounds in random order that agree within about 3%:

| | Board, 8 lanes | GPU (`dm_gpu`) |
|---|---:|---:|
| Trajectories per job | 100,000 | 40,000 |
| Trajectories per second | 13,707 | 2,642 |
| Events per second | 1.54 × 10⁹ | 0.30 × 10⁹ |
| Gross energy per trajectory | 1.49 mJ | 23.5 mJ |
| Energy above idle per trajectory | 0.59 mJ | 21.9 mJ |

The board's energy is its whole 12 V input (20.4 W running, 12.3 W idle), the GPU's is the card's own meter. Neither includes the
host PC. This is one model with one job size per device. The CPU engines were not measured.
