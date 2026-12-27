# Nonlinear rate laws on the direct lanes: rate tables

A reaction slot of a direct lane ([lane_a](../stage2/rtl/lane_a.sv)) computes its propensity by mass action. In an
image built with **rate tables**, the first few slots of every lane can instead read their propensity from a table
of one species count, or of a weighted sum of two. The lane still makes one attempt per clock. There are two revisions:

- **Revision 4** (`img_8x16x16_rt6_net`): any nonnegative law f(x) of **one** count, times a rate that may change in time. Examples
  are Hill activation and repression (the exponent need not be an integer), Michaelis-Menten and substrate inhibition.
- **Revision 5** (`img_7x16x16_ws6_net`): also many laws of **several** counts, and laws inside which a volume grows or an event
  changes a parameter. See [Laws of several counts](#laws-of-several-counts).
- **What neither covers:**
  - laws of other forms, such as uncompetitive inhibition (listed in that section);
  - more nonlinear laws than the image has tables per lane;
  - very steep laws above 127 counts (see Limits).
- **Parameters are data.** The host computes the table contents and loads them with the model. No synthesis is needed.

## Why a table and not a Hill datapath

[rat_unit.sv](../stage2/rtl/rat_unit.sv) computes c xⁿ/(Kⁿ + xⁿ) directly ([cost study](board_tier1.md#6-rational-laws-r3-cost-first)).
It needs 14 DSPs and 34 cycles. A lane has 64 slots, and a slot must be written back before its next turn. The lane had
7 spare cycles, and that unit needs more than 20 extra. The table needs 3 extra cycles and 2 DSPs, and covers more laws.

## Specification

[rate_table.py](../stage1/ssa_model/rate_table.py) is the specification. [rate_table.sv](../stage2/rtl/rate_table.sv) and
[lane_a.c](../stage1/c/lane_a.c) (`LANE_A 7` and `LANE_A 8` files) reproduce it bit for bit.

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
| Activation, n = 2, K = 40 | 8.7 × 10⁻⁸ | 59,904 | 7.6 × 10⁻⁸ |
| Activation, n = 2, K = 5000 | 1.3 × 10⁻⁷ | 3,005 | 8.5 × 10⁻⁸ |
| Activation, n = 4, K = 40 | 8.9 × 10⁻⁸ | 1,872 | 7.4 × 10⁻⁸ |
| Activation, n = 4, K = 5000 | 4.2 × 10⁻⁷ | 4,140 | 8.2 × 10⁻⁸ |
| Michaelis-Menten, K = 40 | 9.1 × 10⁻⁸ | 113,655 | 7.8 × 10⁻⁸ |
| Michaelis-Menten, K = 5000 | 1.2 × 10⁻⁷ | 13,693 | 7.3 × 10⁻⁸ |

At small counts an activation law is itself small, but each entry has its own exponent, so its relative error stays the
same; at count 0 it is exactly zero. In the example the repressors visited counts from 0 to 9,127 (256 trajectories
sampled every 0.1 min), where the largest errors are 5.0 × 10⁻⁷ and 1.3 × 10⁻⁷.

For comparison, the lane rounds an ordinary rate constant to 17 bits, a relative error of up to 7.6 × 10⁻⁶.

**Limits.** Above 127 counts, an entry holds a change of at most 1/8 across its segment. The compiler refuses a steeper law
and names the count. Repression with n = 5 was accepted, n = 8 was refused.

## Laws of several counts

A lane of revision 5 computes the propensity of a slot with a table as

    F · g(a x + b y)

| Part | What it can be |
|---|---|
| g | the table: any law of one argument, as above |
| x, y | two species counts (or one, with b = 0) |
| a, b | weights of 24 bits, **one pair per time window** |
| F | a constant of the window; or that constant times a third count; or the value of a second table, of another count or sum |

The weights carry a growing volume or a changed parameter. For example, E S / (K V + S) depends on S and V only through S/V, so a
window multiplies S by a weight instead of loading a new table.

| Law | Form | Tables |
|---|---|---:|
| k E S / (K + S), E changing | F = k E, g of S | 1 |
| Competitive inhibition, k S / (K (1 + I/Kᵢ) + S) | F ∝ S, g of S + (K/Kᵢ) I | 1 |
| Two substrates sharing an enzyme, k S / (K + S + r Q) | F ∝ S, g of S + r Q | 1 |
| Activation by one species times repression by another | two tables | 2 |
| Any of these, or a Hill law, in a growing and dividing cell | weights follow the volume | same |
| Hill law whose K an event changes | weights change with the window | 1 |

**Not covered** (these run on the CPU or the GPU):

- uncompetitive and mixed inhibition, S / (K + S (1 + I/Kᵢ)): no single weighted sum describes it;
- three changing counts of which one appears both as a factor and in the sum, such as E S / (K + S + r I) with E, S and I changing;
- two nonlinear factors whose common rate changes in time;
- laws that read the time, and laws with cases or rounding that read several counts;
- laws whose reaction consumes a species that the law does not need.

**How a law is recognised** ([table_laws.py](../ssafpga/table_laws.py)). Not from how it is written, but from its exact derivatives: a law
depends on x + r y alone if and only if the ratio of its two derivatives is the same r everywhere. Whatever is found is then computed
in the lane's own arithmetic and compared with the law, in every time window and at zero counts too. The limit is 3 × 10⁻⁵, and
typical laws reach 10⁻⁷ to 2 × 10⁻⁶. A law that fails is refused with the reason.

**Volumes** are averaged over each time window, as for every growing model on the board. A law that reads a changing volume may deviate
by 2 × 10⁻⁴ from its table instead, because small weighted counts use fewer bits. The supervisor
[measures what both do to the results](supervisor_scope.md#87-growing-cells-on-the-direct-lanes-2026-12-27).

**Hardware.** The table is a third larger (1,024 entries), and the argument needs four more cycles. The write-back now ends in cycle 63 of
64, so this pipeline has no spare cycle left. With weight 1 the values equal revision 4's bit for bit.

| Image, routed at 200 MHz | LUT | FF | DSP | Block RAM tiles | WNS |
|---|---:|---:|---:|---:|---:|
| 7 lanes, 6 tables each (used) | 177,113 (81%) | 158,682 (36%) | 567 (63%) | 409 (75%) | +0.046 ns |
| 8 lanes, 6 tables each (fails) | 201,936 (92%) | 180,947 (41%) | 648 (72%) | 456 (84%) | −0.099 ns |

Eight lanes fill 99% of the slices and miss 200 MHz, so the image has seven. Models that revision 4 covers stay on its eight lanes.

**Growing cells through the supervisor.** Averaged volumes make the board an approximate engine there. An exact request therefore goes to the
CPU or the GPU. With an error limit, the supervisor [measures the effect of the averages](supervisor_scope.md#87-growing-cells-on-the-direct-lanes-2026-12-27)
on this model and uses the board if it stays within the limit. The result then says how large the effect can be.

## Use

`compile_tl(ir, T, times, tables=6)` in [lane_w5.py](../ssafpga/lane_w5.py) finds the laws that qualify, fits their tables and
moves those reactions to slots 0, 1, … The host loads entries with command 13 ([ssa_regs.sv](../stage2/rtl/ssa_regs.sv)).
Build an image with a fourth field, the tables per lane:

```
sh stage3/synth/run_net_builds.sh img_7x16x16_ws6_net:7:16:6
```

Its identity is `55A5LLMM` (revision 5, lanes, reactions), or `55A4LLMM` for revision 4; such images have six tables per lane. The present
sources build revision 5. Revision 4 builds from commit `9878023`. Both are among the
[saved images](fpga_images.md#direct-and-spatial-images), with job server v5. This loads revision 4 for the example below:

```
python study/rational_lane.py load        # JTAG; the board is shared
```

| Revision 4, routed at 200 MHz | LUT | FF | DSP | Block RAM tiles | WNS |
|---|---:|---:|---:|---:|---:|
| 8 lanes, 6 tables each | 190,606 (87%) | 175,650 (40%) | 552 (61%) | 408 (75%) | +0.100 ns |
| One table (difference of 4- and 6-table lanes) | about 260 | about 250 | 2 | 2 | |

Lanes built without tables are unchanged.

## In the supervisor

A model with nonlinear laws needs no option. The supervisor lists the board next to the CPU and GPU engines, prices it (with the time
to load the image, if another one is running) and picks by time and energy as for any model. `force="board"` asks for it.

**A model qualifies if** it fits 16 reactions and 16 species and has at most six nonlinear laws, each of which

- has one of the forms of [revision 5](#laws-of-several-counts). Counts that never change, such as a fixed amount of enzyme, are constants.
  If all laws read one count and nothing in them changes in time, the supervisor uses revision 4;
- does not read the time;
- is zero when there is too little of a species that its reaction consumes. Otherwise a count could pass zero;
- is followed by its table to within 10⁻⁵ at **every** count from 0 to 131,071 (for several counts, to within 3 × 10⁻⁵ at a grid of
  counts). A law that jumps above 127 counts fails this.

A law of two tables counts twice towards the six.

Everything else a direct lane does can be in the same model: an output grid, observables, doses and parameter steps in the other
reactions, one linear ramp, one count threshold, growth and division. A model that does not qualify runs on the CPU or the GPU, and
the report gives the reason, with the reaction's name.

**What the report says about noise.** Every engine samples a law as written, so their agreement does not test the law. A result with
nonlinear laws carries a note that points to the section below.

**Checks on the board, revision 4** (`net_tl_check.py`, job server v5):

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

**Checks on the board, revision 5** (the same script, and [table_timing_check.py](../study/table_timing_check.py)):

| Check | Result |
|---|---|
| Three networks with weighted sums (one of them growing), the revision 4 cases, nine mass-action timelines | 19 of 19 cases: records identical to the C copy's, moments equal to rounding |
| Growing cell with three laws, one of them of two factors, 131,075 trajectories, against the master equation (board engine called directly) | largest gap 1.56 standard errors of 15 means |
| Model with a changing enzyme, competitive inhibition and a two-factor law, 200,004 trajectories, against the C copy with another seed | largest \|z\| 1.78 of 3 means |
| A model of each revision in one process | the supervisor loaded each model's image itself |

Speed on the changing-enzyme model of the third row, 12,600 events per trajectory, whole engine calls, 3 rounds within 4%. Energy was not measured on this image.

| | Board, 7 lanes | GPU (`dm_gpu`) | CPU (`rssa_cpu`, 20 threads) |
|---|---:|---:|---:|
| Trajectories per second | 107,000 | 26,200 | 19,100 |
| Events per second | 1.35 × 10⁹ | 0.33 × 10⁹ | 0.24 × 10⁹ |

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

The supervisor does this itself for a deadline with a probability ([calculated completion
times](supervisor_scope.md)), if the model has one output time, fixed volumes and no events. For the others it uses [a fuller
calculation](supervisor_scope.md#88-completion-times-for-growing-cells-2026-12-27). A pilot predicts the longest of many
trajectories poorly: with known distributions, times quoted at 99 % were missed in up to 4.7% of jobs, and at 99.9 % in up to 0.8%. The
fitted tail therefore has a margin, which brings both within their limits in every case tried
([promise_tail.py](../study/promise_tail.py)). The price is a time above the exact one: by 1% to 59% at 99 % and 1% to 101% at 99.9 %,
least for narrow distributions and most for the widest.

**On the board** (`table_timing_check.py promise`): 1,000 jobs with new seeds on each image, deadlines at 99 %. A job gets a time for the whole call
once enough earlier jobs are logged.

| | Repressilator, revision 4 | Three laws, revision 5 |
|---|---:|---:|
| Trajectories per job | 520 | 1,029 |
| Whole calls over their time | 6 of 878 (0.7%) | 7 of 849 (0.8%) |
| Board's own time, promised at 99 % / longest seen | 23.9 / 22.5 ms | 12.26 / 12.15 ms |
| Whole call, median / 99 % / longest | 69 / 105 / 154 ms | 65 / 109 / 157 ms |

The PC and the network take most of a call and cause every miss. In both cases the board's own time stayed within its limit in all 1,000 jobs.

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
