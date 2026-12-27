# Board, GPU and CPU on the same requests

Measured on 2026-12-24 on a quiet PC (Intel Core Ultra 7 265K, 20 threads; RTX 4060 Ti) and one ZC706. Script:
[study/device_comparison.py](../study/device_comparison.py); every window and job is in
[study/results/device_comparison/](../study/results/device_comparison). `python study/device_comparison.py show`
prints the tables. The GPU rows of the first four networks and the planner rows of Multisite and EGFR come from
revision 602ba0f, all others from d8cc4f6.

All engines ran the same model, end time and number of trajectories, in random order, with idle readings before and
after every window. Values are medians of five windows (two for the GPU on EGFR). Requests are timed in Python, with
the image loaded and the model compiled.

- **Board energy** is its whole 12 V input, idle power included, in the speed measurements. The planner sections leave
  out the idle power of every device, the board's too (the supervisor's default, `energy_basis="marginal"`): BCR with
  256 trajectories takes 0.65 J there and 22.5 J at the 12 V input.
- **CPU and GPU energy** is the reading above idle. The PC's share of a board or GPU job is recorded, not included.

## Speed and energy

Trajectories per second, and mJ per trajectory:

| Network | Reactions | T | Trajectories | Board | GPU | JumpProcesses (CPU) | RSSA (CPU) |
|---|---:|---:|---:|---|---|---|---|
| Oscillator | 16 | 50 | 100,000 | 12,240; 1.54 | 13,520; 5.66 | 2,380; 40.9 | 1,130; 72.5 |
| Multistate | 18 | 50 | 100,000 | 19,610; 0.97 | 30,210; 2.98 | 4,510; 21.9 | 2,900; 33.7 |
| Multisite | 288 | 1 | 16,384 | 5,060; 2.54 | 3,110; 31.9 | 4,150; 36.9 | 3,500; 43.6 |
| EGFR | 3,749 | 10 | 1,280 | 224; 64.2 | 2.24; 17,670 | 82; 1,470 | 77; 1,660 |
| BCR | 24,388 | 0.1 | 1,024 | 163; 92.3 | not run | 1,016; 147 | 681; 195 |
| FceRI | 58,276 | 10 | 1,024 | 60; 247 | not run | 717; 168 | 190; 731 |

The first two networks ran on the direct lanes, the next two on the five-lane array and the last two on the
DRAM-backed image. EGFR on the DRAM-backed image: 19.4 trajectories/s, 776 mJ.

- **Small networks:** the GPU is faster (10 % and 54 %); the board uses 3 to 4 times less energy.
- **Mid-size networks that fit the array:** the board is fastest and uses least energy.
- **Networks that need the DRAM:** JumpProcesses is 6 to 12 times faster than the board. The board uses 1.6 times
  less energy on BCR and 1.5 times more on FceRI.

These are plain mass-action networks (R1). Growth, rational rate laws and lattices (R2, R3, R6) are in
[board_energy.md](board_energy.md). For exact requests on the dividing cell (R2) the supervisor offers the CPU and
the GPU only, because the board averages the volume over windows; with an error limit it can use
[the board too](supervisor_scope.md#87-growing-cells-on-the-direct-lanes-2026-12-27). Rational laws (R3) run on the CPU and the GPU,
and since 2026-12-26, if they have one of the [covered forms](rational_lane.md#in-the-supervisor), on the board's rate-table images.

## Do the engines agree?

Yes, with the corrected GPU engine. Largest difference of the means, in standard errors, over species with a mean
above 1: 3.0 on the first three networks, 3.5 over 289 species on EGFR, 1.9 on BCR and 1.6 on FceRI. A separate check
of EGFR at T = 1, 99,840 board trajectories against 99,000 of RSSA: 2.98 over 77 species, 1.06 root mean square.

**The GPU engine was wrong before 602ba0f.** It summed propensities in float32, which lost the small ones in large
networks. On EGFR at T = 10 one mean was 0.11 instead of 0.84, and on Multisite the last species was 1 % high. No
error was found on the oscillator or Multistate. It now sums 64-bit integers, which is exact. The old rows are in the
files ending in `_float32_gpu.jsonl`.

## Repeatability

1,000 jobs with one seed (100 for the GPU and for BCR). "Engine" is the simulation alone, "request" the call in Python.

| Job | Engine | Median engine time | Range | Request range |
|---|---|---:|---:|---:|
| EGFR, T = 1, 320 trajectories | Board | 109.654 ms | 0.0002 % | 24 % |
| | JumpProcesses | 243.9 ms | 28 % | 49 % |
| Multisite, T = 1, 1,280 trajectories | Board | 156.437 ms | 0.0002 % | 36 % |
| | JumpProcesses | 336.5 ms | 28 % | 28 % |
| | GPU, double-precision worker | 2,817 ms | 1.4 % | 1.4 % |
| BCR, T = 0.1, 256 trajectories | Board | 1,385.180 ms | 0.0003 % | 0.8 % |

The board's own time repeats almost exactly; the request adds the PC and the network.

**Promised finishing times.** The board kept 992 of 1,000 promises made at 99 % for a birth network (calculated
times). For the dividing cell the supervisor promised a time for the GPU but not for the CPU engines, whose run times
had drifted, so there is no comparison.

## What the supervisor picks with an empty log

This table and the notes under it describe the supervisor as it was during the measurements. The corrections are
below.

| Request | Speed only | Balanced | Energy only |
|---|---|---|---|
| Dividing cell, 100,000 trajectories | CPU | CPU | CPU |
| Multisite, 1,280 | CPU + board | board | board |
| EGFR, T = 10, 1,280 | CPU + board | board | board |
| BCR, 256 and 1,024 | CPU | board | board |

- **Times** of single engines were predicted within 25 %, except the GPU on the dividing cell (0.60 s predicted, 0.38 s
  measured).
- **CPU + board** took 1.5 to 1.8 times the predicted time. On Multisite it was slower than the board alone (0.268
  against 0.250 s); on EGFR it was 9 % faster.
- **CPU energy** was 2 to 3 times the prediction and GPU energy 0.3 to 0.5 times. For the dividing cell this led to a
  wrong choice: with energy only, the CPU was picked (32 J) although the GPU used 13 J.

**Corrected the same day.** Three causes, and what changed:

- **A busy CPU starves the board.** The lanes' own time does not change, but the PC's part of a job (hundreds of
  network round trips) took 2 to 19 times longer beside 18 CPU threads, and 1.3 to 2.7 times beside 14. The
  supervisor now includes this in the prediction and leaves six cores free when that makes the pair faster.
- **The array works in rounds of 320 trajectories**, but got chunks of 512. It now gets whole rounds: EGFR at T = 10
  takes 5.7 s instead of 7.0 s on the board alone.
- **Default powers** were 60 W for the CPU and 75 W for the GPU. They are now 125 W, and 35 to 85 W by the GPU's load.
  The GPU's start-up is 0.25 s, not 0.6 s. A metered run still replaces the defaults for its model.

| Request | Plan | Predicted before | Predicted now | Measured now |
|---|---|---:|---:|---:|
| Multisite, 1,280 | CPU + board | 0.149 s | 0.238 s | 0.20 to 0.24 s |
| EGFR, T = 1, 2,560 | CPU + board | | 1.35 s | 1.20 s |
| Oscillator, T = 50, 20,000 | CPU + board | | 1.54 s | 1.46 s |
| Oscillator, T = 5, 20,000 | CPU + board | | 0.38 s | 0.43 s |
| BCR, 1,024 | CPU + board | | 1.00 s | 0.98 s |
| EGFR, T = 10, 1,280 | board | 5.7 s | 5.7 s | 5.7 s |
| Dividing cell | CPU | 14 J | 26 J | 34 J |
| Dividing cell | GPU | 45 J | 8.9 J | 13 J |

The dividing cell now goes to the GPU for "balanced" and "energy only". On EGFR at T = 10 the board alone is now the
choice for speed too. Single-engine CPU energies are predicted within 35 %.

**The GPU's time, corrected on 2026-12-25.** Plans with a partly filled GPU were predicted too short (0.97 s against
1.34 s for three devices on the oscillator). A GPU job runs all its trajectories at once: it lasts as long as its
slowest trajectory until the GPU fills up, and only then grows with the count. The planner now uses one curve for this
in the prediction, the split and the execution. The general GPU engine (growth, division) gets a measured rate
instead of the plain engine's table, and a job stays within what the GPU's cache holds: 32,768 Multisite trajectories
at once ran at 0.45 of the full rate. Measured without the board, on the models the correction came from:

| Request | Plan | Predicted | Measured |
|---|---|---:|---:|
| Oscillator, T = 50, 20,000 | GPU | 1.72 s | 1.99 s |
| Oscillator, T = 50, 20,000 | CPU + GPU | 1.63 s | 1.59 s |
| Oscillator, T = 50, 60,000 | CPU + GPU | 4.19 s | 4.01 s |
| Oscillator, T = 5, 20,000 | CPU + GPU | 0.53 s | 0.51 s |
| Dividing cell, 100,000 | GPU | 0.41 s | 0.38 s |
| Dividing cell, 1,000,000 | CPU + GPU | 1.23 s | 1.11 s |
| Multisite, T = 1, 1,280 | GPU | 2.73 s | 2.65 s |
| Multisite, T = 1, 40,000 | CPU + GPU | 7.82 s | 7.93 s |

Known to be too long: EGFR on the GPU for a short time span (31 s predicted, 4 s measured to T = 0.5). Its events cost
more as the simulation goes on, and the planner's estimate is that of T = 10. The GPU is not a candidate there.

### The corrected planner, tested (2026-12-25)

`python study/device_comparison.py direct|ddr|array --parts plans --group A|B`, empty log, automatic image choice,
supervisor of commit 5b4fe21. Group A repeats the requests that the corrections came from. Group B has eight requests
that no correction used, fixed before any of them ran; their networks were part of the speed measurements above. Rows:
`plans_corrected*.jsonl`. "Best" is the best measured plan among those run (every single engine and the chosen plans).

| Group, request | Speed only | Balanced | Energy only |
|---|---|---|---|
| A, dividing cell, T = 8, 100,000 | CPU, 0.19 s | CPU, 0.19 s, 34 J (**best: GPU**, 0.39 s, 10 J) | GPU, 10 J |
| A, Multisite, T = 1, 1,280 | CPU + board, 0.20 s | board, 0.25 s | board, 0.46 J |
| A, EGFR, T = 10, 1,280 | board, 5.7 s | board | board, 20 J |
| A, BCR, T = 0.1, 256 | CPU, 0.27 s | board, 1.5 s | board, 0.65 J |
| A, BCR, T = 0.1, 1,024 | CPU, 1.0 s | board, 6.0 s | board, 2.6 J |
| B, Multistate, T = 20, 60,000 | CPU + board + GPU, 0.70 s | board, 1.4 s | board, 9.7 J |
| B, Multistate, T = 50, 10,000 | CPU + board, 0.48 s | board, 0.55 s | board, 3.6 J |
| B, oscillator, T = 20, 50,000 | CPU + board + GPU, 1.03 s | board, 1.9 s | board, 12 J |
| B, Multisite, T = 3, 4,096 | CPU + board, 1.2 s | board, 1.6 s | board, 3.6 J |
| B, EGFR, T = 3, 640 | board, 0.84 s | board | board, 2.4 J |
| B, BCR, T = 0.3, 512 | CPU, 1.4 s | board, 9.3 s | board, 4.3 J |
| B, FceRI, T = 10, 256 | CPU + board, 1.8 s (**best: CPU**, 0.37 s) | board, 4.1 s | board, 4.0 J |
| B, FceRI, T = 5, 512 | CPU + board, 0.92 s (**best: CPU**, 0.44 s) | board, 2.1 s | board, 1.4 J |

- **Choices:** 36 of 39 were the best measured plan (A: 14 of 15, B: 22 of 24), with energy above idle as in the table.
- **With the board's whole 12 V input counted instead,** 30 of the same choices are the best measured plan (A: 12, B: 18).
  If the choices are made again from the stored predictions with the board's idle power added, 33 of 39 are (A: 14 of
  15, B: 19 of 24). All five misses in group B are FceRI, and BCR at "balanced" goes to the CPU.
- **Time:** measured over predicted 0.85 to 1.22 in group A and 0.84 to 1.16 in group B, apart from two cases.
  EGFR to T = 3 on the GPU took 74 s, not 160 s, as expected from the limit above. Plans with the board on **FceRI took
  3 to 16 times the predicted time**.
- **Why FceRI fails:** the planner prices every DRAM-backed network at the speed measured on BCR, 50.7 million events/s.
  FceRI runs at 0.6 to 0.8 million there. The speed measurements above already show it (60 trajectories/s). A logged run
  replaces the estimate for its model. Corrected afterwards, see below.
- **Energy:** measured over predicted 0.70 to 1.43 for CPU and board plans except FceRI, 0.41 to 1.01 on the GPU alone.
- The oscillator to T = 20 was run twice. During the first run another program raised the CPU's idle power to 16 to
  40 W (about 8 W otherwise). The table has the second run (`plans_corrected_repeat.jsonl`); the choices are the same.

### The price of DRAM-backed networks, corrected afterwards (2026-12-25)

The planner now counts the network's own work ([ssafpga/ddr_cost.py](../ssafpga/ddr_cost.py)). The C reference runs one
launch of 16 trajectories, 0.2 to 1 s on these requests, and counts proposals, proposals from non-resident blocks,
propensity updates and barriers. Each has a cost fitted to [earlier board runs](w7_holdout.md). The board is not used, so
the price is the same whichever image it holds. FceRI gamma 2, the network of the two requests above, is not in the fit.

- **Fit:** with each network left out in turn, 0.82 to 1.24 of the measured board time. Four longer runs that were not
  used: 0.89 to 1.32.
- **The five DRAM-backed requests planned again** (planning only, compared with the times measured above): all 15
  choices are the best measured plan, with the board's idle power left out or counted. The board alone, measured over predicted: 1.00 to 1.01 on BCR, 0.74 and 0.76 on
  FceRI (was 16 and 5). CPU + board on FceRI to T = 5 is still predicted 1.7 times too short.
- This is a check on known requests, not a new test: the table above stands as measured, and the two FceRI requests can
  no longer count as requests that no correction used.
- **Cost:** planning takes 0.2 to 1 s longer here, up to about 6 s when one launch takes the C reference more than 3 s.

### Two new requests for the corrected price (2026-12-25)

Group C (`ddr --parts plans --group C`, supervisor of 036458d, rows `plans_groupC*.jsonl`): FceRI at two end times at
which it had never been run, fixed before any plan or run. Same procedure as above. Plans that are best with the board's
idle power (14.5 W) counted were measured as well. Medians of three rounds; J above idle, in brackets with the board's
whole 12 V input:

| Request | Plan | Predicted | Measured | Energy |
|---|---|---:|---:|---:|
| T = 3, 1,024 | CPU (JumpProcesses) + board | 0.77 s | 0.64 s | 61 J (71 J) |
| | CPU (JumpProcesses) | 0.83 s | 0.74 s | 71 J |
| | board | 2.5 s | 2.4 s | 0.82 J (35 J) |
| | CPU (RSSA) | 2.2 s | 2.3 s | 253 J |
| T = 30, 256 | CPU (JumpProcesses) | 1.34 s | 1.34 s | 182 J |
| | CPU (RSSA) | 6.3 s | 6.2 s | 710 J |
| | board | 27 s | 24 s | 18 J (362 J) |

- **Choices:** 6 of 6 are the best measured plan with energy above idle, and 6 of 6 with the board's whole input counted.
  T = 3: CPU + board, board, board for speed only, balanced, energy only; with the whole input CPU + board, CPU + board,
  board. T = 30: CPU, CPU, board; with the whole input the CPU each time.
- **Time:** measured over predicted 0.82 to 1.04 for all seven plans, 0.94 and 0.89 for the board alone.
- **Energy:** measured over predicted 0.65 to 1.28 above idle, 0.69 to 1.09 with the board's whole input.
- **Scatter:** the first round of CPU + board at T = 3 took 0.91 s, longer than the CPU alone (0.74 s); the other two took
  0.63 and 0.64 s. After the first window at T = 30 the PC's idle power read 29 W once (about 7 W otherwise), which lowers
  that round's RSSA energy (654 J against 710 and 721 J). Nothing was repeated or left out, and Julia did not crash.
- One network at two more end times: this tests the price on new work, not on a new network.
