# W7 v35 ARM-managed trajectory groups

The ZC706 now accepts up to 256 independent groups in one 10G job. The
ARM schedules them on the same 16-slot FPGA engine used by v34. On the
five-model first-use panel this cut job submissions from 530 to 12 and
elapsed time from **6.852 to 5.863 s**. Lu and Jia account for 0.928 s
of the 0.989 s saved. The 58,276-reaction FcεRI case saw little change.

[Measurements](../study/results/w7_groups_board.json) ·
[Capacity and calibration](../study/results/w7_groups_bringup.json) ·
[Benchmark](../study/w7_groups_board.py) ·
[ARM](../stage3/arm/ssab_groups.h) ·
[Python](../ssafpga/w7_groups.py) ·
[Published sources and volume laws](w7_volume.md)

## Board results

Each performance cell is **end-to-end seconds / million accepted events
per second**. v34 uses the [current interval selector](w7_intervals.md)
and sends one group per job. Both versions use the same model upload
and adaptive policy. First use starts without history and includes every
interval probe. Repeat use starts with independent counter history.

| Model | Reactions | Trajectories | First use v34 | First use v35 | Repeat v34 | Repeat v35 |
|---|---:|---:|---:|---:|---:|---:|
| EGFR | 3,749 | 96 | 0.6276 / 26.777 | 0.6101 / 27.544 | 0.6244 / 26.915 | 0.6055 / 27.754 |
| FcεRI Gamma 2 | 58,276 | 96 | 1.8360 / 0.486 | 1.8336 / 0.486 | 2.3763 / 0.375* | 1.8226 / 0.489 |
| ST | 354 | 96 | 3.0894 / 8.080 | 3.0485 / 8.188 | 2.8636 / 8.716 | 2.7666 / 9.022 |
| Lu | 5 | 4,096 | 0.6477 / 3.179 | 0.2450 / 8.403 | 0.6650 / 3.097 | 0.2450 / 8.404 |
| Jia | 4 | 4,096 | 0.6510 / 0.102 | 0.1253 / 0.532 | 0.6460 / 0.103 | 0.1219 / 0.546 |

\* One v34 FcεRI repeat discarded and replayed the job for seed 9013
after thermal drift. We retain both observations (2.884 and 1.869 s).
The corresponding v35 times were 1.816 and 1.829 s. A separate v35
control ran serial, batched, batched and serial using the same history
and seeds. The two serial jobs averaged 1.792 s per ensemble and the
batched ones averaged 1.772 s, a difference of 1.1%. The apparent
1.30× two-pass ratio is not a reliable estimate of the batching gain.

Across all five repeat workloads the two-pass totals were 7.175 and
5.562 s including the replay. The reverse pass had no replay and took
6.656 and 5.560 s respectively. With only two timing passes, small
percent changes are descriptive. Each pass reuses the same seeds.

### Where the time went

| Model | Jobs v34 | Jobs v35 first / repeat | Repeat FPGA time v34 / v35 (s) | Repeat accepted events |
|---|---:|---:|---:|---:|
| EGFR | 6 | 2 / 1 | 0.5282 / 0.5282 | 16,805,797 |
| FcεRI Gamma 2 | 6 | 2 / 1 | 0.7875 / 0.7875 | 891,538 |
| ST | 6 | 4 / 1 | 2.5502 / 2.5502 | 24,959,459 |
| Lu | 256 | 2 / 1 | 0.1323 / 0.1323 | 2,059,065 |
| Jia | 256 | 2 / 1 | 0.0119 / 0.0119 | 66,604 |

Jobs count successful trajectory submissions, excluding uploads and
discarded attempts. Device time sums the returned engine timers. With
history, eliminating 255 round trips and repeated command construction
saved 0.420 s on Lu and 0.524 s on Jia. FcεRI still spends about 0.62 s
compiling, 0.15 s in setup and 0.79 s executing on v35. A useful next
target for that network is reusing the compiled layout and descriptors
across ensembles.

### Method and checks

The three signalling cases use the same controlled volume perturbations
on published networks as earlier W7 experiments. Lu and Jia use published
growth laws up to the first division or replication boundary. Each group
has 16 slots. ST ran 1, 16, 32, 32, 32 and 32 intervals on first use,
then 32 throughout with history. All other models used one interval.

Each timing begins with a parsed model, open link and idle server. It
includes uncached compilation, layout, model upload, selection, history
I/O, command construction, 10G UDP, ARM and FPGA execution, readback
and host reduction. Parsing, image changes, hashing and C verification
are outside the timer. Image bring-up took 66.6 s for v34 and 67.4 s
for v35. Each repeat experiment starts from its own three prior groups
(seeds 36071, 36073 and 36083), recorded separately under `training`.
An ordinary first ensemble collects history as it runs.

The second pass reverses model and mode order. Each cell reports the
arithmetic mean time and total accepted events divided by total time.
Across 40 timed ensembles, all 67,840 trajectories including repeats
passed fixed-point C replay. Matching runs had identical interval
sequences, events, proposals, updates and final population hashes.
The six selected endpoint means were within 1.27 combined standard
errors of the [continuous references](w7_boundary.md). These checks
cover the chosen endpoints and the discrete implementation. They do
not establish distributional equivalence. No timed ensemble reported
a UDP retry.

## Protocol and API

v35 uses the byte-identical v34 bitstream (ID `0x55CB0101`) with ARM
server 35. The board passed the static capacity check at 61,440 reactions,
4,096 species, 245,760 dependency edges, 128 blocks and 16 slots, along
with PL DRAM recalibration and restore checks. The model, rates, volume
classes, bounds, seed list, stream offset and schedule are runtime inputs.

The host runs each undecided interval probe separately until the next
choice is stable. It sends one ordinary thinning or segmented command
plus the first 128-bit stream state of each further group. The ARM derives
the remaining slot and interval streams using the same xoroshiro jump
as the host. Each group starts from the initial populations. Grouping
does not change the FPGA arithmetic or add concurrent lanes.

The request size is capped by the command mailbox. If only a single
group fits, the host uses the regular command. Before another group
starts, the ARM reserves space for a dense response. It returns complete
groups in seed order, with per-group lengths, events, times and results.
The host checks totals and resumes at the first unreturned seed. A
separate short EGFR check with 256 groups and stream offset 123 returned
155 and 101 groups, all verified. An explicit thermal discard allows
one retry of the current request after recalibration. A timeout or
malformed reply raises an error.

With server 35 loaded and an open link, use the following Python API.

```python
from ssafpga import ddr, images, w7_envelope

plan = w7_envelope.compile_model(model, horizon, laws, variant=images.W7_DDR_GROUPS)
ddr.upload(link, plan.program)
results = plan.run_groups(link, seeds, slots=16, first=0, batch_size=256)
for row, populations in results:
    plan.verify(row, populations)  # optional C replay outside the timer
```

Use distinct seeds for independent groups. The return value contains
one pair per seed. For batched transfers the first row reports
`batch_wall_s` and `batch_job_s` for the whole submission. Each row has
its own `device_s`. Use `batch_size=1` to isolate serial operation. The
default compiler target remains v34, where `run_groups` runs serially.

## Reproduction

Use an empty benchmark directory, the existing published model files,
the C mirror and the verified v33 bitstream archive. Run from the project
root with the board connected over 10G.

```powershell
./stage3/arm/build_ssab.ps1 -Groups
python stage3/run_w7_ddr.py --envelope --load --slots 16 --repeats 1
python study/w7_groups_board.py --run 34 --order forward
python study/w7_groups_board.py --run 34 --order reverse
python stage3/run_w7_ddr.py --groups --load --check-capacity --slots 16 --repeats 1
python study/w7_groups_board.py --run 35 --order reverse
python study/w7_groups_board.py --run 35 --order forward
python study/w7_groups_board.py --control
python study/w7_groups_board.py
```
