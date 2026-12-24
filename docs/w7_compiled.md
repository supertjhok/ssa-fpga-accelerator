# W7 v36 persistent compiled models and descriptor reuse

On the ZC706 over 10G, the five repeat ensembles took **4.645 s on v36
versus 5.520 s on v35** when each requested model was already resident.
The largest gain was on the 58,276-reaction FcεRI Gamma 2 network.
After a Python restart and forced displacement from the board, the
panel took 5.191 s. First use adds cache creation costs.

[Measurements and counters](../study/results/w7_compiled_board.json) ·
[Board checks](../study/results/w7_compiled_bringup.json) ·
[Runner](../study/w7_compiled_board.py) ·
[Host cache](../ssafpga/w7_compiled.py) ·
[ARM server](../stage3/arm/ssab_ddr.h) ·
[Models and sources](w7_volume.md)

## Repeat use

Cells show **end-to-end seconds / million accepted events per second**.
All three columns start with the same interval choices. The v35 control
recompiles and uploads. The resident v36 run uses the compiled file,
recently decoded channels and an identical staged model. The restart
column uses the persistent files in a fresh process with a different
model staged, so it includes decoding, the failed residency check and
the full upload.

| Model | v35 | v36 resident | Speedup | v36 restart and reupload |
|---|---:|---:|---:|---:|
| EGFR | 0.6086 / 27.614 | 0.5700 / 29.484 | 1.068× | 0.6212 / 27.055 |
| FcεRI Gamma 2 | 1.7756 / 0.502 | 0.9733 / 0.916 | 1.824× | 1.4260 / 0.625 |
| ST | 2.7700 / 9.011 | 2.7576 / 9.051 | 1.005× | 2.7602 / 9.043 |
| Lu | 0.2418 / 8.516 | 0.2290 / 8.993 | 1.056× | 0.2364 / 8.708 |
| Jia | 0.1237 / 0.539 | 0.1153 / 0.578 | 1.073× | 0.1472 / 0.453 |
| All five | 5.5196 / 8.113 | 4.6451 / 9.641 | 1.188× | 5.1910 / 8.627 |

FcεRI accounted for 0.802 s of the 0.875 s saved. Its two resident runs
took 0.975 and 0.972 s. The FPGA computation time stayed near 0.787 s.
The smaller networks show modest or mixed effects. ST spends about
2.55 seconds in the FPGA and still updates tables across 32 intervals.
After restart, EGFR and Jia were slower than v35 in this sample.

| FcεRI component (ms) | v35 | v36 resident | v36 restart |
|---|---:|---:|---:|
| Compile or restore | 574.2 | 59.6 | 208.2 |
| Model upload or probe | 177.2 | 0.9 | 196.4 |
| Device setup | 147.9 | 42.2 | 148.3 |
| Device execution | 787.5 | 787.5 | 787.5 |

These components omit other host and transfer time. All ten resident
trials skipped staging. FcεRI avoided 11 chunks each time. For the four
single-interval workloads, the ARM reported warm tables and a reused
restore list on the first group of each resident trial. None of those
first groups reported warm tables after displacement.

## First use

Both versions start without selector history. v36 also starts without
a compiled file for the model. The timer includes hashing, creating the
cache, the full upload and learning the interval schedule.

| Model | v35 seconds / M events/s | v36 seconds / M events/s |
|---|---:|---:|
| EGFR | 0.6475 / 25.955 | 0.6364 / 26.406 |
| FcεRI Gamma 2 | 1.7880 / 0.499 | 1.8874 / 0.472 |
| ST | 3.0569 / 8.165 | 3.0477 / 8.190 |
| Lu | 0.2467 / 8.347 | 0.2655 / 7.756 |
| Jia | 0.1629 / 0.409 | 0.5338 / 0.125 |
| All five | 5.9019 / 7.588 | 6.3708 / 7.030 |

One Jia v36 trial included PL DRAM recalibration and took 0.945 s.
The other took 0.122 s. Both remain in the table. A separate eight-run
control alternated cache settings on the same v36 firmware with fresh
histories and no recalibrations. Median first-use time was 122.3 ms
with caching disabled and 125.7 ms with a new entry. On FcεRI the first
use cost about 99 ms more overall, recovered on the next repeat in both
tested reuse scenarios.

## Measurement and validation

These are the same [v35 experiments](w7_groups.md) on three published
signalling networks with prescribed volume perturbations (96 trajectories
each) and two published growth models before discrete cell-cycle events
(4,096 each). Two passes used the same seeds in opposite model orders.
Each cell uses the mean elapsed time and summed events divided by summed
time. The aggregate sums the five independent ensembles. There is no
assumption that five models reside on the board simultaneously. With
only two timing passes, small differences should be interpreted cautiously.

Timing starts with a parsed model, an open link and an idle server. It
covers compilation or restoration, layout, cache and history I/O, upload
or probe, interval selection, batched 10G commands, execution, readback
and reduction. Parsing, process startup, image loading, preparing prior
history, deliberate eviction and C verification are outside the timer.
Image bring-up took 85.0 s for v35 and 74.0 s for v36. Three separately
timed groups with disjoint seeds supplied repeat history for each model
and pass. The first-use measurements need no prior training.

All 84,800 trajectories in 50 main timed ensembles passed fixed-point
C replay. The audit matched model tickets, interval choices, events,
proposals, updates, means and final population hashes across versions
within each policy. No main run reported a thermal replay or a UDP retry
on the trajectory calls. The six selected endpoint means were within
1.27 combined standard errors of the [continuous references](w7_boundary.md).
This checks selected observables and implementation consistency. It does
not establish distributional equivalence.

## What is cached

The FPGA runs the same fully programmable W7 engine as v35. The bitstream
is byte-identical (ID `0x55CB0101`). ARM server 36 adds a read-only
residency check. The static 10G capacity test covered 61,440 reactions,
4,096 species, 245,760 dependency edges, 128 blocks and 16 slots. The
largest changing-volume workload had 58,276 reactions and 3,744 species.

- **Persistent host files.** The key covers ordered reaction data, rates,
  initial counts, horizon, block capacity, requested bounds policy, volume
  law assignments, server version and compiler sources. Each entry holds
  the packed model, layout and permutation, numeric formats, selected
  bounds, class map and inverse-rate tables. Separate files hold the local
  factors and tables for each requested interval count. Seeds and results
  are never cached. The selector keeps its own [counter history](w7_intervals.md).
- **Host process.** Two recent packed channel arrays can reuse immutable
  decoded records. Each reconstructed program gets its own mutable
  containers. New Python processes rebuild the channel records from disk.
- **Board.** A compiled hit sends a seven-word probe with the model ticket,
  length and 128-bit payload tag. A mismatch triggers full staging. Each
  launch independently validates the ticket and tag. The board holds
  one staged model and its eligible setup state until replacement or
  reset. The single-interval path can reuse warm tables and a compatible
  restore list. The segmented path still rebuilds state at group boundaries.
  On the board, changing a volume law with identical packed model words
  invalidated warm tables. Altering any of the six probe fields gave a miss.

Files contain checksummed data and use atomic replacement. A missing or
damaged file falls back to compilation. An unwritable store leaves the
compiled job usable. The cache assumes a trusted local directory.

## Using the cache

With the v36 image active and a 10G link open, compile with the following
Python API. The same model can be submitted again in a new process.

```python
from ssafpga import ddr, images, w7_envelope

plan = w7_envelope.compile_model(model, horizon, laws, variant=images.W7_DDR_COMPILED)
upload = ddr.upload(link, plan.program)
print(plan.program.cache_status, upload["chunks"])
results = plan.run_groups(link, seeds)
```

The default envelope compiler target remains v34. Selecting v36 enables
the compiled cache. Set `cache=False` to disable it or pass a directory
for an isolated store. Set `history=False` separately to disable interval
feedback. `SSA_MODEL_CACHE` selects the default base directory. The value
`off` disables compiled caching and default history. A hit with zero upload
chunks means the model was already staged. It still requires a probe,
per-ensemble commands, simulation, readback and reduction.

## Reproduction

Use a fresh benchmark directory, the existing published models and C
mirror, and a verified v33 bitstream archive. Each restart command must
run in a new process. The runner stages a different model before measuring
a displaced cache hit. It records training time separately.

```powershell
./stage3/arm/build_ssab.ps1 -Compiled
python stage3/run_w7_ddr.py --groups --load --slots 16 --repeats 1
python study/w7_compiled_board.py --run 35 --order forward
python study/w7_compiled_board.py --run 35 --order reverse
python stage3/run_w7_ddr.py --compiled --load --check-capacity --slots 16 --repeats 1
python study/w7_compiled_board.py --run 36 --order reverse
python study/w7_compiled_board.py --run 36 --order reverse --restart
python study/w7_compiled_board.py --run 36 --order forward
python study/w7_compiled_board.py --run 36 --order forward --restart
python study/w7_compiled_board.py --control
python study/w7_compiled_board.py
```
