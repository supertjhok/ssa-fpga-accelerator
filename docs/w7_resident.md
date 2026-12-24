# W7 v37 multi-model residency and incremental rate updates

On the ZC706 over 10G, switching to the 58,276-reaction FcεRI model
took **1.020 s including simulation**, down from 1.177 s on v36.
Changing two rates and running another ensemble took **1.016 s**, down
from 1.223 s. The ARM kept the original model available for subsequent
trials. The smaller workloads saw little consistent change.

[Paired results and controls](../study/results/w7_resident_board.json) ·
[Capacity and calibration](../study/results/w7_resident_bringup.json) ·
[Eviction checks](../study/results/w7_resident_checks.json) ·
[Runner](../study/w7_resident_board.py) ·
[ARM implementation](../stage3/arm/ssab_resident.h) ·
[Published models and volume laws](w7_volume.md)

## End-to-end results for prepared plans

Each cell gives **seconds / million accepted events per second**.
The switch column includes activating a different original model and
running its ensemble. The rate column includes deriving an edited plan
from that original, submitting it and running another ensemble. v36
uses full staging for both operations. v37 selects the parked original
and sends two rate edits for the next run.

| Model | Switch v36 | Switch v37 | Two rates v36 | Two rates v37 |
|---|---:|---:|---:|---:|
| EGFR | 0.9692 / 17.339* | 0.5889 / 28.537 | 0.5802 / 28.962 | 0.5655 / 29.715 |
| FcεRI Gamma 2 | 1.1773 / 0.757 | 1.0201 / 0.874 | 1.2227 / 0.753 | 1.0155 / 0.906 |
| ST | 2.7552 / 9.059 | 2.7550 / 9.060 | 2.7459 / 9.091 | 2.7487 / 9.082 |
| Lu | 0.2275 / 9.049 | 0.2287 / 9.004 | 0.2262 / 9.098 | 0.6297 / 3.269* |
| Jia | 0.1317 / 0.506 | 0.1366 / 0.487 | 0.1076 / 0.619 | 0.1082 / 0.615 |

\* One v36 EGFR switch included DRAM recalibration (1.370 s versus
0.568 s on the other pass). One v37 Lu trial included a thermal discard
and replay (1.028 s versus 0.231 s). Both are included. To isolate these
effects we also ran the following controls on v37. None of these controls
reported recalibration or replay.

| v37 control | Forced full upload | Reuse | Time saved |
|---|---:|---:|---:|
| EGFR switch | 0.5994 s | 0.5636 s | 35.8 ms |
| FcεRI switch | 1.1811 s | 1.0238 s | 157.2 ms |
| Lu two-rate edit | 0.2347 s | 0.2276 s | 7.1 ms |

The switch controls ran full, switched, switched and full with a different
model activated before each observation. The Lu control used two fresh
parameter vectors, each patched and then fully uploaded after restoring
and exercising its parent. Two timing observations per method give
limited evidence for small differences.

### Where the savings came from

For FcεRI, staging a different model fell from 159.5 to 1.9 ms.
FPGA setup still took about 146 ms after a switch. For a rate change,
staging fell from 157.6 to 7.7 ms and setup from 148.1 to 90.1 ms.
Host rate conversion took about 4.3 ms on v37. One edited rate was
at packed index 58,138, so the current PL DRAM writer still had to
republish nearly the full descriptor prefix. A writer that accepts
arbitrary start addresses could reduce this remaining cost.

Across each five-model pass, the ten measured operations transferred
1,162,140 model payload words on v36. v37 used 80 rate-update words
plus ten seven-word activation requests. These counts exclude command
framing, trajectory requests and replies, and initial staging. The
execution engine still runs the same number of trajectories.

### Protocol and validation

The experiment models an optimization loop holding five prepared
Python plans. Initial compilation and staging are timed separately
under `initial`. Preparing the five plans took 1.00–1.03 s and staging
them took 0.18–0.21 s per pass. The measured loop includes host rate
conversion, model activation or upload, 10G transport, setup, execution,
readback and endpoint reduction. Image activation, parsing and fixed-point
C replay are outside the loop. These timings differ in scope from the
[v36 compilation benchmark](w7_compiled.md).

Each model uses its previous repeat-use interval count, with 32 for ST
and one for the other four. Each signalling ensemble has 96 trajectories
and each growth ensemble has 4,096. The forward pass increases two
positive rates by 2.5% and the reverse pass decreases them by 2.5%.
The runner picks the most active initially enabled varying channel
(or the first eligible channel in a tie) and the last other positive
rate in packed order. These controlled perturbations test rate updates
on the published networks. They are not parameter estimates.
Both versions use identical rate vectors and seeds within a pass.
The table averages elapsed time and divides summed events by summed time.

The 40 main ensembles covered 67,840 trajectories including repeats.
Every group passed C replay. Both versions matched on rate words
through the model identity, interval counts, accepted events, proposals,
updates, endpoint statistics and final population hashes. The original
networks reproduced the prior v36 repeat digests. The 12 control
ensembles added 17,152 trajectories. The paired runs recorded no UDP
retries on staging or trajectory commands.

## Running parameter trials

With server 37 active and an open 10G link, keep the baseline plan in
Python and derive independent versions as needed.

```python
from ssafpga import ddr, images, w7_envelope

base = w7_envelope.compile_model(model, horizon, laws, variant=images.W7_DDR_RESIDENT)
ddr.upload(link, base.program)
trial = base.with_rates({reaction_index: new_count_rate})
info = ddr.upload(link, trial.program)
results = trial.run_groups(link, seeds)
ddr.upload(link, base.program)  # return to the original
```

Keys are zero-based reaction indices in the original network. Values
are absolute stochastic count-rate constants at time zero, in the
same units as the network's `c` field. The compiler applies the original
horizon scaling, volume maximum and multiplicity factors. It retains the
layout, numeric format, bounds policy and volume classes. Fixed interval
counts stay fixed. Automatic selection uses the new payload's history.
An edit that rounds to the existing representation returns the same plan.
Use a fresh compilation for topology, initial-state, horizon or volume-law
changes, or to reconsider the layout and bounds policy. An unrepresentable
rate raises an error. An edit starts a new ensemble from the initial state.

### Residency and transfer behavior

* **Active** means the ticket, word count and 128-bit payload tag already
  match the selected slot. Compatible warm setup state is retained.
* **Switched** selects a matching parked slot. The ARM points to that
  slot and invalidates the previous model's setup state. The next run
  rebuilds FPGA tables. Sixteen packed models share one execution engine.
* **Patched** means the target was absent and the parent was present.
  The host sends a 12-word header and two words per changed reaction,
  sorted in packed order. The ARM copies the parent to another PS DDR
  slot, retaining the original. With compatible active tables the ARM
  removes old masses before adding replacements and marks affected
  blocks. If the parent is parked or the schedule was segmented, the
  next launch reinitializes setup from the edited words.
* **Uploaded** stages the full model when neither version is available,
  the edit list exceeds the command mailbox, or the caller requests
  `ddr.upload(link, program, force=True)`.

The seven-word activation command is additional to the payload sizes
reported in `info["words"]`. All timings include the activation check.
The ARM compares the model identity again at launch. An incomplete upload
cannot be activated. Slot replacement uses least recent use and protects
the parent while copying. The pool reserves 34.2 MiB of PS DDR starting
at `0x03000000`, between the command and result areas. It persists across
host sessions while the ARM server runs. Rebooting or loading another
image clears the directory. The [v36 disk cache](w7_compiled.md) remains
available for the baseline plans.

The FPGA bitstream is identical to v36. The full-capacity check passed
at 61,440 reactions, 4,096 species, 245,760 edges, 128 blocks and 16
trajectory slots. The separate eviction test used 17 versions, checked
recovery after a miss, rejected six altered identity fields and verified
edits to parked and active sources with fixed-point C replay.

## Reproduction

Use a dedicated ZC706, the published network files, the verified v33
bitstream archive and the C mirror. Loading images and testing eviction
replace existing board state. Use a fresh benchmark directory.

```powershell
./stage3/arm/build_ssab.ps1 -Resident
python stage3/run_w7_ddr.py --compiled --load --slots 16 --repeats 1
python study/w7_resident_board.py --run 36 --order forward
python study/w7_resident_board.py --run 36 --order reverse
python stage3/run_w7_ddr.py --resident --load --check-capacity --slots 16 --repeats 1
python study/w7_resident_board.py --check-pool
python study/w7_resident_board.py --run 37 --order reverse
python study/w7_resident_board.py --run 37 --order forward
python study/w7_resident_board.py --control
python study/w7_resident_board.py
```
