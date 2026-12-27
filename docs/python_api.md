# Python API

Install with `python -m pip install -e .` in a checkout. The package uses the compiler
and stage code in place. The CPU engines must be compiled once. See the
[installation guide](user_guide.md#2-install), which also covers the optional engines.

## Run an ensemble

```python
from ssafpga import Model, Preferences, run

if __name__ == "__main__":
    m = Model.load("stage1/tests/models/decay.net")
    prefs = Preferences(n=256, order=2, devices=("cpu",), threads=2, outputs=("A()",))
    result = run(m, T=1, times=(0.5, 1), prefs=prefs, seed=73)
    print(result.at(0.5)["stats"]["mean"])
    print(result.at()["se"]["mean"])
```

Use a script with a main guard for multiprocessing on Windows. The public `run`,
`Preferences`, `Plan` and `Result` are also available from [`ssafpga.supervise`](#the-supervisor-ssafpgasupervise).
`plan_only=True` permits pilots and returns a `Result` with a plan, zero production
trajectories and empty statistics. `result.at()` defaults to the last output time.
`result.to_json()` returns a dictionary. `result.provenance` records the methods used.

## Repeated ensembles

`Session` loads a path once or copies a supplied `Model`. It keeps the model,
time grid and preferences private. Create a new session for changes to
the network structure, populations, grid or preferences.

```python
from ssafpga import Session, Preferences

if __name__ == "__main__":
    job = Session("third_party/catalyst_models/BCR.net", 0.1,
                  Preferences(devices=("board",), n=16, order=2))
    for seed in (73, 79, 89):
        result = job.run(seed=seed)
        print(result.profile["analysis_s"], result.profile["baseline"])
```

For a parameter sweep on a plain BioNetGen `.net` file, call
`job.update_rates({index: c})` between runs. Indices are zero-based in
input order. Values are absolute stochastic constants multiplying
combinations of reactants. Edits accumulate until changed again. This
updates individual reactions, leaving named parameters and other
reactions unchanged. Reusing a seed restarts the same random streams
from the original counts.

```python
with Session("third_party/catalyst_models/BCR.net", 0.1,
             Preferences(devices=("board",), n=16, order=2)) as job:
    baseline = job.run(seed=73)
    job.update_rates({0: 0.01})
    point = job.run(seed=73)
    print(point.chunks[0]["w7"]["uploads"])
```

A compiled v21–v26 W7 session preserves the reaction permutation and
the initial partition. v22 through v26 can send one indexed update per changed rate
in a single mailbox job. An incompatible or missing base requires the
full packed model. For fixed-size W7-only sweeps the previous point's
event count may supply a latency estimate, labeled `previous W7 rate point`.
Results always come from a fresh simulation. A new session recomputes
the initial layout if the kinetic regime changes substantially.

Use distinct seeds for independent ensembles. The session reuses model
metadata, successful advisory MFK estimates and the compiled W7 program.
It checks current device availability, learned rates and residency each
time. A board model ticket mismatch causes a new upload. The session
serializes calls. `await job.run_async(seed=79)` runs on a worker thread
so an asyncio application can process the previous result. Cancelling a
wait does not stop an active board command. Use one owner for the board.

When W7 DDR is the only eligible engine, the supervisor can reuse a measured
event count from a matching model, image and width for the advisory cost
estimate. `result.profile["event_hint_source"]` identifies `"W7 log"` or
`"MFK"` when this estimate is available. Partitioning and exact simulation
still use the same compiled model. See the [v19 comparison](w7_ddr_prefetch.md#separate-supervisor-measurement).

`Preferences(metering="cached")` is the default. CPU and GPU energy
counters are read on every measured run. An idle sample lasts 1.5 s and
can be reused for 60 s within the same process. `"fresh"` repeats the
sample each time. Use this for controlled energy comparisons. `"off"`
skips host metering, including the initial delay. Check `profile["baseline"]`, `profile["baseline_age_s"]`
and `profile["meter_s"]` for the source, age and setup time.

### Measuring ZC706 input energy

Install `python -m pip install -e ".[meter]"`. With the board alone on CH1 of
a USB GPP-3323, a metered session can run independently of host metering.

```python
from ssafpga import Preferences, Session

prefs = Preferences(devices=("board",), board_meter="auto", metering="off",
                    n=1024, order=2)
job = Session("stage3/build/w7_memory_cases/decay60.net", .02, prefs)
result = job.run(seed=73)
e = result.energy
print(e["board_gross_J"], e["board_W"], e["board_samples"])
if e["board_J_per_event"] is not None and not e["board_coarse"]:
    print(e["board_J_per_event"] * 1e9, "nJ per accepted reaction")
```

Generate the example inputs with `python stage3/w7_memory_cases.py` first.
`"auto"` requires exactly one matching USB serial port. A port name such
as `"COM4"` selects a specific device. The reader verifies the model and
enabled channel, polls voltage, current and power, then releases remote
control without changing the outputs. An explicit meter request fails on a
connection or reading error. Planning alone and CPU/GPU-only plans leave
the port closed. The default `None` retains `board_predicted_J`.

`board_window_s` equals `result.wall_s`. It includes dispatch, transfers,
validation and fallback work. `board_events` counts accepted board reactions
across that work, excluding CPU/GPU events and voxel diffusion draws.
For a mixed run the board's idle time during other work is included.
`board_meter_setup_s` in the profile is outside this window, as are
planning, preparation, closing the meter, final statistics and serialization.
`board_V` and `board_A` are time averages. `board_max_gap_s` reports the
longest interval intersecting the window. `board_coarse` flags windows
shorter than one second, fewer than ten in-window readings or gaps above
20% of the window. A zero-event job returns `None` for energy per event.
Energy is gross DC at CH1, including idle, independent of the planner's
`energy_basis`. See [measured v21 and v22 results](w7_ddr_burst.md).

## Inspect board resources offline

```python
from ssafpga import Model, image_inventory, partition

for image in image_inventory():
    print(image["name"], image["image_id"], image["status"])
model = Model.load("third_party/catalyst_models/BCR.net")
layout = partition(model, T=0.1)
print(layout["chosen"], layout["sizes"], layout["pins"])
```

- `image_inventory()` checks the [FPGA image store](fpga_images.md) without contacting the board. Each
  row gives the path, release name, hexadecimal image ID and status. Verified rows
  include the server version. Invalid rows include an error. Set `SSA_IMAGE_STORE`
  to change the default sibling directory `SSA_ZC706_images`.
- `partition(model, T, capacity=4096, *, slots=16, cache=True)` plans adaptive DDR residency for static
  mass action. Fetch BCR with `python stage0/fetch_third_party.py`. The planner
  compares predicted repair traffic and chooses up to five blocks for the selected DDR release.
  The [automatic DDR policy](w7_activity.md) prefers v27 or v28. Inspect
  `copy_profile` here or in the DDR entry of `result.profile["board_images"]`.
  For networks with at least 512 reactions, `reason` explains the choice and
  `classifier_s` includes `pilot_s`. The optional C activity pilot requires
  a current `build_c(lane_b=True)`. The population rule remains available
  when the pilot cannot run. A Session reuses the decision and reports the
  original timings on subsequent calls. The board
  tools expose [v25](w7_ddr_compact.md) via `--compact` and
  [v26](w7_ddr_guard.md) via `--guard`.
  The earlier proposal engines can accept up to four.
  `order` lists original zero-based reaction indices in packed order, `sizes`
  gives the length of each block, and `pins` lists resident block indices.
  `ticket` identifies the staged payload. The [layout pilot](w7_layout.md)
  stops after at most 64 accepted RK45 steps or 512 derivative evaluations.
  Inspect `pilot["prefix"]` for the integration endpoint, work counts and
  stop reason. `pilot["mode"]` distinguishes diagonal MFK from the topology
  fallback. The pilot guides packing and initial residency only. It never
  shortens the stochastic simulation. On a cache hit, `pilot["wall_s"]`
  is the original planning measurement. `cache` reports the host cache status. `decision` records
  the source of the pin choice and the estimated savings by block. Set
  `cache=False` for an independent plan. No board is needed for this call.
- For an actual DDR run, use `run(model, T=0.1, prefs=Preferences(devices=("board",), n=16))`.
  Each `board_b` entry in `result.chunks` includes a `w7` dictionary with the
  integer image ID, programming status and lane usage. DDR entries add `pins`,
  `hits`, `misses`, `proposals`, `repair`, `upload_s` and `run_s`.
  The [v13 counters](w7_ddr_auto.md) include `cache`, `pin_history`,
  `warm_tables` (groups that reused FPGA tables), `load_s`, `repair_s`
  and `cold_refreshes`. Service time is part of simulation time.
  On [v23](w7_ddr_ii2.md), [v24](w7_ddr_window.md), [v25](w7_ddr_compact.md) and [v26](w7_ddr_guard.md), each FPGA group exposes
  `result.chunks[i]["w7"]["dram"][j]["repair_cycles"]`. At 200 MHz,
  multiply cycles by 5 ns. The launch total covers issue, mandatory
  separation, CSR line waits, token waits and metadata waits. Add row
  drain and other repair cycles to recover total repair time. Credit
  blocking, pending reads without a reply and two-clock issues are
  overlapping diagnostics. Exclude them from the sum.
  On [v14](w7_ddr_hp.md), `descriptor_reads` counts 16-byte HP0 descriptor
  reads, `setup_bytes` counts the padded command stream, and `reused_lists`
  counts groups that reused its body. `cold_refreshes` is zero.
  On [v15](w7_ddr_mig.md), `descriptor_reads` counts PL DDR3 reads.
  Each group in `dram` includes its temperature samples, reset flag,
  lines written and dependency-line reads. A post-run temperature
  rejection triggers one idle reset and replay. `thermal_replay` then
  includes the rejected sample, discarded wall time and reset details.
  Use `ddr.temperature(link)`
  for a live sample or `ddr.temperature(link, recalibrate=True)` to
  recalibrate an idle v15–v26 server. Its next job repopulates PL memory.
  On an idle v26 board, `ddr.first_fault(link)` returns a decoded
  snapshot or `None`. Read it before the next hardware setup. A PL
  error 46 raises `ddr.HardwareFault`. On v26 its `context` carries
  the job ticket, seed, first stream, slot count and snapshot or a
  telemetry error. The failed job is never automatically retried.
  From [v16](w7_ddr_pipe.md), `peak_reads` gives the largest number of
  outstanding reads between the lane and memory bridge in each group.
  [v17](w7_ddr_flow.md) adds `scheduler_cycles` to each group in `dram`.
  [v18](w7_ddr_wide.md) adds `metadata_reads` for external repair records,
  `early_searches` for cold searches started during issue and `overlap_rounds`
  for rounds retiring slot zero while a previous miss is pending.
  [v19](w7_ddr_prefetch.md#counters) adds `peak_metadata_reads`,
  `mixed_reads` and `metadata_stall_cycles` to show concurrent repair
  traffic and time waiting for external records.
  See [hardware measurements](w7_design_b.md#ddr-proposal-measurements).

## Models

### `Model.load(path, **sbml_options) -> Model`

Loads a BioNetGen `.net`, or an SBML file (`.xml`, `.sbml`). The SBML options are passed to the
importer:
- `convention`: `"default"`, `"literal"` or `"copasi"`;
- `substance_units`: `"declared"`, `"item"` or `"mole"`;
- `literal`: a bool.

The importer preserves model features in `model.ir`. Inspect `features` and
`unsupported` before routing. The direct-lane `network` and `reactions` accessors
require a plain model and raise `NotPlainModel` for other features.

| Attribute | Type | |
|---|---|---|
| `name` | `str` | model name |
| `species` | `list[str]` | species names, in lane order |
| `x0` | `dict[str, int \| float]` | initial counts |
| `reactions` | `list[Reaction]` | lane channels |
| `n_species`, `n_reactions`, `max_order` | `int` | |
| `lane_size` | `(M, N)` or `None` | smallest direct lane for a plain model |
| `image` | `str` or `None` | its image, e.g. `"img_9x16x16_net"` |
| `plain` | `bool` | whether the model can be represented as static mass action |
| `board_family` | `str` or `None` | geometry hint for plain models, `direct`, `w7_array` or `w7_ddr`. The supervisor checks actual eligibility. |
| `network` | `bngnet.Network` | the underlying network (stage 0) |
| `path` | `Path` | the file it came from |

| Method | |
|---|---|
| `info() -> dict` | the summary `ssafpga info --json` prints |
| `to_sbml(out, style="stochastic", volume=1e-15) -> Path` | writes SBML Level 3; `style="deterministic"` for moles and mass-action laws |
| `compiled(count_bits=17) -> (CompiledModel, LaneConfig)` | the fixed-point form the lane runs (stage 1), for lower-level use with `ssa_model.lane_a` |

### `Reaction`

A lane channel, with propensity `c × Π C(x_i, n_i)`:

| Field | |
|---|---|
| `reactants: dict[str, int]` | species → molecules consumed |
| `products: dict[str, int]` | species → molecules produced |
| `c: float` | canonical stochastic rate constant |
| `change` (property) | net change per firing, zeros left out |

`str(reaction)` gives `"DA() + A() -> DAp()   c = 1"`.

### `IMAGES`

`{(16, 16): 9, (24, 16): 7, (32, 16): 5}` maps direct W5 geometries to lane counts.
Use `image_inventory()` to inspect all releases, including W5b, spatial and W7.

## Software simulation

```python
from ssafpga import simulate, trajectories, build_c
```

These functions run the bit-exact C model. Trajectory i uses random stream `first + i` of `seed`,
and gives the same result as the same stream on the RTL or the board. `model` may be a `Model` or a
path.

### `simulate(model, T, n=10000, seed=1, first=0, threads=None, count_bits=17) -> Ensemble`

Runs n trajectories to time T and returns the moments at T. `threads=None` uses all cores.

`Ensemble` fields:
- `model`, `T`, `trajectories`, `events`, `wall_s`;
- `mean: dict[str, float]` and `var: dict[str, float]`, per species;
- `flags: dict[str, int]`: `stalls`, `truncated_to_zero`, `negative` and `overflow`, all 0 for a
  model inside the validated formats (user guide §4).

`ens.table()` formats the mean and variance as text.

### `trajectories(model, T, n=100, seed=1, first=0, threads=None, count_bits=17) -> list[Trajectory]`

Each trajectory's end state, sorted by stream. `Trajectory` fields:
- `index`: the stream;
- `events`;
- `t_last`: time of the last event before T;
- `counts: dict[str, int]`, the state at T;
- `absorbed: bool`: no reaction could fire any more.

### `build_c(verbose=False) -> Path`

Compiles `stage1/c/lane_a.exe` with `gcc -O2 -fopenmp`.

## RTL simulation and the board

```python
from ssafpga import check_rtl, check_top, run_board
```

These wrap the stage scripts and return a `CheckResult`:
- `passed: bool`; the result is also truthy when the check passed;
- `summary`: the script's final `PASS …` or `FAIL …` line;
- `log`: the script's whole output;
- `results: dict | None`: the JSON record, for board runs with `json_out`.

`echo=True` streams the output as it runs.

Lanes can be given as `LaneSpec(model, T, seed=1, first=None)`, as tuples `(model, T[, seed[, first]])`,
or as `"MODEL:T[:SEED[:FIRST]]"` strings. `first=None` means 64 × lane index.

### `check_rtl(model, T, slots=64, seed=1, first=0, size=None, echo=False) -> CheckResult`

Runs one lane in xsim against the C model, comparing every field of every slot.
- `size=None` builds a lane for this model only.
- `size=(M, N)` or `size="auto"` builds the configurable lane of a board image.

### `check_top(lanes, size, n_lanes=None, refill=0, dma=None, echo=False) -> CheckResult`

Runs the multi-lane top in xsim through its register bus.
- `refill=N`: N more trajectories per lane.
- `dma=LOG2`: records go through the record DMA into a 2^LOG2-byte ring.

### `run_board(lanes, size, n_lanes, image=None, program=False, refill=0, dma=None, hash_only=False, power=None, pl_reset=False, timeout=None, json_out=None, echo=True, no_check=False) -> CheckResult`

This low-level JTAG diagnostic checks direct-lane records against C. For normal
10G operation use `run` with `devices=("board",)`. The diagnostic parameters follow `ssafpga board`
([command_reference.md](command_reference.md#ssafpga-board---size-m-n---lanes-l-lane)). `image`
defaults to `stage3/build/img_<n_lanes>x<M>x<N>`.

`no_check=True` skips the C-model comparison; the decoded trajectories are written to
`$SSA_ARM_WORK/run/board_traj.txt` either way.

## The supervisor (`ssafpga.supervise`)

```python
from ssafpga import Model, supervise
prefs = supervise.Preferences(accuracy=0.1, weight=0.5)        # see the table below
r = supervise.run(Model.load("model.net"), T=1.0, prefs=prefs)
print(r.report())
r.stats["skew"], r.se["skew"]                                  # arrays over r.species
```

`supervise.run(model, T, prefs=None, lattice=None, seed=1, plan_only=False, allow_board=True, verbose=True, force=None, times=None) -> Result`
analyses the model, chooses a plan and runs it. `lattice` is an `engines.Lattice` (base network, shape, per-link hop
rates); `model` is then the expanded network (`study/spatial.py`).

| `Preferences` field | Default | |
|---|---|---|
| `accuracy` | 0.0 | tolerated bias per moment, standardized; 0 = exact only |
| `weight` | 0.5 | 0 fastest .. 1 least energy |
| `order` | 4 | moments 1..order |
| `n`, `precision` | None | trajectories, or the target standard error (then n is sized from it) |
| `stopping` | None | [StopRule](stopping.md) for simultaneous exact mean precision. Supply `n` as the hard cap. |
| `mfk_ssa` | False | Select [adaptive MFK–SSA](mfk_hybrid.md) with a positive accuracy limit and [cost-based exact validation](v19_execution.md). |
| `mfk_device` | "cpu" | Set `"gpu"` with `mfk_ssa=True` for [CUDA hybrid production](cuda_mfk.md) or `"gpu-auto"` for a [CUDA-only exact versus checked decision](../ssafpga/gpu_policy.py). Include the selected device in `devices`. |
| `board_image` | "auto" | [v19 image choice](v19_board.md) for exact batches. Options are `auto`, `loaded`, `direct`, `array` and `ddr`. |
| `board_runs` | 1 | Expected calls sharing a board load. In a reusable Session, values ≥ 2 also enable [online W7 DDR partition refinement](w7_refine.md) on v27 and v28. |
| `persistent_cuda` | True | Reuse a [double CUDA IR worker](cuda_worker.md) for v19 exact calls. Use `with Session(...) as session:` or `session.close()` to release resources. |
| `deadline_s`, `energy_j` | None | hard limits |
| `deadline_p` | None | Probability, between 0 and 1, of meeting `deadline_s` that a plan must promise. See [finishing-time promises](supervisor_scope.md#86-finishing-time-promises). |
| `energy_basis` | "marginal" | or "gross" |
| `board_meter` | None | GPP-3323 CH1, `"auto"` or a USB serial port |
| `devices` | ("cpu", "gpu", "board") | |
| `threads`, `pilot_s`, `fallback_exact` | 20, 3.0, True | |
| `cpu_alternatives` | True | Consider plans with every exact CPU engine. False considers only the one with the highest rate. |
| `split_cpu_kdt`, `split_gpu_kdt` | 0.05 | Maximum initial per-face hop rate times the ordinary split step |
| `split_cpu_levels`, `split_gpu_levels` | 0 | Extra geometric startup cuts for IR lattices, integer 0 through 20 or `"auto"` |
| `board_vx_kdt`, `board_vx_levels` | 0.05, 0 | Voxel lane step in integrated diffusion time and startup cuts, 0 through 7 or `"auto"` |
| `outputs` | None | Names of species and observables to return and validate, in order, at every grid time. The default includes all values. |
| `check_stages` | 1 | Use 2 for one interim decision at half the reference budget. |
| `check_power` | None | Optional planning target between 0 and 1 for passing all comparisons when the true gaps are zero |

`Result` holds `stats` and `se` (dicts of arrays by statistic: mean, var, skew, exkurt), `species`, `n`, `plan` and
`alternatives` (`Plan`: engines, predicted time and energy, predicted bias, shares, score), `chunks` (what ran where,
with seeds and streams), `energy` (measured), `bias_check`, `profile` (the analysis), `notes`; `report()` and
`to_json()`.

### Fitting and exchanging experiments

- [ForwardModel](forward.md) maps a vector of rate constants to ensemble
  means and provides weighted residuals, a bounded fit and `model_at(theta)`
  for independent supervisor runs.
- [export_omex and load_omex](exchange.md) exchange a stochastic time course.
  `Experiment.run(prefs, seed=...)` runs its report through the supervisor.
- Use `result.save(path)` or `save_result(result, path)` and `load_result(path)`
  for [portable CSV and HDF5 files](exchange.md#portable-results).
- Inspect `result.profile["stopping"]` for the simultaneous mean intervals
  and termination reason when using a stopping rule. For a hybrid run use
  `result.profile["mfk_ssa"]` for work and `result.bias_check` for the
  independent accuracy decision.

### Checking an approximation

The supervisor uses one concurrent engine per device. An exact check can run on another device
at the same time, or reuse the original device after production. When a reaction depends on
a growing volume, the direct FPGA and its C copy use averaged rates. Such runs require a
positive tolerance. The supervisor [measures the effect of the averages](supervisor_scope.md#87-growing-cells-on-the-direct-lanes-2026-12-27)
on the model: `result.profile["window_error"]` gives its status and an upper bound per statistic.
If the bounds are within the tolerance, no separate check runs and `result.bias_check` is `None`,
although the result is not exact. Otherwise an independent exact reference is needed.

`result.bias_check` is also `None` for an exact-only run. Otherwise `decisions[stat]` follows the
same grid-major order as `result.stats[stat]`. At time index `g` and value index `i`, read
`result.bias_check["decisions"][stat][g * len(result.values) + i]`.

| Decision | Interpretation |
|---|---|
| `pass` | The estimated interval for the difference lies entirely inside the tolerance. |
| `fail` | The interval lies entirely outside the tolerance, or two observed constants differ beyond tolerance. |
| `unresolved` | The interval straddles a limit or there is insufficient evidence. |

The intervals use independent ensemble jackknife errors, the observed reference scale and
a Bonferroni-adjusted t threshold across all requested values, times and moments (nominal
family error 1%). They are approximate. Mean differences are in reference SDs and variance
differences relative to the reference variance. When that variance is zero both use absolute
units. Observed constants can reveal disagreement but cannot establish equivalence. Sparse
outputs, equal constants (including fixed initial conditions) and missing errors can leave
the whole check unresolved. A failed value takes precedence over unresolved values.
`verified` lists only statistics that passed everywhere. `detectable` is a planning estimate.

If any decision is not a pass, the supervisor reuses exact work and fills the remainder
with exact trajectories when allowed by `fallback_exact` and `fallback_max`. The check
describes the original approximation even when `fallback_used` is true. If fallback is
disabled or exceeds budget, the returned ensemble includes unverified approximate results.

### Controlling exact reference cost

Choose the outputs and number of checks before running the simulation. For example, to
study the initially occupied voxel on the growing binding lattice, use

```python
prefs = supervise.Preferences(
    accuracy=0.2, order=2, n=8192,
    outputs=("A@0", "B@0", "C@0"), check_stages=2,
    board_vx_levels="auto", split_cpu_levels="auto", split_gpu_levels="auto",
)
result = supervise.run(lattice_model, T=0.5, prefs=prefs)
print(result.report())
```

The engines still simulate the entire system. Only the requested columns enter the
precision estimate, check budget, decision and returned arrays. The scope is part
of the learned bias key. A pass here covers six comparisons at T. It says nothing
about other voxels. Use independent samples after exploratory output selection.

The default budget estimates how many samples would detect a shift in a mean
or variance. To plan for confirming agreement instead, set `check_power=0.8`.
For m comparisons and target p, the planner reserves room for the simultaneous
interval radius plus a normal quantile at 1 − (1 − p)/(2m) standard errors.
It includes uncertainty from both ensembles and uses all requested moments.
This can increase the reference budget considerably. The target is a planning
estimate under Gaussian sampling assumptions. Nonzero bias, rare counts,
estimated standard errors, uneven groups and the cap at n can reduce actual
power. This setting leaves the pass and fail criteria unchanged.

With two stages, the supervisor divides the nominal 1% family error budget equally
between the two looks. It first checks at half the planned exact count, rounded up,
or at the count already available from production if larger. A pass or a failure
stops reference collection. An unresolved check proceeds to the full budget, reusing
all exact samples. The second look can still be unresolved. The intervals remain
approximate, especially for skewed or sparse counts. The stricter threshold and
second dispatch can make two stages more expensive when early stopping is unlikely.

`plan.n_check` includes exact production work. `plan.check_time_s` and
`plan.check_energy_j` price the additional calls through the full budget.
`bias_check` records the adjusted `budget`, `looks`, `in_plan_exact_n`, `added_exact_n`,
`added_wall_s` and `check_chunks`. The time covers extra reference dispatches,
excluding initial setup, pilots and fallback. The default single check pools its
additional samples into the result. With two stages, extra samples stay separate
from production estimates unless an exact fallback reuses them.

### Refining the first CPU, CUDA or FPGA splitting step

For a lattice created with `Model.on_lattice`, use these settings to let the supervisor
choose how many extra steps to take near the start.

```python
prefs = supervise.Preferences(
    accuracy=0.1, order=2, n=20_000, devices=("cpu", "gpu"),
    split_cpu_kdt=0.0125, split_cpu_levels="auto",
    split_gpu_kdt=0.0125, split_gpu_levels="auto",
)
result = supervise.run(lattice_model, T=0.5, prefs=prefs)
print(result.plan.label(), result.profile["split_schedules"])
```

The settings configure the two splitting candidates. The planner can still choose another
method. With ordinary step h, six levels add internal cuts at h/64, h/32, h/16, h/8, h/4
and h/2. No extra output records are generated. Events, divisions and requested observations
can still shorten steps. The legacy `engines.Lattice` path does not support startup cuts.

For `"auto"`, the supervisor estimates the initial gross loss per molecule from mass-action
reactions that consume a mobile species. It uses the largest of these rates across occupied
voxels. For each engine it chooses the smallest number of levels L such that the predicted
loss over h/2ᴸ is at most 20% of the initial count, capped at 20 levels. This is a heuristic.
It ignores general rate programs, changes after startup and bursts introduced by later events.
It leaves the ordinary step size unchanged and still requires independent validation.
The profile shows the selected levels and limiting voxel and species. Integer overrides
give reproducible schedules. Use `split_cpu_levels=6` at 0.0125 for the earlier CPU study.

Rebuild from the repository root with `gcc -O3 -fopenmp study/hybrid.c -o study/hybrid.exe -lm`
and `stage0\cuda\build.bat`. Both CUDA kernels support refinement.

The voxel lane uses the same startup heuristic and applies the cuts in integrated
diffusion time. Positive levels require the [banked voxel image](voxel_lane.md#8-startup-refinement).
The supervisor excludes the engine when the chosen schedule exceeds seven levels,
32 distinct sampler tables or 512 timeline windows. It leaves the requested levels
intact so the exclusion is visible. Level zero also runs on image `0x55A10410`.

`ssafpga.moments.Moments` holds n, mean, M2, M3, M4 per value: `merge`, `merge_all`, `from_samples`,
`from_json`, and the statistics; `jackknife_se(chunks)` and `compare(a, b)` give standard errors and z-scores.

## The board over 10G Ethernet (`ssafpga.net`)

For the 10G images (`stage3/build/img_<L>x<M>x<N>_net`; [stage3/README.md](../stage3/README.md)).

- `Link(ip="169.254.241.2", timeout=0.25, tries=8, chunk=None)`: UDP requests to the board's
  mailbox, each repeated until answered. Methods: `info()` (image id, lanes, lane size),
  `write(addr, data)`, `read(addr, n)`, `words(addr, n)`.
- `bring_up(image_dir, link=None, program=True) -> dict`: resets the Zynq and loads the image
  (JTAG), starts the job server `ssajob.elf` on core 0, and waits until it answers over UDP.
- `serving(link) -> bool`: is the job server up?
- `run_job(link, prog_words, nsp, cb=17, batches=32, timeout=1800) -> JobResult`: sends a bus
  program (`encode(host.Program.ops)`) and waits for it. The result holds the status, records,
  events, the drain's and the job's time, the output words and the moments
  (`[batch, species, (n, mean, M2, M3, M4)]`).

The supervisor's board engine uses this path whenever a 10G image exists for the lane size.

## Configuration

`ssafpga.config` resolves tool paths from the `SSA_*` environment variables:
- `vivado_bin()`, `vitis_bin()`, `mingw_bin()` and `arm_work()`;
- `lane_exe()`;
- `summary()`, which is what `ssafpga config` prints.

## Example

```python
from ssafpga import Model, simulate, trajectories, check_rtl

m = Model.load("stage0/models/vilar_oscillator.net")
print(m, m.image)                               # Model('vilar_oscillator': 9 species, 16 reactions) img_9x16x16_net

ens = simulate(m, T=50, n=10000, threads=8)
print(ens.table())

ends = trajectories(m, T=50, n=10)
print([t.counts["A()"] for t in ends])

assert check_rtl("stage1/tests/models/decay.net", 5)   # xsim vs C model; needs Vivado
```

More in [examples.md](examples.md).
