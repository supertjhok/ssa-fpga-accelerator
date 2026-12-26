# Command reference

Contents:
1. [The `ssafpga` command](#1-the-ssafpga-command)
2. [Stage scripts](#2-stage-scripts), the tools `ssafpga` wraps, plus the study and baseline tools
3. [Build flows](#3-build-flows) (Vivado, Vitis)
4. [The C model `lane_a.exe`](#4-the-c-model-lane_aexe)
5. [Environment variables](#5-environment-variables)

Paths are relative to the repository root. Every Python script prints its full help with `--help`.

## 1. The `ssafpga` command

Installed by `pip install -e .`; `python -m ssafpga` works without installing, from the repository
root.

### Model arguments

`MODEL` is a BioNetGen `.net` or an SBML `.xml`/`.sbml` file. The commands that read a model take two
SBML options:

| Option | Meaning |
|---|---|
| `--convention default\|literal\|copasi` | How a kinetic law maps to a propensity. `default`: taken literally, except that `k*A^2` for `2A → …` is read as mass action. `literal`: always literally. `copasi`: COPASI's multiplicity correction on every law. |
| `--substance-units declared\|item\|mole` | Override the substance unit the amounts are in. |

Lane specs, used by `check-top` and `board`, are one argument per lane, `MODEL:T[:SEED[:FIRST]]`.
The default seed is 1; the default first stream is 64 × lane index. A drive letter in the path is
allowed (`C:/m.net:5`).

### `ssafpga info MODEL`

Displays counts, features, unsupported constructs and a board geometry hint.
For plain models it also lists canonical reactions. Use `supervise` to check
actual eligibility. The text preview limits counts to 20 and shortens reaction
lists longer than 40 to the first 20.

| Option | Effect |
|---|---|
| `--all` | Show every initial count and plain reaction |
| `--json` | Print all counts, model metadata and `reactions_list`, which is null for non-plain models |

### `ssafpga images`

See the [FPGA image guide](fpga_images.md) for differences and launch flags.
Check all known bundles in `SSA_IMAGE_STORE` offline. `--json` writes the inventory
to standard output. Missing optional releases are allowed. Invalid manifests,
file hashes, image IDs or firmware versions yield exit status 1.

### `ssafpga partition MODEL T`

Compile the [DDR block plan](w7_design_b.md#ddr-proposal-engine) offline.
`--capacity N` sets the reaction limit per block (1–4096, default 4096).
`--slots N` selects the stream count (1–16, default 16) for adaptive residency.
`--no-cache` bypasses both the cached layout and prior selection histogram.
The text report shows the layout, cache status, pilot mode, decision source
and up to five resident block IDs on the selected DDR release.
The predicted firing share estimates activity. The board measures the actual cache hit rate.
`--json` writes the full plan including the packed reaction order to standard output.

### `ssafpga simulate MODEL T`

Runs an ensemble to time T with the bit-exact C model.
- **Default output:** events, wall time, and a table of the mean and variance of each species at T,
  followed by any nonzero diagnostic flags.
- **With `--traj`:** a CSV with one row per trajectory. Columns: stream, events, t_last (time of the
  last event before T), absorbed (0/1), then one column per species.

| Option | Default | |
|---|---|---|
| `-n N` | 10000 | trajectories |
| `--seed S` | 1 | RNG seed |
| `--first F` | 0 | first stream: trajectory i uses stream F + i |
| `--threads K` | all | OpenMP threads |
| `--traj CSV` | | write end states to CSV (`-` for stdout) instead of moments |
| `--json` | | moments as JSON (`model, T, trajectories, events, wall_s, mean, var, flags`) |

Exit status 2 with `ssafpga: error: …` if the model cannot be loaded or `lane_a.exe` is missing.

### `ssafpga export MODEL OUT`

Writes the model as SBML Level 3.

| Option | Default | |
|---|---|---|
| `--style stochastic\|deterministic` | stochastic | stochastic: amounts in items, laws written as the propensity (`c*A*(A-1)/2`). deterministic: moles, concentrations, mass-action laws `k*[A]^2*V` (as BioNetGen and COPASI export ODE models). |
| `--volume V` | 1e-15 | compartment volume in litres (deterministic style) |

SBML ids are written as `S0, S1, …`, so species names do not survive a round trip.

### `ssafpga build-c`

Compiles `stage1/c/lane_a.c` into `stage1/c/lane_a.exe` with `gcc -O2 -fopenmp`. It uses
`$SSA_MINGW_BIN/gcc.exe` if that exists, and `gcc` from PATH otherwise. The other CPU engines, and all of them on
Linux, are compiled by hand: see the [installation guide](user_guide.md#2-install).

| Option | Effect |
|---|---|
| `--lane-b` | Build `stage1/c/lane_b.exe` instead, the software model of the large-network lanes. Some tests and board checks need it. |

### `ssafpga config`

Prints the repository path and each tool path in effect (section 5), each marked `ok` or `MISSING`.

### `ssafpga check MODEL T`

Runs one RTL lane in xsim against the C model and compares every field of every slot. It wraps
`stage2/sim.py`; the exit status is 0 on PASS.

| Option | Default | |
|---|---|---|
| `--slots K` | 64 | trajectories (slots) to run |
| `--seed S`, `--first F` | 1, 0 | streams, as for `simulate` |
| `--size M N` or `--size auto` | per-model lane | build the configurable lane of a board image (M × N, or the smallest that fits) instead of a lane for this model only |

### `ssafpga check-top --size M N LANE...`

Runs the multi-lane top in xsim, driven through its register bus. It wraps `stage2/sim_top.py`; the
exit status is 0 on PASS.

| Option | Default | |
|---|---|---|
| `--size M N` | required | lane size |
| `--lanes L` | one per spec | lanes in the top |
| `--refill N` | 0 (batch) | each lane runs N more trajectories after its 64 loaded ones; records compared in order with the C model's sequence |
| `--dma LOG2` | bus drain | records go through the record DMA into a 2^LOG2-byte ring (simulation memory) |

### `ssafpga board --size M N --lanes L LANE...`

Low-level JTAG diagnostic for direct-lane builds. It wraps `stage3/run_board.py`
and returns 0 on PASS. Use `ssafpga supervise MODEL T --devices board` to run
on the 10G server and select a saved image.

| Option | Default | |
|---|---|---|
| `--size M N`, `--lanes L` | required | match the diagnostic build. Current W5 10G images use 9, 7 or 5 lanes |
| `--image DIR` | `stage3/build/img_<L>x<M>x<N>` | holds `ssa_zc706.bit` and `ssa_zc706_ps7_init.tcl` |
| `--program` | | reset the Zynq (`rst -system`), then load the bitstream |
| `--pl-reset` | | pulse FCLK_RESET0 before the run |
| `--refill N` | 0 (batch) | trajectories per lane after the 64 loaded |
| `--dma LOG2` | bus drain | records by DMA into a 2^LOG2-byte ring at 0x1000_0000 (7 ≤ LOG2 ≤ 24) |
| `--hash` | | with `--dma`: the ARM keeps per-lane record hashes and per-slot counts only |
| `--power IDLE_S` | | log the FPGA rails on ARM core 1, after IDLE_S s of idle baseline (use ≥ 8) |
| `--timeout S` | 1800 | give up waiting for the ARM after S seconds |
| `--json FILE` | | write the run's numbers (events, board time, power) as JSON |

`stage3/run_board.py --no-check` skips the C-model comparison (production runs; the supervisor uses
it). Either way the decoded trajectories go to `$SSA_ARM_WORK/run/board_traj.txt`.

### `ssafpga supervise MODEL T`

Plans and runs an ensemble across the board, the GPU and the CPU, for your accuracy and speed/energy
preferences, then reports up to four moments of the selected outputs with standard errors, the plan, and
predicted and measured time and energy. Design: [supervisor_scope.md](supervisor_scope.md).

| Option | Default | |
|---|---|---|
| `--accuracy A` | 0 (exact only) | tolerated bias per moment: the mean in standard deviations, the variance relative, skewness and excess kurtosis absolute. Approximate methods are considered only when A > 0, and are checked against exact trajectories |
| `--weight W` | 0.5 | 0 = fastest, 1 = least energy |
| `--order K` | 4 | moments 1..K (mean, variance, skewness, excess kurtosis) |
| `-n N` | from `--precision`, else 10000 | trajectories |
| `--precision P` | accuracy / 2 | target standard error, in the units of `--accuracy` |
| `--mfk-ssa` | off | Select [adaptive MFK–SSA](mfk_hybrid.md). Requires `--accuracy` above zero. |
| `--mfk-device cpu/gpu/gpu-auto` | cpu | Choose the production device for `--mfk-ssa`. The [CUDA prototype](cuda_mfk.md) requires a small mass-action model and GPU permission. [gpu-auto](../ssafpga/gpu_policy.py) selects between exact and checked CUDA for fixed n. |
| `--board-image` | auto | [v19 board family](v19_board.md). Choose auto, loaded, direct, array or ddr. |
| `--board-runs` | 1 | Expected calls sharing one load when ranking v19 images. |
| `--stop-atol A` | off | [Simultaneous absolute tolerance](stopping.md) for bounded exact means on CPU, GPU or ZC706. Requires a cap `-n N`. |
| `--no-persistent-cuda` | off | Start a separate double CUDA IR process for each v19 exact batch. See [worker setup](cuda_worker.md). |
| `--stop-batch B`, `--confidence P` | 256, 0.95 | First batch and joint coverage for stopping |
| `--stop-bounds LOW HIGH` | inferred for non-increasing total populations | Known support for every requested count, including rare outcomes |
| `--csv FILE.csv`, `--hdf5 FILE.h5` | unset | Write a completed [portable result](exchange.md#portable-results). HDF5 requires the `hdf5` extra. |
| `--deadline S`, `--energy J` | | hard limits |
| `--deadline-p P` | unset | Accept only plans that can promise `--deadline` with probability P, e.g. 0.99. See [finishing-time promises](supervisor_scope.md#86-finishing-time-promises). |
| `--energy-basis` | marginal | `gross` also charges the idle power of every device used |
| `--board-meter PORT` | disabled | Measure gross board DC energy on GPP-3323 CH1 via `auto` or e.g. `COM4`. Requires the `meter` extra. Independent of host `--metering`. |
| `--metering` | cached | Reuse the host idle power sample for 60 s in one process, request `fresh` for each run, or use `off` to skip host metering. A standalone CLI call starts a new process. |
| `--devices DEVICE ...` | cpu gpu board | Consider only these devices. The exclusion flags below apply afterwards. |
| `--times T1 T2 ...` | T | Increasing output grid ending at T |
| `--outputs NAME ...` | all | Species and observables to report and validate. Quote names such as `"A()"`. |
| `--pilot-s S` | 3 | Positive budget in seconds per pilot |
| `--check-stages 1\|2` | 1 | Allow one final check or also an interim check at half budget |
| `--check-power P` | unset | Target joint pass probability at zero bias, strictly between 0 and 1 |
| `--no-cpu`, `--no-gpu`, `--no-board` | | keep a device out of the plan |
| `--no-fallback` | | keep approximate results whose bias check fails (default: replace them with exact ones) |
| `--plan-only` | | allow analysis and pilots, skip production |
| `--force PLAN` | | run this plan (its label as the planner prints it, e.g. `jump_cpu + dm_gpu`) instead of the best one |
| `--seed`, `--threads`, `--top` | 1, 20, 20 | Random seed, CPU workers and maximum displayed output rows |
| `--json FILE` | unset | Write the result or plan to FILE. DDR runs include cache and timing counters in `chunks[].w7`. |

Measured rates and bias checks are appended to `logs/supervisor_runs.jsonl` and replace the pilots
and tables for the same model and T next time.

### `ssafpga fit MODEL MEASUREMENTS.csv --parameters NAME ...`

[Fit .net rate parameters](forward.md) to ensemble means. The first
column must be `time`, followed by species or group names. Options include
`--sigma`, `--bounds LOW HIGH`, `--maxiter`, `-n`, `--seed` and `--threads`.
The command writes a JSON fit summary to stdout.

### `ssafpga export-omex MODEL T ARCHIVE --steps N`

[Archive](exchange.md) a uniform SSA time course from 0 to T. The default
10 intervals produce 11 time points.

### `ssafpga run-omex ARCHIVE -n N`

Run the archived task with the CPU supervisor. Options include `--seed`,
`--threads`, `--metering`, `--json`, `--csv` and `--hdf5`.

## 2. Stage scripts

### Models and compiler

| Command | What it does |
|---|---|
| `python stage0/bngnet.py MODEL.net [--json F] [--rssalib F] [--flat F]` | Network statistics; converts to canonical JSON, RSSALib text or the CUDA baseline's flat tables |
| `python stage0/test_models.py` | Writes the exact-answer test models and `exact.json` into `third_party/converted/tests/` |
| `python stage0/fetch_third_party.py` | Downloads RSSALib and the Catalyst 2023 benchmark networks into `third_party/` at their current versions, and records the commits and SHA-256 checksums in `third_party/MANIFEST.json` |
| `python compiler/sbml_import.py MODEL.xml [--substance-units U] [--literal \| --convention C] [--json F]` | The SBML import report: each reaction's classification (lane channel or slow path) and warnings |
| `python compiler/sbml_export.py MODEL.net OUT.xml [--style S] [--volume V]` | As `ssafpga export` |
| `python compiler/copasi_check.py convention\|reexport\|stats [-n N]` | Cross-checks against COPASI (needs python-copasi and basico) |

### Software model studies (stage 1)

| Command | What it does |
|---|---|
| `python stage1/validate.py [--k 4000] [--only NAME] [--relax 10] [--seed S] [--workers W]` | Mean and variance at T against exact answers for the test models, as z-scores. `--only` matches substrings (`dimerisation` also runs `dimerisation_big`). Writes `stage1/results/validate_lane_a.json`, which is committed: restore it after partial runs. |
| `python stage1/precision.py [--k 20000] [--threads 20] [--only S] [--models a,b]` | The precision study: one format parameter changed at a time. Writes `stage1/results/precision.{json,md}`. |
| `python stage1/ranges.py [--threads 20]` | Count and propensity ranges of the benchmark models. Writes `stage1/results/ranges.json`. |
| `python stage1/bounds.py`, `python stage1/cost_a.py` | Worst-case format errors; first-order DSP cost |

### RTL (stage 2)

| Command | What it does |
|---|---|
| `python stage2/gen_model.py MODEL T OUTDIR [--slots 64] [--count-bits 17] [--configurable M N \| auto] [--seed S] [--first F]` | Writes `lane_model_pkg.sv` and the testbench's RNG states for a model, or for a configurable lane size |
| `python stage2/sim.py MODEL T [...] [--build DIR]` | As `ssafpga check` |
| `python stage2/sim_top.py --size M N LANE... [--lanes L] [--bp 2] [--refill N] [--dma LOG2]` | As `ssafpga check-top`; `--bp` sets the bus broadcast pipeline stages |

### Board (stage 3)

For [time-varying volumes on W7](w7_volume.md), build the v31 ARM
server with `./stage3/arm/build_ssab.ps1 -Volume` from the verified v30
archive. Use `python stage3/run_w7_ddr.py --volume --load --check-capacity --slots 16 --repeats 1`
to load and check the bundle. The volume experiment itself runs via
`python study/w7_volume_board.py --run egfr_net fceri_gamma2 ST Lu Jia`.
The approximation requires explicit selection in Python.
For [v32 incremental updates and v33 candidate-time thinning](w7_boundary.md)
use the ARM build switches `-Incremental` and `-Thin`, respectively.
The matching board switches are `--incremental` and `--thin`.
The latter needs its own FPGA image. Run `python study/w7_boundary.py --run 33`
with v33 active to compare thinning, static and 16-window operation.

For [v40 proposal forwarding and autonomous repair](w7_rapid.md), build FPGA
selector 25 and the ARM server with `./stage3/arm/build_ssab.ps1 -Rapid`.
Load and check with
`python stage3/run_w7_ddr.py --rapid --load --check-capacity --slots 16 --repeats 1`.
Use `variant=images.W7_DDR_RAPID` with `w7_envelope.compile_model`.
Run `python study/w7_restore_board.py --rapid --run 39` with v39 active,
then `--rapid --run 40` with v40 active and `--rapid` alone to audit both.
These benchmarks replace resident models on the board.

For [v39 incremental selector and population restoration](w7_restore.md),
build FPGA selector 24 and the ARM server with
`./stage3/arm/build_ssab.ps1 -Restore`. Use
`python stage3/run_w7_ddr.py --restore --load --check-capacity --slots 16 --repeats 1`
to load the image and exercise it over 10G. Select
`variant=images.W7_DDR_RESTORE` for prepared ensembles.

For [v38 addressed PL DDR descriptor writes](w7_offset.md), build FPGA
selector 23 and the ARM server with `./stage3/arm/build_ssab.ps1 -Offset`.
Load and check with
`python stage3/run_w7_ddr.py --offset --load --check-capacity --slots 16 --repeats 1`.
Use `variant=images.W7_DDR_OFFSET` with `w7_envelope.compile_model`.
The same `with_rates` API selects the new writer automatically.

For the [v37 PS DDR model pool and rate updates](w7_resident.md), build
with `./stage3/arm/build_ssab.ps1 -Resident` and load with
`python stage3/run_w7_ddr.py --resident --load --check-capacity --slots 16 --repeats 1`.
Select `variant=images.W7_DDR_RESIDENT` in `w7_envelope.compile_model`.
Run `python study/w7_resident_board.py --check-pool` on a dedicated board
to test eviction and version changes. This check replaces resident models.

For [v36 persistent compiled models](w7_compiled.md), build with
`./stage3/arm/build_ssab.ps1 -Compiled` and load with
`python stage3/run_w7_ddr.py --compiled --load --check-capacity --slots 16 --repeats 1`.
Select `variant=images.W7_DDR_COMPILED` in `w7_envelope.compile_model`.
Pass `cache=False` for uncached execution. See the [paired 10G procedure](w7_compiled.md#reproduction)
for first use, resident models and reuse after a process restart.

For [v35 ARM-managed trajectory groups](w7_groups.md), build with
`./stage3/arm/build_ssab.ps1 -Groups` and load with
`python stage3/run_w7_ddr.py --groups --load --check-capacity --slots 16 --repeats 1`.
Select `variant=images.W7_DDR_GROUPS` in `w7_envelope.compile_model`
and submit independent seeds with `plan.run_groups(link, seeds)`.
See the [paired 10G procedure](w7_groups.md#reproduction) for both
server versions and the serial control.

For [v34 adaptive envelopes](w7_envelope.md), build the ARM server with
`./stage3/arm/build_ssab.ps1 -Envelope` using the verified v33 archive.
Load with `python stage3/run_w7_ddr.py --envelope --load --check-capacity --slots 16 --repeats 1`.
Run `python study/board_timing_check.py replies`, `drain`, `formula` or `promise` to measure the 10G path's
timing on a running `img_9x16x16_net`. The script never loads an image.
Run `python study/w7_envelope_board.py --run 34` for the single-interval
control and the original v34 comparison. For the new
[interval selection benchmark](w7_intervals.md), use
`python study/w7_interval_board.py --run forward`, then repeat with
`--run reverse` and `--run sweep`. Run the script without arguments
to validate and combine the three sets of results.

Use `--quad` for [v21 four-way cold search](w7_ddr_quad.md),
`--pair` for [v20 paired cold search](w7_ddr_pair.md),
`--prefetch` for [v19 concurrent repair reads](w7_ddr_prefetch.md),
`--wide` for [v18 concurrent cold searches and 61,440 reactions](w7_ddr_wide.md),
`--flow` for [v17 continuous scheduling](w7_ddr_flow.md),
`--pipe` for [v16 pipelined PL DRAM](w7_ddr_pipe.md) or `--mig` for
[v15 PL DRAM](w7_ddr_mig.md) with both W7 DDR scripts. The benchmark
accepts `--pin-count 5` on v16 and later. `--session` times repeated
supervisor calls with a private snapshot. Use `python stage3/w7_memory_cases.py`
to generate the repair, five-block, mixed, strided and full-width decay inputs.
Run `python study/w7_pair.py --series quad` to audit the v20 and v21 timings
and energy traces. Omit `--series quad` for the v19 and v20 comparison.
Run `python study/w7_prefetch.py` for the paired v18 and v19 timing table.
`python stage3/w7_temperature.py` reports the XADC reading and calibration
temperature over 10G. Add `--recalibrate` to reset the idle memory controller.
The next accelerated run restores its tables from PS DDR.

For the [v14 HP0 server](w7_ddr_hp.md) use `python stage3/run_w7_ddr.py --hp --slots 16 --check-capacity`.
Pass `--hp` to `stage3/bench_w7_ddr.py` for v14. Use `--pin-count N` to force
the same number of resident blocks (0 through 4) in direct benchmarks.
For the v13 server use `python stage3/run_w7_ddr.py --auto --slots 16 --check-capacity`.
[End-to-end benchmarks](w7_ddr_auto.md#reproduce) use `stage3/bench_w7_ddr.py`.

Run `python stage3/run_w7_ddr.py --proposals --slots 16 --check-capacity` to
check the resident v12 server and benchmark DDR proposals. See the
[W7 reproduction steps](w7_design_b.md#reproduce-the-proposal-comparison)
for build, load, archive and measurement options.

| Command | What it does |
|---|---|
| `python stage3/run_board.py --size M N LANE... [options]` | As `ssafpga board`. Also takes `--power-period US` (power sample period). `run_board.py --program-only BIT` resets the Zynq and loads a bitstream, nothing else. |
| `python stage3/net_check.py --image DIR --size M N --lanes L [--refill N] [--program] [--repeat K] [--batches B] [--json F] LANE...` | The 10G path end to end: brings the board up (image + job server over JTAG) if it is not serving, runs the job over UDP with the moment drain, and checks the merged moments against the C copy's records for the per-slot counts the board reports (to 1e-9). Prints the PC's, the ARM's and the drain's times. |
| `sh stage3/tb/run_tb_net.sh` | Simulates the UDP mailbox (`stage3/rtl/ssa_net_mbox.sv`) in xsim |
| `stage3/pwr.py` | A module, not a command: decodes the UCD90120A power records |

### Baselines (stage 0)

| Command | What it does |
|---|---|
| `python stage0/energy.py [--idle S] [--gpu] [--label L] [--out F] [--force] -- CMD...` | Runs a benchmark command and measures CPU-package (RAPL) and GPU-board (NVML) energy. Appends a record to `stage0/results/energy_runs.jsonl`; the record holds the host name and full command paths, so scrub it before committing. |
| `python stage0/run_baselines.py [--only S] [--dry-run] [--skip-done]` | The whole baseline protocol through `energy.py` |
| `python stage0/summarize.py [--out F]` | Tables of events/s and nJ/event from the energy records |
| `julia --project=stage0/julia -t N stage0/julia/run_ssa.jl MODEL.net METHOD T_END N_TRAJ count\|time [SEED]` | JumpProcesses ensembles over N threads (methods: Direct, SortingDirect, RSSA, RSSACR, NRM, DirectCR) |
| `stage0/cuda/build.bat`; `ssa_dm.exe MODEL.flat T_END N_TRAJ [SEED] [EVENTS_PER_LAUNCH]` | The CUDA ensemble direct method (`ssa_dm_fx.exe`: exact 64-bit integer sums, the build the supervisor uses; `ssa_dm_f32.exe`: float sums, wrong on large networks, kept to reproduce old results); `MODEL.flat` from `bngnet.py --flat` |

## 3. Build flows

| Command, run from | What it does |
|---|---|
| `vivado -mode batch -source <repo>/stage2/synth_ooc.tcl -tclargs PERIOD_NS [synth\|impl]`, from a directory with `lane_model_pkg.sv` | One lane out of context: utilisation, timing, power |
| `vivado -mode batch -source <repo>/stage2/synth_top.tcl -tclargs PERIOD_NS LANES [BP]`, from the same | The whole lane array out of context |
| `vivado -mode batch -source <repo>/stage3/synth/build_image.tcl -tclargs LANES [BP [NET M]]`, from `stage3/build/img_<L>x<M>x<N>` holding `lane_model_pkg.sv` (`gen_model.py --configurable M N`) | The board image. Writes `ssa_zc706.bit` only if timing is met, and `ssa_zc706_ps7_init.tcl`. Set `SSA_BD_ONLY=1` to stop after the block design. `NET = 1` builds the 10G image (`stage3/build/img_<L>x<M>x<N>_net` by convention); it needs `SSA_VETH` and `SSA_FDFD_ZC706`. `sh stage3/synth/run_net_builds.sh DIR:L:M ...` builds several side by side. |
| `stage2/check_ram_we.tcl` | Sourced by both build scripts after synthesis; fails the build if a block RAM writes on every cycle |
| `vivado -mode batch -source <repo>/stage3/arm/mk_xsa.tcl`, from `$SSA_ARM_WORK` | The PS-only platform `zc706_ps.xsa` for the ARM programs |
| `vitis -s <repo>/stage3/arm/mk_ssarun.py` | Builds `ssarun` (core 0), `pwrmon1` (core 1) and `ssajob` (core 0, the 10G job server) at -O2 in `$SSA_ARM_WORK/ws` |
| `vivado -mode batch -source stage3/synth/program_zc706.tcl -tclargs BIT` | Programs the ZC706 (`ssafpga board --program` does this after a system reset) |

## 4. The C model `lane_a.exe`

```
lane_a.exe MODEL.txt SEED FIRST NTRAJ traj|moments [THREADS]
lane_a.exe MODEL.txt SEED FIRST NTRAJ seq COUNTS.txt [THREADS]
```

`MODEL.txt` is the lane's whole configuration as integers. It is written by
`ssa_model.lane_a.export_text(model, cfg, T)`: the formats, the function-unit tables, the initial
counts, and each reaction's rate mantissa and exponent, reactants and net change.
- **`moments`** prints one JSON line: trajectories, events, events_per_s, the diagnostic counters,
  and per-species mean, var and m4.
- **`traj`** prints one line per trajectory:
  `index events t_final stalls trunc0 neg ovf absorbed gapx x0 x1 …`. Here `t_final` is the time of
  the last event in the fixed-point time format: divide by 2^Ft, where Ft is field 4 of line 2 of
  `MODEL.txt`.
- **`seq`** reproduces a lane's refill order: COUNTS.txt holds the number of trajectories each slot
  ran.

The program needs the OpenMP runtime DLL from `$SSA_MINGW_BIN` on PATH.

## 5. Environment variables

| Variable | Default | Read by |
|---|---|---|
| `SSA_VIVADO_BIN` | `C:/AMDDesignTools/2026.1/Vivado/bin` | `stage2/sim.py`, `stage2/sim_top.py`, `stage3/run_board.py`, `ssafpga` |
| `SSA_VITIS_BIN` | `C:/AMDDesignTools/2026.1/Vitis/bin` | `stage3/run_board.py` (xsdb), `ssafpga` |
| `SSA_MINGW_BIN` | `C:/msys64/mingw64/bin` | everything that runs `lane_a.exe`, and `ssafpga build-c` |
| `SSA_ARM_WORK` | `C:/temp/ssa_arm` | `stage3/arm/mk_ssarun.py`, `stage3/run_board.py` |
| `SSA_VETH` | `C:/temp/fdfd_board_build/verilog-ethernet` | `build_image.tcl` with NET = 1: the verilog-ethernet checkout (commit 77320a9) |
| `SSA_FDFD_ZC706` | `C:/dev/FDFD_PE_ZC706/boards/zc706` | `build_image.tcl` with NET = 1: FDFD_PE's 10G PHY wrapper, gearbox shim, Si5324 start-up and GTX wizard script |
| `SSA_MODEL_CACHE` | `.ssa_cache/ddr` in the checkout | [DDR model and residency cache](w7_ddr_auto.md). Set to `off` to disable disk reuse. |
| `SSA_W7_OVERLAP` | unset | Set to `1` to prefer the [v29 DDR image](w7_ddr_overlap.md) with overlapped repair and per-block counters. The normal fallback order applies if it is unavailable. |
| `SSA_W7_PARALLEL` | unset | Set to `1` to prefer the [v30 DDR image](w7_ddr_parallel.md) with exact zero detection and interleaved repair. Takes precedence over `SSA_W7_OVERLAP` when both images are available. |
| `SSA_IMAGE_STORE` | sibling `SSA_ZC706_images` | Verified 10G bundles for the supervisor and `images` |
| `SSA_NET_IP` | `169.254.241.2` | `ssafpga/net.py`: the board's address |
| `SSA_NET_LOCAL` | unset | `ssafpga/net.py`: the PC address to send from (pins the 10G adapter when several share 169.254/16) |
| `SSA_NET_CHUNK` | `1448` | `ssafpga/net.py`: bytes per datagram; 8192 with jumbo frames on the adapter |
| `SSA_SLOW` | unset | `compiler/tests`: set it to include the four large networks (about 20 min) |
| `SSA_BD_ONLY` | unset | `build_image.tcl`: stop after the block design |
| `SSA_MOMENTS` | unset | every engine (`lane_a.exe`, `study/*.exe`, `ssa_dm*.exe`): print the merge-ready central sums n, mean, M2, M3, M4 (`include/ssa_moments.h`) |
| `SSA_MOMENT_BATCHES` | 1 | with `SSA_MOMENTS`: also print them for B batches (trajectory k in batch k mod B), the supervisor's jackknife groups |
