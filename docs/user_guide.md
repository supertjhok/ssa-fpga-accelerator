# User guide

This guide takes a reaction network from a model file to verified results: in software, in RTL
simulation and on the ZC706 board. Exact options are in the [command reference](command_reference.md)
and the [Python API reference](python_api.md); [examples.md](examples.md) has worked runs with their
output.

## 1. Concepts

Start with the supervisor for a new model. It checks the model features against
available CPU, CUDA and ZC706 engines and can combine independent batches.
It uses exact methods by default. With a positive bias tolerance, it can also
evaluate approximate methods against an exact sample.

```sh
ssafpga info stage1/tests/models/decay.net
ssafpga supervise stage1/tests/models/decay.net 1 --devices cpu --times 0.5 1 --order 2 -n 256 --threads 2 --json decay.json
```

Read `plan` for the predicted costs, `chunks` for completed work and `stats`
and `se` for moments and standard errors. To inspect a plan before production,
add `--plan-only`. It can run short pilots. See the [CLI](command_reference.md#ssafpga-supervise-model-t)
for output selection, uncertainty targets and device restrictions.

### Direct-lane concepts

**What is simulated.** A well-mixed reaction network under the chemical master equation, by
Gillespie's direct method: exact trajectories, one reaction event at a time. Each reaction j has a
propensity `a_j = c_j × Π_i C(x_i, n_ij)`, where `x_i` are molecule counts, `n_ij` the molecules of
species i that reaction j consumes and `C` the binomial coefficient. Reactions may have up to two
reactant molecules (`0 → A`, `A → …`, `A + B → …`, `2A → …`).

**The lane.** The hardware unit is a *lane*: a pipeline that runs 64 trajectories (*slots*)
round-robin and completes one reaction event per clock. A lane is built for a maximum size of
M reactions by N species. The model's reactions, stoichiometry, rate constants and end time are
loaded at run time, so one lane runs any model that fits. A board *image* holds several lanes of one
size:

| Image | Lanes | Lane size (reactions × species) |
|---|---:|---|
| `img_9x16x16_net` | 9 | 16 × 16 |
| `img_7x24x16_net` | 7 | 24 × 16 |
| `img_5x32x16_net` | 5 | 32 × 16 |

Since W5 (2026-12-18) the images also run output grids, growth with division and time events
([board_tier1.md](board_tier1.md)); the 16 × 16 image lost a lane to that (10 → 9). They are driven
over 10G Ethernet. The older JTAG-only images (`img_10x16x16`, …) predate W5 and no longer match the
register map.

Each lane can run a different model, as long as it fits the lane size.

**Fixed point.** The lane computes in integer arithmetic:
- species counts are 17 bits, up to 131,071 (an overflow is flagged, never wrapped);
- rate constants are stored as a 17-bit mantissa with an exponent (relative error ≤ 2⁻¹⁷);
- propensities are aligned to 48 bits;
- `−ln u` and `1/A` come from segmented polynomials.

A precision study chose these formats so that their errors stay below what ensemble statistics can
resolve; see [stage1/README.md](../stage1/README.md).

**Bit-exact software model.** `stage1/c/lane_a.c` computes exactly what the hardware computes.
Trajectory i uses random-number stream `first + i` of a seed (xoroshiro128**, streams 2⁶⁴ steps
apart). Given the same model, end time, seed and stream, the C model, the RTL and the board all give
the same events, the same end time and the same counts. That has three uses:
- it is a fast multi-threaded simulator in its own right;
- it predicts the board's output exactly;
- every RTL and board run is checked against it, field by field.

**What a trajectory reports.** The lane keeps a trajectory's *end state*: the counts at time T,
the number of events, and the time of the last event before T. It also reports whether the
trajectory was absorbed (no reaction could fire any more), plus diagnostic counters. It does not
record the path. For a time course, run the ensemble once for each T; with the same streams, the
runs are consistent ([examples.md §5](examples.md#5-a-time-course-from-python)).

**Batch and refill.** In *batch* mode a lane runs its 64 loaded trajectories to T. In *refill*
mode, each finished slot restarts with the next stream until N more trajectories have run. Every
finished trajectory is then sent as a *record*, either read over the register bus or written by
the record DMA into a ring in the ARM's memory. With `--hash`, the ARM keeps only a per-lane hash
of the records, for runs too big to read back.

## 2. Setting up

Software model only (any machine with Python and gcc):

```
pip install -e .                 # the ssafpga package and command; numpy, scipy, sympy, python-libsbml
ssafpga build-c                  # compiles stage1/c/lane_a.exe (gcc -O2 -fopenmp)
python stage0/test_models.py     # writes the exact-answer test models into third_party/converted/tests
ssafpga config                   # shows the tool paths in effect
```

RTL simulation needs AMD Vivado 2026.1 (xsim). The board also needs Vitis 2026.1 and a ZC706
with a 10G link for jobs and JTAG for programming. Override the development
paths with these environment variables.

| Variable | Default | Used for |
|---|---|---|
| `SSA_VIVADO_BIN` | `C:/AMDDesignTools/2026.1/Vivado/bin` | xvlog, xelab, xsim, vivado |
| `SSA_VITIS_BIN` | `C:/AMDDesignTools/2026.1/Vitis/bin` | xsdb (board runs), vitis (ARM builds) |
| `SSA_MINGW_BIN` | `C:/msys64/mingw64/bin` | gcc, and the OpenMP runtime DLL that `lane_a.exe` loads |
| `SSA_ARM_WORK` | `C:/temp/ssa_arm` | ARM Vitis workspace (`ws/`) and board run files (`run/`) |

The flows were developed on Windows. The Vivado and Vitis calls use the `.bat` wrappers.

To run the tests:

```
python -m pytest stage1 compiler tests
```

The benchmark networks (multistate, egfr_net and others) and RSSALib, the third-party CPU baseline,
come from `python stage0/fetch_third_party.py`. It downloads them into `third_party/`, which is not
committed.

## 3. Models

### BioNetGen `.net`

The reaction-network files that BioNetGen writes, with the `parameters`, `species`, `reactions` and
(optional) `groups` blocks:

```
begin parameters
    1 kf 0.02
    2 kr 1.0
end parameters
begin species
    1 A() 40
    2 B() 0
end species
begin reactions
    1 1,1 2 0.5*kf
    2 2 1,1 kr
end reactions
```

A reaction line is `index reactants products rate`. Species are 1-based indices and `0` means none.
Rates may be expressions in the parameters. BioNetGen's rate is the falling-factorial form *without*
the 1/n! (BioNetGen writes symmetry factors into the rate, as `0.5*kf` above); it is converted to
the canonical `c_j` on load ([stage0/bngnet.py](../stage0/bngnet.py)).

### SBML

SBML Level 2 or 3 (`.xml` or `.sbml`), read through python-libsbml ([compiler/](../compiler/README.md)):
- **Kinetic laws:** each law is taken as the rate in substance units per time. A polynomial law is
  rewritten in the falling-factorial basis, and every positive term of order ≤ 2 becomes a lane
  channel.
- **Deterministic mass action:** `k*A^2` for `2A → …` is read as mass action and gives a warning;
  `--convention literal` takes it literally.
- **COPASI:** `--convention copasi` reproduces COPASI's stochastic reading of laws.
- **Units:** `--substance-units` overrides the declared substance unit (item or mole).
- **Other features** are preserved in the model IR. `ssafpga info` reports
  unsupported constructs. Higher orders, rules and events require compatible
  engines. Check the [feature matrix](work_plan.md) for coverage.

Use `ssafpga export` to write a plain network as SBML. The stochastic style
keeps counts in items. The deterministic style uses concentrations in moles.

### Will it fit?

The direct lanes take up to 32 reactions and 16 species. For plain mass-action
models through order four, the supervisor can route larger networks to W7.
The five-lane array fits 4,096 reactions and 512 species per model. Beyond that,
the [v18](w7_ddr_wide.md), [v19](w7_ddr_prefetch.md), [v20](w7_ddr_pair.md) and [v21](w7_ddr_quad.md) DDR images fit up to
61,440 reactions and 2,048 species across 128 blocks. v19 can fetch several
repair records concurrently for networks larger than 24,576 reactions.
On a miss, v20 searches two group totals or reaction masses per clock.
The v21 release searches four in the same order.
The v16 and v17 images fit up to 40,960 reactions.
Older DDR releases support up to 32,768 reactions.
These limits describe storage. Rate ranges, dependencies, requested outputs and
other features still affect eligibility. Use `ssafpga info MODEL` for a geometry
hint and `ssafpga supervise MODEL T --plan-only` for actual choices.

### Optional USB power meter

If CH1 of a GW Instek GPP-3323 powers only the board, install the `meter`
extra and add `--board-meter auto` to `ssafpga supervise`. Use `--board-meter
COM4` to select a specific port. The supply stays at its existing settings.
Use a multi-second ensemble for [energy per accepted reaction](python_api.md#measuring-zc706-input-energy).

## 4. Simulating in software

```
ssafpga simulate MODEL T -n 20000                  # mean and variance of every species at T
ssafpga simulate MODEL T -n 1000 --traj ends.csv   # each trajectory's end state
```

- `--seed` and `--first` select the random streams: trajectory i uses stream `first + i`. Reusing a
  seed and streams reproduces a run exactly, as does running the same trajectories on the board.
- `--threads` limits the OpenMP threads; the default is all cores.
- **Flags:** the summary prints any nonzero diagnostic counters.
  - `overflow`: a count passed 17 bits.
  - `negative`: an update would have made a count negative.
  - `truncated_to_zero`: a nonzero propensity fell more than 48 binades below the largest and was
    treated as zero.
  - `stalls`: a waiting time rounded to zero in the time format (time did not advance on that event).
  Any of these means the model is outside the formats' validated range; rerun such a model in a
  float simulator for comparison.

From Python, `simulate()` and `trajectories()` return the same data as objects
([python_api.md](python_api.md)).

**How fast:** on long runs the C model reaches about 1.5 × 10⁸ events/s on a 20-thread workstation
for small models. The board runs at 1–2 × 10⁹ events/s on a few watts of FPGA power.

## 5. Checking the RTL

```
ssafpga check MODEL T                                    # a lane built for this model only
ssafpga check MODEL T --size auto                        # the configurable lane of the image that fits
ssafpga check-top --size 16 16 A.net:5 B.net:2           # the multi-lane top, one model per lane
ssafpga check-top --size 16 16 A.net:5 --refill 64 --dma 12
```

- **`check`:** writes the model package, runs one lane in xsim until all 64 slots reach T, runs the
  C model on the same streams, and compares every field of every slot.
- **`check-top`:** does the same for the whole top through its register bus. Its program is the same
  one the ARM runs on the board: model loads, slot loads, a command to a running lane that must be
  refused, run, drain, and readout.
- **Run time:** an xsim run takes seconds to minutes; it grows with the number of events.
- **Build files:** builds go to `stage2/build/` (not committed) and are reused when a run repeats.

## 6. Running on the board

### Choose and reuse a 10G image

Run `ssafpga images` to check the saved bundles. The supervisor can load a
matching bitstream and ARM server, then reuse the resident image for further jobs.
Connect the SFP+ link for job submission and readout. JTAG is needed for cold
programming. See [saved releases](../stage3/README.md#saved-10g-images)
for building and archiving the matching files.

For the large-network example, fetch the Catalyst models once, check the layout
offline, then run a board-only ensemble.

```sh
python stage0/fetch_third_party.py
ssafpga partition third_party/catalyst_models/BCR.net 0.1
ssafpga supervise third_party/catalyst_models/BCR.net 0.1 --devices board -n 16 --seed 73 --json bcr.json
```

On v12 through v21 the FPGA generates proposals, consumes per-stream random numbers and
decides acceptance. Check `chunks[].w7` in the JSON for the image ID, resident
blocks, hits, misses and timing. On v12 and v13 the ARM services cold lookups.
The [v14 controller](w7_ddr_hp.md) reads the selected descriptor directly
from PS DDR. [Version 15](w7_ddr_mig.md) uses the PL SODIMM for cold
descriptors and dependency lists with automatic thermal recalibration.
[Version 16](w7_ddr_pipe.md) prefetches dependency lines and overlaps
descriptor reads with subsequent searches. It supports five resident
blocks. [Version 17](w7_ddr_flow.md) overlaps proposal rounds and reports
cycles spent issuing, draining, waiting for cold reads and servicing
repairs. Versions 13 through 17 handle deferred bound repairs in
the FPGA. Repeating a job reuses the compiled model and adapts block
residency from prior selections. Compare `upload_s`, `warm_tables` and
`pin_history` to see which work was reused.
[The W7 measurements](w7_design_b.md#ddr-proposal-measurements) separate
staging, simulation and 10G overhead.

### Direct-lane images and ARM programs

The bitstreams and ARM executables are build products, not committed. Build them once.

**Image (one per lane size):**

```
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_9x16x16_net --configurable 16 16
cd stage3/build/img_9x16x16_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 9 2 1 16
```

The arguments are lanes, `BP`, 1 for the 10G network block, and the lane's reactions. The 10G build
needs `SSA_VETH` and `SSA_FDFD_ZC706` ([command_reference.md](command_reference.md)). Use lanes 9, 7
or 5 with sizes 16, 24 or 32 (W5 lanes; 10 × 16 no longer places). The model given to `gen_model.py` only supplies a
package for the build; the image runs any model that fits. The build is a full Vivado implementation
of a nearly full device, so expect a long run. It writes
`ssa_zc706.bit` only if timing is met, together with `ssa_zc706_ps7_init.tcl`.

**ARM programs:** in `$SSA_ARM_WORK`, run `vivado -mode batch -source <repo>/stage3/arm/mk_xsa.tcl`.
This writes `zc706_ps.xsa`, a PS-only platform. Then run `vitis -s <repo>/stage3/arm/mk_ssarun.py`,
which builds:
- `ssarun` on core 0, which runs the program;
- `pwrmon1` on core 1, the power logger.

Both build at -O2; the Vitis template's default -O0 is 3–4× slower.

### Low-level JTAG diagnostic

The following example uses a separate register-test build and `ssarun`.
For production jobs on the 10G images use [the supervisor](#choose-and-reuse-a-10g-image).

```
ssafpga board --size 32 16 --lanes 5 --program \
    stage1/tests/models/chain15.net:20 stage0/models/vilar_oscillator.net:50 dimer.net:10
```

1. `--program` resets the whole Zynq (`rst -system`) and loads the image's bitstream. Needed after
   power-up and when switching images.
2. The PC encodes the run as a bus program and writes it into the ARM's DDR over JTAG, together
   with a control block.
3. ARM core 0 executes the program.
4. The PC waits, reads the output back, and checks every slot or record against the C model.

Lanes beyond those given stay idle. Lane l uses seed 1 and first stream 64 × l unless the spec says
otherwise (`MODEL:T:SEED:FIRST`).

Refill runs:
- `--refill N`: each lane runs 64 + N trajectories.
- `--dma 24`: the record DMA writes records into a 16 MB ring. Without it, the ARM drains records
  over the register bus, about 8× slower for short trajectories.
- `--hash`: the ARM keeps hashes instead of records. Runs of billions of events can be checked this
  way.
- `--power 8`: core 1 logs the FPGA's supply rails, after an 8 s idle baseline.
- `--json FILE`: keeps the run's numbers.

The verdict line is `PASS` or `FAIL`, followed by events, board time and events/s.

### When something goes wrong

| Symptom | Cause and fix |
|---|---|
| `no verdict`, ARM status not `0x600d` | The ARM program did not finish: rerun with `--program`. After loading a different image, S_AXI_HP0 can wedge; only a full Zynq reset clears it, which `--program` does. |
| A slot keeps the previous run's state | Lanes keep state between programs. Each program starts with `RUN = 0`; `--pl-reset` also pulses the PL reset. |
| DMA run times out (ARM error 6) | HP0 wedge, as in the first row: `--program`. |
| xsdb refuses PL register reads | Use `mrd -force` when reading by hand. |
| JTAG busy | Another hw_server or xsdb holds the cable (the board may be shared): close it first. |

More board traps, and how each was found, are in [stage3/README.md](../stage3/README.md).

## 7. Where to go next

- [command_reference.md](command_reference.md): every command and script, with options.
- [python_api.md](python_api.md): the Python API.
- [examples.md](examples.md): worked examples with real output.
- [stage2/README.md](../stage2/README.md): how the lane works, the register map
  ([stage2/rtl/ssa_regs.sv](../stage2/rtl/ssa_regs.sv)), and the record DMA.
- [stage3/README.md](../stage3/README.md): board results, power, and traps.
- [design_space.md](design_space.md) and [literature_survey.md](literature_survey.md): design choices
  and prior work.
