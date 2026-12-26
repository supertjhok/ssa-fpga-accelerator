# Hardware guide

For people who simulate the circuits, build FPGA images or work on the board directly. To install the solver and run
simulations, including on a board with a finished image, read the [installation and usage guide](user_guide.md).

1. [How a direct lane works](#1-how-a-direct-lane-works)
2. [Tools](#2-tools)
3. [Simulate the circuits](#3-simulate-the-circuits)
4. [Build an image and the ARM programs](#4-build-an-image-and-the-arm-programs)
5. [Run without the network: JTAG diagnostic](#5-run-without-the-network-jtag-diagnostic)
6. [Counters of the DRAM-backed image](#6-counters-of-the-dram-backed-image)
7. [When something goes wrong](#when-something-goes-wrong)

## 1. How a direct lane works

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

## 2. Tools

Circuit simulation needs AMD Vivado 2026.1 (xsim). Building images and loading them also needs Vitis 2026.1. The flows were
developed on Windows and call the `.bat` wrappers. `python -m ssafpga config` shows the paths in effect:

| Variable | Default | Used for |
|---|---|---|
| `SSA_VIVADO_BIN` | `C:/AMDDesignTools/2026.1/Vivado/bin` | xvlog, xelab, xsim, vivado |
| `SSA_VITIS_BIN` | `C:/AMDDesignTools/2026.1/Vitis/bin` | xsdb (loading and board runs), vitis (ARM builds) |
| `SSA_MINGW_BIN` | `C:/msys64/mingw64/bin` | gcc, and the OpenMP library that `lane_a.exe` loads |
| `SSA_ARM_WORK` | `C:/temp/ssa_arm` | ARM Vitis workspace (`ws/`) and board run files (`run/`) |
| `SSA_VETH` | | a checkout of verilog-ethernet, commit 77320a9 (images with the 10G network) |

The network code for the 10G images is a separate project with an MIT licence. Get the tested version once and set `SSA_VETH`
to its folder:

```sh
git clone https://github.com/alexforencich/verilog-ethernet.git
git -C verilog-ethernet checkout 77320a9471d19c7dd383914bc049e02d9f4f1ffb
```

The files for the board's own 10G hardware and memory are in [stage3/net10g](../stage3/net10g/README.md). More variables:
[command reference](command_reference.md#5-environment-variables).

## 3. Simulate the circuits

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

## 4. Build an image and the ARM programs

The bitstreams and ARM executables are build products, not committed. This section builds a direct-lane image. For the
other images, the [image guide](fpga_images.md) links the build notes of each release, and
[saved 10G images](../stage3/README.md#saved-10g-images) explains how to store a finished one.

**Image (one per lane size):**

```
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_8x16x16_w5b_net --configurable 16 16
cd stage3/build/img_8x16x16_w5b_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 8 2 1 16
```

The arguments are lanes, `BP`, 1 for the 10G network block, and the lane's reactions. The 10G build
needs `SSA_VETH` ([section 2](#2-tools)). Use 8, 6
or 5 lanes with sizes 16, 24 or 32. The model given to `gen_model.py` only supplies a
package for the build; the image runs any model that fits. The build is a full Vivado implementation
of a nearly full device and takes about 40 minutes (DRAM-backed images: over an hour). It writes
`ssa_zc706.bit` only if timing is met, together with `ssa_zc706_ps7_init.tcl`.

**The images with 9, 7 or 5 lanes** (`img_9x16x16_net`, `img_7x24x16_net`, `img_5x32x16_net`) come from an earlier revision.
The lanes have since grown, and 9 or 7 of them no longer fit. To build one, check out commit `a588dba` in a separate folder
and use the same commands with 9, 7 or 5 lanes. That revision reads the board files from a variable: set `SSA_FDFD_ZC706` to
the folder `stage3/net10g` of a current checkout.

**DRAM-backed images:** build each release from its own commit. Later changes to the lane affect all of them, and an older
release can then miss the clock target. The commit is the one that added the release's build note, for example for v27:

```
git log --diff-filter=A --format=%h -- docs/w7_ddr_ext.md
```

The commits up to and including v40 also need `SSA_FDFD_ZC706`, as above. The current source builds v40 without it.

**ARM programs:** in `$SSA_ARM_WORK`, run `vivado -mode batch -source <repo>/stage3/arm/mk_xsa.tcl`.
This writes `zc706_ps.xsa`, a PS-only platform. Then run `vitis -s <repo>/stage3/arm/mk_ssarun.py`,
which builds:
- `ssarun` on core 0, which runs the program;
- `pwrmon1` on core 1, the power logger.

Both build at -O2; the Vitis template's default -O0 is 3–4× slower.

## 5. Run without the network: JTAG diagnostic

The following example uses a separate register-test build and `ssarun`.
For production jobs on the 10G images use [the supervisor](user_guide.md#9-use-the-zc706-board).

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

## 6. Counters of the DRAM-backed image

The result of a job (`--json FILE`) has the image ID, the blocks kept on the chip, hits, misses and timing in
`chunks[].w7`. What the counters mean depends on the release:

On v12 through v40 the FPGA generates proposals, consumes per-stream random numbers and
decides acceptance. Check `chunks[].w7` in the JSON for the image ID, resident
blocks, hits, misses and timing. On v12 and v13 the ARM services cold lookups.
The [v14 controller](w7_ddr_hp.md) reads the selected descriptor directly
from PS DDR. [Version 15](w7_ddr_mig.md) uses the PL SODIMM for cold
descriptors and dependency lists with automatic thermal recalibration.
[Version 16](w7_ddr_pipe.md) prefetches dependency lines and overlaps
descriptor reads with subsequent searches. It supports five resident
blocks. [Version 17](w7_ddr_flow.md) overlaps proposal rounds and reports
cycles spent issuing, draining, waiting for cold reads and servicing
repairs. Versions 13 through 40 handle deferred bound repairs in
the FPGA. Repeating a job reuses the compiled model and adapts block
residency from prior selections. Compare `upload_s`, `warm_tables` and
`pin_history` to see which work was reused.
[The W7 measurements](w7_design_b.md#ddr-proposal-measurements) separate
staging, simulation and 10G overhead.

## When something goes wrong

| Symptom | Cause and fix |
|---|---|
| `no verdict`, ARM status not `0x600d` | The ARM program did not finish: rerun with `--program`. After loading a different image, S_AXI_HP0 can wedge; only a full Zynq reset clears it, which `--program` does. |
| A slot keeps the previous run's state | Lanes keep state between programs. Each program starts with `RUN = 0`; `--pl-reset` also pulses the PL reset. |
| DMA run times out (ARM error 6) | HP0 wedge, as in the first row: `--program`. |
| xsdb refuses PL register reads | Use `mrd -force` when reading by hand. |
| JTAG busy | Another hw_server or xsdb holds the cable (the board may be shared): close it first. |

More board traps, and how each was found, are in [stage3/README.md](../stage3/README.md).

## More

- [stage2/README.md](../stage2/README.md): how the lane works, the register map
  ([ssa_regs.sv](../stage2/rtl/ssa_regs.sv)) and the record DMA.
- [stage3/README.md](../stage3/README.md): board results and power.
- [FPGA release history](fpga_history.md), [design space](design_space.md) and [literature survey](literature_survey.md).
