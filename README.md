# SSA FPGA accelerator: stochastic chemical kinetics on the ZC706

An FPGA accelerator for Gillespie's stochastic simulation algorithm (SSA). It simulates chemical
reaction networks as ensembles of exact trajectories, on a Xilinx ZC706 board (Zynq XC7Z045). Models
come in as SBML or BioNetGen `.net` files. The hardware runs the ensemble direct method with one
reaction event per clock per lane. Every trajectory the board produces is checked bit for bit
against a software model that consumes the same random-number stream.

## Results

Board runs at 200 MHz. Power is the FPGA-side (PL) supply rails, read from the board's UCD90120A power
monitor; it excludes the 12 V input, the ARM side and the DDR.

| Image | Workload | Events/s | nJ/event, gross | nJ/event, net of idle |
|---|---|---:|---:|---:|
| 10 lanes, 16×16 | Vilar oscillator × 10 | 1.99 × 10⁹ | 4.6 | 2.7 |
| 7 lanes, 24×16 | multistate × 7 | 1.40 × 10⁹ | 6.0 | 3.5 |
| 5 lanes, 32×16 | 32-reaction chain × 5 | 1.00 × 10⁹ | 6.4 | 3.3 |

These were measured on the images before W5 (2026-12-16). Since W5 the lanes also run output grids,
growth with division and time events, and the 16×16 image holds 9 lanes
([docs/work_plan.md](docs/work_plan.md) §5); power on the new images is still to be measured.

Every lane runs at its peak of one event per cycle. For comparison, the best software baselines
measured on a workstation for the Vilar oscillator are listed below
([stage0/README.md](stage0/README.md)). Software figures are CPU-package or GPU-board energy, so the
comparison is indicative rather than like for like.

| Baseline | Events/s | nJ/event, gross | nJ/event, net |
|---|---:|---:|---:|
| 20-thread CPU, JumpProcesses Direct | 2.5 × 10⁸ | 339 | 142 |
| GPU ensemble direct method (CUDA, float) | 2.1 × 10⁹ | 50.7 | 25.5 |

Lane sizes are reactions × species. The current design targets small networks of up to
32 reactions and 16 species; large networks remain faster on the CPU with RSSA-type methods
([docs/design_space.md](docs/design_space.md)).

## How it works

- **Lane** ([stage2/rtl/lane_a.sv](stage2/rtl/lane_a.sv)):
  - one reaction event per clock, with 64 trajectories interleaved round-robin through a pipeline of
    about 50 stages;
  - every propensity is recomputed each event, in fixed point;
  - the waiting time and reaction choice come from a segmented-polynomial `−ln u` and `1/A`;
  - the random numbers come from xoroshiro128**, one generator per trajectory.
- **Configurable sizes:** the reaction network is loaded at run time, into a lane built for up to
  16, 24 or 32 reactions by 16 species. Formats were chosen by a precision study on the bit-exact model
  ([stage1/README.md](stage1/README.md)).
- **Multi-lane top** ([stage2/rtl/ssa_top.sv](stage2/rtl/ssa_top.sv)):
  - L lanes behind a 32-bit register port;
  - slot refill, so finished trajectories are replaced with new ones without stopping the lane;
  - a record DMA ([stage2/rtl/rec_dma.sv](stage2/rtl/rec_dma.sv)) that writes finished trajectories
    into a ring in the ARM's DDR.
- **Board** ([stage3/](stage3/README.md)):
  - ARM core 0 runs the whole run: it loads the model, refills slots and drains or hashes the records;
  - ARM core 1 logs power;
  - the PC only loads the program and checks the results.

The supervisor also handles [smooth SBML rate rules](docs/w3b_rate_rules.md)
with CPU and CUDA solvers. [Revision 3 direct lanes](docs/board_tier1.md#9-revision-3-direct-lanes)
add affine source rates and count thresholds. The ARM job server can
evaluate observables before it reduces records to moments.
The [saved image store](stage3/README.md#saved-10g-images) keeps the runtime
bundles outside the build tree. [Design B](docs/w7_design_b.md) covers the
large-network C model and W7 10G images. The supervisor's `board_b` engine
runs static mass-action models through order four. The [autonomous five-lane
array](docs/w7_design_b.md#autonomous-five-lane-service) runs up to 320
trajectories at once. FPGA pause handling raised `multisite2` throughput
over 10G from 231.3 to 295.4 million accepted events/s in 12 paired tests.
On `egfr_net` the array reached 616.5 million/s in simulation and
582.9 million/s over 10G in four paired tests.

For larger coupled models the [DDR selector](docs/w7_design_b.md#ddr-backed-selection)
supports up to 32,768 reactions, 2,048 species and 16 trajectories.
On BCR the MFK-selected subtree resolved 96.73% of proposals. Pinning
it raised host throughput from 510k to 643k events/s over 10G. ARM-only
selection reached 732k/s on the same board.

## Verification

1. **Bit-exact software model** ([stage1/ssa_model](stage1/ssa_model), C copy in
   [stage1/c/lane_a.c](stage1/c/lane_a.c)). It is validated statistically against exact answers:
   birth–death and dimerisation moments, and time-dependent exact tests.
2. **RTL simulation** (xsim): every field of every trajectory must match the C copy.
3. **Board:** the same check, field by field. Runs too big to read back are checked by a per-lane
   hash of every record plus per-slot record counts.
4. **SBML import** is checked against COPASI ([compiler/README.md](compiler/README.md)).

## Layout

| Folder | Contents |
|---|---|
| [ssafpga/](ssafpga/) | Python API and the `ssafpga` command |
| [docs/](docs/) | User guide, command reference, API reference, examples; theory digest, literature survey, design-space estimates, model interface, original project plan |
| [compiler/](compiler/README.md) | SBML import and export, COPASI cross-check |
| [stage0/](stage0/README.md) | CPU and GPU baselines (Julia JumpProcesses, RSSALib, CUDA) with energy measurement |
| [stage1/](stage1/README.md) | Bit-exact Python and C model of the lane, precision study, exact tests |
| [stage2/](stage2/README.md) | RTL (lane, multi-lane top, record DMA), testbenches, simulation and synthesis scripts |
| [stage3/](stage3/README.md) | ZC706 top, block design, ARM programs, board runner, board results |
| [refs/](refs/README.md) | Pointers to source documents (no PDFs are committed) |
| [include/](include/) | `ssa_moments.h`: the merge-ready moment accumulators every engine shares |
| [tests/](tests/) | Tests of the Python API and command |

## Getting started

```
pip install -e .                                  # the ssafpga package and command
ssafpga build-c                                   # the bit-exact C model (gcc -O2 -fopenmp)
python stage0/test_models.py                      # exact-answer test models
ssafpga info stage0/models/vilar_oscillator.net   # species, reactions, which board image fits
ssafpga simulate third_party/converted/tests/dimerisation.net 10 -n 20000
ssafpga check stage1/tests/models/decay.net 5     # RTL lane vs the C model, in xsim (needs Vivado)
ssafpga supervise stage0/models/vilar_oscillator.net 50 --accuracy 0.05 --weight 0.5
                                                  # plan and run across board, GPU and CPU (docs/supervisor_scope.md)
```

or from Python:

```python
from ssafpga import Model, simulate
ens = simulate(Model.load("stage0/models/vilar_oscillator.net"), T=50, n=10000)
print(ens.table())
```

| Document | |
|---|---|
| [docs/user_guide.md](docs/user_guide.md) | Concepts, setup, models (BioNetGen, SBML), simulating, RTL checks, board runs, troubleshooting |
| [docs/command_reference.md](docs/command_reference.md) | Every command, script and build flow, with options; environment variables |
| [docs/python_api.md](docs/python_api.md) | The `ssafpga` Python API |
| [docs/examples.md](docs/examples.md) | Worked runs with their output, from model inspection to the board |
| [docs/work_plan.md](docs/work_plan.md) | **The work plan**: required model scope, status by layer, phases W1–W8 and their checks |
| [docs/supervisor_scope.md](docs/supervisor_scope.md) | Scope of a CPU-side supervisor that plans method and engine (FPGA, CPU, GPU) per model and preference, and the FPGA changes the new methods need |

## Requirements

- **Software model:**
  - Python 3.10 or later with numpy, scipy, sympy and python-libsbml (installed by `pip install -e .`);
  - gcc with OpenMP;
  - pytest for the tests: `python -m pytest stage1 compiler tests`.
- **RTL simulation and images:** AMD Vivado and Vitis 2026.1.
- **Board:** a ZC706 evaluation board. The stage-3 images are driven over JTAG. The 10G images (`*_net`) take jobs over the board's SFP+ link (10GBASE-R, as FDFD_PE uses it) and return moments; JTAG is used only to load the image ([stage3/README.md](stage3/README.md)). The PC needs a 10G adapter on the board's link-local subnet (169.254.0.0/16).
- **Baselines** (optional): Julia with JumpProcesses and Catalyst, a CUDA toolkit, and a JDK for
  RSSALib.
- **COPASI cross-check** (optional): `pip install python-copasi copasi-basico`.

Tool locations are set by environment variables (`SSA_VIVADO_BIN`, `SSA_VITIS_BIN`,
`SSA_MINGW_BIN`, `SSA_ARM_WORK`); `ssafpga config` shows the paths in effect. The flows were
developed on Windows.

## Third-party inputs

`stage0/fetch_third_party.py` downloads RSSALib (GPL-3.0) and the Catalyst 2023 benchmark networks
(MIT) into `third_party/`, which is not committed. Each keeps its own license. The Vilar oscillator
model in `stage0/models` was written from the published parameters (Vilar et al., PNAS 2002).

## License

MIT; see [LICENSE](LICENSE).
