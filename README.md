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
| [docs/](docs/) | Theory digest, literature survey, design-space estimates, model interface, original project plan |
| [compiler/](compiler/README.md) | SBML import and export, COPASI cross-check |
| [stage0/](stage0/README.md) | CPU and GPU baselines (Julia JumpProcesses, RSSALib, CUDA) with energy measurement |
| [stage1/](stage1/README.md) | Bit-exact Python and C model of the lane, precision study, exact tests |
| [stage2/](stage2/README.md) | RTL (lane, multi-lane top, record DMA), testbenches, simulation and synthesis scripts |
| [stage3/](stage3/README.md) | ZC706 top, block design, ARM programs, board runner, board results |
| [refs/](refs/README.md) | Pointers to source documents (no PDFs are committed) |

## Requirements

- **Software model and compiler:**
  - Python 3 with numpy, scipy and sympy, and python-libsbml;
  - pytest for the tests;
  - gcc with OpenMP for the C copy (`gcc -O2 -fopenmp -o lane_a.exe lane_a.c` in `stage1/c`).
- **RTL simulation and images:** AMD Vivado and Vitis 2026.1 (xsim, synthesis, the ARM programs).
- **Board:** a ZC706 evaluation board over JTAG.
- **Baselines** (optional): Julia with JumpProcesses and Catalyst, a CUDA toolkit, and a JDK for
  RSSALib.
- **COPASI cross-check** (optional): `pip install python-copasi copasi-basico`.

## Quick start

```
python -m pytest stage1 compiler                       # model and importer tests
python stage2/sim.py stage1/tests/models/decay.net 5   # RTL lane vs the C copy, in xsim
```

Board runs, image builds and the program interface are described in
[stage3/README.md](stage3/README.md).

## Third-party inputs

`stage0/fetch_third_party.py` downloads RSSALib (GPL-3.0) and the Catalyst 2023 benchmark networks
(MIT) into `third_party/`, which is not committed. Each keeps its own license. The Vilar oscillator
model in `stage0/models` was written from the published parameters (Vilar et al., PNAS 2002).

## License

MIT; see [LICENSE](LICENSE).
