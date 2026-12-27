<p align="center"><img src="docs/assets/logo.png" width="116" alt="SSA project logo"></p>

# Heterogeneous simulation of stochastic reaction networks

Exact stochastic simulation of chemical reaction networks on **CPUs, NVIDIA GPUs and an FPGA board (Zynq ZC706)**.
Give it a BioNetGen `.net` or SBML model, the outputs and the accuracy you need. A supervisor compares the engines that
can run the model, chooses one or divides the work, and returns moments with standard errors.

**[Installation and usage guide](docs/user_guide.md)** · [Examples](docs/examples.md) ·
[Python API](docs/python_api.md) · [Commands](docs/command_reference.md) · [FPGA images](docs/fpga_images.md) ·
[Hardware guide](docs/hardware_guide.md)

## Main features

- **One interface for all devices.** A PC is enough to start. The GPU and the FPGA board are optional.
- **Exact by default.** The engines use Gillespie's direct method or rejection sampling (RSSA). Approximate methods run
  only when you allow an error, and are [checked against exact trajectories](docs/python_api.md#checking-an-approximation).
- **Completion times in advance.** Ask for a deadline and the probability of meeting it. For small networks on the FPGA the
  time is [calculated before the job has ever run](docs/user_guide.md#6-meet-a-deadline), because every reaction event takes
  the same time there.
- **New networks without a new circuit.** Models are loaded into the FPGA as data. There are several images for different
  kinds of network, up to 61,440 reactions and 4,096 species, and the supervisor picks a suitable one.
- **More than plain mass action.** Growth, division, events, time-varying volumes, nonlinear rate laws and spatial models
  run on some of the engines ([table](docs/work_plan.md#2-status-by-layer-updated-2026-12-21-w7-in-progress)).

## Quick start

You need Python 3.10 or later and gcc with OpenMP. On Windows, with gcc from MSYS2:

```powershell
git clone https://github.com/supertjhok/ssa-fpga-accelerator.git
cd ssa-fpga-accelerator
python -m pip install -e .
$env:PATH += ";C:\msys64\mingw64\bin"
python -m ssafpga build-c
gcc -O3 -fopenmp study/hybrid.c -o study/hybrid.exe -lm
gcc -O3 -fopenmp study/tauleap.c -o study/tauleap.exe -lm
gcc -O3 -fopenmp study/spatial_os.c -o study/spatial_os.exe -lm
python -m ssafpga supervise stage1/tests/models/decay.net 1 --devices cpu --threads 4 -n 10000 --order 2
```

The model starts with eight molecules that decay at rate 1, so the mean at time 1 should be close to 8/e = 2.94. The
[guide](docs/user_guide.md#2-install) has the commands for Linux and explains the output.

The same from Python:

```python
from ssafpga import Model, Preferences, run

if __name__ == "__main__":
    model = Model.load("stage1/tests/models/decay.net")
    prefs = Preferences(devices=("cpu",), threads=4, n=10000, order=2)
    result = run(model, T=1, prefs=prefs, times=(0.5, 1), seed=73)
    for t in result.times:
        point = result.at(t)
        print(t, point["stats"]["mean"][0], "+-", point["se"]["mean"][0])
```

## How it works

![A shared compiler and supervisor route ensembles to CPU, CUDA and ZC706 engines, then combine and validate the results.](docs/assets/system.svg)

The compiler turns a model into a common form. The supervisor checks which engines support its features, estimates time and
energy, assigns the trajectories and merges the results. The report names the methods used, the standard errors and the
measured time and energy. The arithmetic of the FPGA is reproduced bit for bit by software models, and the hardware is
tested against them.

| FPGA image | Largest network | Parallel work |
|---|---|---|
| [Direct lanes](docs/board_tier1.md) | 16, 24 or 32 reactions × 16 species | 9, 7 or 5 lanes of 64 trajectories; 8, 6 or 5 lanes in the version with affine sources and count thresholds |
| [Rate tables](docs/rational_lane.md) (not yet used by the supervisor) | 16 reactions × 16 species, up to 6 of them with nonlinear laws of one species count | 8 lanes of 64 trajectories |
| [Spatial](docs/voxel_lane.md) | 16 reactions × 16 species in each grid cell | 4 lanes |
| [Resident](docs/w7_design_b.md#autonomous-five-lane-service) | 4,096 reactions, 512 species | 5 lanes, up to 320 trajectories |
| [DRAM-backed](docs/w7_ddr_parallel.md) | 61,440 reactions, 4,096 species | 16 trajectories |

The [image guide](docs/fpga_images.md) says which image suits which model, and the
[release history](docs/fpga_history.md) what each version changed.

## Performance

Trajectories per second and energy per trajectory on the same requests, measured on 24 December 2026:

| Network | Reactions | End time | FPGA | GPU | CPU, JumpProcesses |
|---|---:|---:|---|---|---|
| Oscillator | 16 | 50 | 12,240; 1.54 mJ | 13,520; 5.66 mJ | 2,380; 40.9 mJ |
| Multistate | 18 | 50 | 19,610; 0.97 mJ | 30,210; 2.98 mJ | 4,510; 21.9 mJ |
| Multisite | 288 | 1 | 5,060; 2.54 mJ | 3,110; 31.9 mJ | 4,150; 36.9 mJ |
| EGFR | 3,749 | 10 | 224; 64.2 mJ | 2.24; 17,670 mJ | 82; 1,470 mJ |
| BCR | 24,388 | 0.1 | 163; 92.3 mJ | not run | 1,016; 147 mJ |
| FcεRI | 58,276 | 10 | 60; 247 mJ | not run | 717; 168 mJ |

CPU: Core Ultra 7 265K, 20 threads. GPU: RTX 4060 Ti. The FPGA's energy is that of the whole board, idle power included.
CPU and GPU energy is above idle. The FPGA is fastest on networks that fill its five resident lanes. The GPU is faster on the
smallest networks and the CPU on the largest. The [device comparison](docs/device_comparison.md) has the method, more
measurements and the supervisor's choices, and [energy at the board input](docs/board_energy.md) covers the other model types.

## Tests

After the preparation described in the [guide](docs/user_guide.md#10-run-the-tests):

```sh
python -m pytest stage1 compiler tests
```

The tests cover model import, statistics, the software models of the hardware, scheduling and the hardware interfaces. None
needs the board. Circuit simulations and board checks are in the [hardware guide](docs/hardware_guide.md).

## Folders

| Folder | Contents |
|---|---|
| [ssafpga/](ssafpga/) | Python package and the `ssafpga` command |
| [docs/](docs/) | Guides, references, design notes and measurement reports |
| [compiler/](compiler/README.md) | SBML import and export, check against COPASI |
| [stage0/](stage0/README.md) | CPU and GPU engines and baselines, energy measurement |
| [stage1/](stage1/README.md) | Bit-exact Python and C models of the FPGA lanes, precision study |
| [stage2/](stage2/README.md) | Circuits (SystemVerilog), test benches, simulation and synthesis scripts |
| [stage3/](stage3/README.md) | Board design, ARM programs, board tools and results |
| [study/](study/) | CPU engines, experiments and recorded measurements |
| [include/](include/) | Moment accumulators shared by all engines |
| [tests/](tests/) | Tests of the package |
| [refs/](refs/README.md) | Pointers to source documents |

Plans and open work: [work plan](docs/work_plan.md) and [roadmap](docs/work_plan.md#release-roadmap-and-current-priorities).

## Third-party inputs

`stage0/fetch_third_party.py` downloads RSSALib (GPL-3.0) and the benchmark networks of the Catalyst paper of 2023 (MIT)
into `third_party/`, which is not committed. Each keeps its own licence. The oscillator model in `stage0/models` was
written from the published parameters (Vilar et al., PNAS 2002).

## License

[MIT](LICENSE)
