# Installation and usage guide

How to install the solver, run a first simulation, choose the settings that matter, and read the result. A PC with
Python and a C compiler is enough. A CUDA graphics card and the ZC706 board are optional.

1. [What you need](#1-what-you-need)
2. [Install](#2-install)
3. [First run](#3-first-run)
4. [Models](#4-models)
5. [Choose what to calculate](#5-choose-what-to-calculate)
6. [Meet a deadline](#6-meet-a-deadline)
7. [Use it from Python](#7-use-it-from-python)
8. [Optional engines](#8-optional-engines)
9. [Use the ZC706 board](#9-use-the-zc706-board)
10. [Run the tests](#10-run-the-tests)
11. [When something goes wrong](#11-when-something-goes-wrong)

All options are listed in the [command reference](command_reference.md) and the [Python API](python_api.md).
[Examples](examples.md) shows more runs with their output. To simulate the circuits or build FPGA images, read the
[hardware guide](hardware_guide.md).

## 1. What you need

| Part | Needed for | Notes |
|---|---|---|
| Python 3.10 or later | everything | tested with 3.12 and 3.14 |
| gcc with OpenMP | the CPU engines | on Windows from [MSYS2](https://www.msys2.org) (package `mingw-w64-x86_64-gcc`), tested with 15.2 |
| Julia, JumpProcesses | one more exact CPU engine, often the fastest | optional, Windows only at present |
| NVIDIA card, CUDA, Visual Studio Build Tools | the GPU engines | optional, tested on an RTX 4060 Ti with CUDA 12.8 |
| ZC706 board, 10G network adapter, Vitis | the FPGA engines | optional; also needs a saved [FPGA image](fpga_images.md) |

Windows 11 is the main platform. On Linux the CPU engines work with the commands below (tested on Ubuntu 24.04 with
`.net` models); energy is not measured there.

## 2. Install

Get the source and install it in place. The `-e` is required, because the package runs programs from the source folder.

```sh
git clone https://github.com/supertjhok/ssa-fpga-accelerator.git
cd ssa-fpga-accelerator
python -m pip install -e .
```

Then compile the CPU engines. They are four C programs. The first simulates an FPGA lane in software; the others are
the rejection (RSSA) and hybrid engine, tau leaping, and the engine for spatial models.

**Windows** (PowerShell; change the first line if MSYS2 is elsewhere, and set `SSA_MINGW_BIN` to the same folder):

```powershell
$env:PATH += ";C:\msys64\mingw64\bin"
python -m ssafpga build-c
gcc -O3 -fopenmp study/hybrid.c -o study/hybrid.exe -lm
gcc -O3 -fopenmp study/tauleap.c -o study/tauleap.exe -lm
gcc -O3 -fopenmp study/spatial_os.c -o study/spatial_os.exe -lm
```

**Linux.** The names end in `.exe` here too, because the package looks for these names. `build-c` does not work on Linux
yet, so all four are compiled by hand:

```sh
gcc -O2 -fopenmp stage1/c/lane_a.c -o stage1/c/lane_a.exe -lm
gcc -O3 -fopenmp study/hybrid.c -o study/hybrid.exe -lm
gcc -O3 -fopenmp study/tauleap.c -o study/tauleap.exe -lm
gcc -O3 -fopenmp study/spatial_os.c -o study/spatial_os.exe -lm
```

**Check it.** `python -m ssafpga config` shows the tools it found. `lane_a.exe` must say `ok`. Vivado, Vitis and the
other paths may be `MISSING`: they are only for the board and for building circuits.

After the installation, `ssafpga` works as a command of its own if Python's script folder is on the PATH. Otherwise
write `python -m ssafpga`, as in this guide.

## 3. First run

The test model starts with eight molecules, and each decays at rate 1. The expected number at time 1 is 8/e = 2.94.

```sh
python -m ssafpga info stage1/tests/models/decay.net
python -m ssafpga supervise stage1/tests/models/decay.net 1 --devices cpu --threads 4 -n 10000 --order 2 --times 0.5 1 --seed 73 --json decay.json
```

`info` describes the model. `supervise` chooses an engine, runs 10,000 trajectories to time 1 and reports. The part of the
report that matters most:

```
plan: rssa_cpu  (predicted 0.1 s, 9 J)
work: rssa_cpu 10000 (100%)
model features: mass_action; ran on rssa_cpu (RSSA (exact))
output grid: 2 times, 0.5 .. 1; shown at t = 1 (Result.at(t) for the others)
species                 mean                 var
A()           2.9634 ±0.011        1.8634 ±0.023
```

- **plan** names the engine chosen, with the time and energy expected. The lines above it list the other plans and why
  engines were left out.
- **mean ± standard error.** 2.963 is less than two standard errors from the expected 2.943. A difference of more than three
  should be rare. The error falls with the square root of the number of trajectories.
- **decay.json** has everything: all output times, the plan, what ran where, seeds, measured time and energy.

The engine depends on the computer, and another engine gives slightly different numbers. With the same engine and seed the
result repeats, except with JumpProcesses. The first run of a model takes longer, because the supervisor measures the
engines. It stores the rates in `logs/supervisor_runs.jsonl`.

To see the choice without running it, add `--plan-only`. To consider all devices, leave out `--devices cpu`.

## 4. Models

**BioNetGen `.net`** files with `parameters`, `species`, `reactions` and, optionally, `groups`:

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

A reaction line is `index reactants products rate`. Species are numbered from 1 and `0` means none. Rates may be
expressions of the parameters. For two equal reactants BioNetGen writes the factor 1/2 into the rate, as above; the
import takes this into account.

**SBML** Level 2 or 3 (`.xml`, `.sbml`):

- A kinetic law is read as the rate in units of substance per time. `k*A^2` for `2A → …` is read as mass action, with a
  warning. `--convention literal` takes it literally, and `--convention copasi` reads all laws as COPASI does.
- `--substance-units item` or `mole` overrides the unit in the file.
- `python -m ssafpga export MODEL OUT.xml` writes a plain network as SBML.
- Features and limits: [compiler/README.md](../compiler/README.md).

`python -m ssafpga info MODEL` lists the features of a model and anything unsupported. Growth, division, events, nonlinear
rate laws and spatial models run on some engines only; the [work plan](work_plan.md#2-status-by-layer-updated-2026-12-21-w7-in-progress) has the table.

## 5. Choose what to calculate

| You want | Option |
|---|---|
| a fixed number of trajectories | `-n 10000` (the default) |
| values at several times | `--times 1 2 5 10` (the last one must be the end time) |
| only some species or observables | `--outputs "A()" "B()"` |
| mean and variance only | `--order 2` (default: up to the fourth moment) |
| the fastest plan, or the one with least energy | `--weight 0` or `--weight 1` (default 0.5) |
| certain devices only | `--devices cpu gpu` |
| fewer CPU threads | `--threads 8` (default 20: set it to what your CPU has) |
| the complete distribution or single end states | `simulate MODEL T --traj ends.csv`, see below |
| results as a table | `--csv FILE` or `--hdf5 FILE` (HDF5: `pip install -e ".[hdf5]"`) |

**Exact or approximate.** Only exact methods are used unless you allow an error with `--accuracy`. For example, `0.05`
accepts a bias of 0.05 standard deviations in the mean and 5% in the variance. The supervisor may then use
an approximate method. It compares the result with separate exact trajectories and, if the check fails, runs the job again
with an exact method. The standard errors of the report describe the sampling noise only. Details:
[checking an approximation](python_api.md#checking-an-approximation).

**Stop when the means are precise enough:** `--stop-atol` ([statistical stopping](stopping.md)).

**Single trajectories.** `simulate` runs the C program of an FPGA lane. It takes up to 32 reactions and 16 species, and its
result equals that of the hardware bit for bit.

```sh
python -m ssafpga simulate stage0/models/vilar_oscillator.net 5 -n 2000
python -m ssafpga simulate stage0/models/vilar_oscillator.net 5 -n 1000 --traj ends.csv
```

The second command writes one line per trajectory: number of events, time of the last event and the final counts. If the
report shows a nonzero `overflow`, `negative`, `truncated_to_zero` or `stalls`, the model is outside the number range of the
hardware: use `supervise --devices cpu` for it.

## 6. Meet a deadline

`--deadline 0.5` excludes plans that are expected to take longer than 0.5 s. An expected time can be exceeded, though. Add
the probability with which the deadline must be met, and the supervisor accepts only plans for which it can state a
completion time at that probability:

```sh
python -m ssafpga supervise MODEL T -n 585 --deadline 0.5 --deadline-p 0.99
```

The time covers the job as the PC sees it, without the analysis at the start. The supervisor has two ways to know it:

- **Calculated**, for small networks on the FPGA's direct lanes. A short pilot in software gives the distribution of the
  numbers of events, and from it follows the run time. The job itself need not have run before. Only the share of the
  PC and the network is taken from earlier board jobs (111 of them for 99%). For growing cells, events or several output
  times those must be jobs of the same model and output times.
- **Observed**, for any engine: from the times of earlier runs of the same job. 90% needs at least 9 runs, 99% needs 99 and
  99.9% needs 999.

If neither is possible, the job runs anyway and the report gives the reason. A late job is never cut short, because that
would distort the statistics. A deadline does not make a CPU or GPU run more regular: it only says what can be expected.

This script collects the runs for a completion time at 90% on the CPU:

```python
from ssafpga import Model, Preferences, Session

if __name__ == "__main__":
    model = Model.load("stage0/models/vilar_oscillator.net")
    prefs = Preferences(devices=("cpu",), n=200, order=2, threads=4, deadline_s=5.0, deadline_p=0.9, metering="off")
    with Session(model, 5.0, prefs) as job:
        for seed in range(14):
            result = job.run(seed)
    print(result.plan.promise.describe())   # for example: 94.36 ms at 90 %, observed in 12 earlier runs
```

The conditions and the measured reliability are in [finishing-time promises](supervisor_scope.md#86-finishing-time-promises).

## 7. Use it from Python

```python
from ssafpga import Model, Preferences, run

if __name__ == "__main__":                      # needed on Windows, because some engines start worker processes
    model = Model.load("stage1/tests/models/decay.net")
    prefs = Preferences(devices=("cpu",), threads=2, n=256, order=2, outputs=("A()",))
    result = run(model, T=1, prefs=prefs, times=(0.5, 1), seed=73)
    for t in result.times:
        point = result.at(t)
        print(t, point["stats"]["mean"][0], point["se"]["mean"][0])
```

Use a `Session`, as in section 6, when the same model runs many times: it analyses the model once and keeps the engines
ready. The [Python API](python_api.md) describes all functions. More for particular tasks:

- [Fit rate constants](forward.md) to measured means (`ForwardModel`, or the `fit` command).
- [Exchange experiments and results](exchange.md) with other tools: SED-ML/OMEX, COPASI, CSV, HDF5.
- [Adaptive hybrid method](mfk_hybrid.md) for networks with fast and slow reactions, on the CPU or the [GPU](cuda_mfk.md).

## 8. Optional engines

**JumpProcesses (CPU).** Install Julia from the Microsoft Store (`winget install julia -s msstore`), then its packages once:

```powershell
julia --project=stage0/julia -e "using Pkg; Pkg.instantiate()"
```

The supervisor finds it at the next start. Julia compiles for some time at the first use of a model.

**GPU.** Install the CUDA toolkit and the Visual Studio 2022 Build Tools, then run `stage0\cuda\build.bat`. The file
compiles for the RTX 40 series. For another card, change `sm_89` in it to the card's architecture.

**Larger example networks.** EGFR, BCR and others come from the authors' repositories:

```sh
python stage0/fetch_third_party.py
```

This downloads five networks (MIT licence) and the RSSALib source (GPL-3.0) into `third_party/`. It takes the current
version of each and writes the commit and the checksums to `third_party/MANIFEST.json`.

**Energy.** On Windows the report includes CPU energy, and GPU energy for NVIDIA cards. The energy of the board can be measured
with a GW Instek GPP-3323 supply: `pip install -e ".[meter]"` and `--board-meter auto`
([details](python_api.md#measuring-zc706-input-energy)).

## 9. Use the ZC706 board

The board runs one of several FPGA images. Each suits another kind of network, and the supervisor picks one that fits:

| Network | Image |
|---|---|
| up to 32 reactions and 16 species | direct lanes, 5 to 9 of them |
| up to 4,096 reactions and 512 species | five lanes with the whole network on the chip |
| up to 61,440 reactions and 4,096 species | one engine with the network in the board's DRAM |
| small networks on a grid | four spatial lanes |

These are limits of storage; the model's features matter too. The [image guide](fpga_images.md) compares the images.

**Images.** They are not in the Git repository. The supervisor looks for saved images in a folder beside the checkout,
named like the checkout with `_images` added, or in `SSA_IMAGE_STORE`. Building one needs Vivado
with a licence for the board's FPGA and takes about 40 to 70 minutes: [hardware guide](hardware_guide.md). `python -m ssafpga images` checks the saved ones.

**Connections.**

1. SFP+ port P2 of the board to a 10G adapter of the PC. The board has the address 169.254.241.2. The adapter needs an address
   in the same range, 169.254.x.x with mask 255.255.0.0, which Windows normally assigns by itself.
2. If several adapters use this range, set `SSA_NET_LOCAL` to the address of the right one.
3. USB cable to the JTAG port, for loading images. Set `SSA_VITIS_BIN` if Vitis is not in its usual folder.

**Run.**

```sh
python -m ssafpga supervise stage0/models/vilar_oscillator.net 5 --devices board -n 20000 --plan-only
python -m ssafpga supervise stage0/models/vilar_oscillator.net 5 --devices board -n 20000
```

The first command only shows the plan. The second loads the image over JTAG if another one is on the board, which takes one
to two minutes, and then sends the job over the network. Later jobs reuse the loaded image. Loading replaces whatever is
running on the board.

## 10. Run the tests

The complete test suite needs all of this once:

```sh
python -m pip install -e ".[test]"
python -m ssafpga build-c --lane-b
python stage0/test_models.py
python stage0/fetch_third_party.py
```

`build-c --lane-b` compiles one more C model and does not replace the commands of section 2. Then:

```sh
python -m pytest stage1 compiler tests
```

It takes about three minutes. Tests of optional tools that are not installed are skipped. No test uses the board.

## 11. When something goes wrong

| Message or symptom | Cause and remedy |
|---|---|
| `lane_a.exe` is missing | Compile the engines ([section 2](#2-install)). |
| `supervise` stops with "file not found" (`WinError 2`) | One of the three programs in `study/` is not compiled ([section 2](#2-install)). |
| `No module named 'numpy'` after setting the PATH | The MSYS2 folder comes before your Python on the PATH and has a Python of its own. Add it at the end, as in section 2. |
| gcc ends at once without a message | Its folder is not on the PATH, so it does not find its own DLLs. |
| undefined reference to `log` or `pow` | `-lm` is missing at the end of the gcc command. |
| A plan does not contain the engine you expect | The line that starts with "analysis" names the reason for each engine left out. |
| The board is not used | Run `python -m ssafpga images`, then `supervise MODEL T --devices board --plan-only` and read the reason. |
| The board does not answer | Check its power, the SFP+ link and `SSA_NET_LOCAL`. |
| JTAG is busy | Another Vivado or Vitis tool holds the cable. Close it first. |
| No completion time is given | Too few earlier runs, or the times changed. The report gives the reason ([section 6](#6-meet-a-deadline)). |

Problems of the low-level board tools are in the [hardware guide](hardware_guide.md#when-something-goes-wrong).
