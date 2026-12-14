# Stage 0: baselines on this PC

**Goal** ([design_space.md §7](../docs/design_space.md)): events/s and **joules per event** for the best
CPU and GPU simulators on the benchmark models. These are the bars the board must beat on energy.
No board work happens in this stage.

## Tools

| File | What it does |
|---|---|
| [fetch_third_party.py](fetch_third_party.py) | Fetches RSSALib (GPL-3.0) and the five Catalyst 2023 benchmark networks (MIT) into `third_party/` (git-ignored), pinned by commit and SHA-256 in `third_party/MANIFEST.json` |
| [bngnet.py](bngnet.py) | Reads a BioNetGen `.net` into the canonical form `a_j = c_j Π C(x_i, n_ij)`. Writes RSSALib model text (`--rssalib`), JSON (`--json`) and flat tables with dependency graph for the GPU code (`--flat`). Prints network statistics. |
| [test_models.py](test_models.py) | Writes two `.net` networks with exact answers (birth–death; closed dimerisation 2A ⇌ B, which tests the A + A convention) and their exact moments |
| [energy.py](energy.py) | Runs one benchmark command and measures CPU-package (RAPL) and GPU-board (NVML) energy. Takes the work count from the command's JSON. Measures only between `@@ENERGY_START`/`@@ENERGY_STOP` if the command prints them. Refuses to run if the idle package power shows other work running. Appends to `results/energy_runs.jsonl`. |
| [julia/run_ssa.jl](julia/run_ssa.jl) | Catalyst/JumpProcesses ensembles (Direct, SortingDirect, RSSA, RSSACR, NRM, DirectCR) over threads, set up as in the Catalyst 2023 benchmark. `count` mode counts events; `time` mode times without counting. |
| [cuda/ssa_dm.cu](cuda/ssa_dm.cu), [cuda/build.bat](cuda/build.bat) | GPU ensemble direct method: one thread per trajectory, dependency graph, linear search, cuRAND Philox. `ssa_dm_f32.exe` uses float accumulators, `ssa_dm.exe` double. |
| [java/RssaBench.java](java/RssaBench.java) | RSSALib ensembles over a thread pool. Reads RSSALib's own counters: events, candidates (acceptance) and bound updates. Build: `javac -cp third_party/RSSALib/dist/RSSALib.jar -d stage0/java/build stage0/java/RssaBench.java`. Run with classpath `RSSALib.jar;dist/lib/*;stage0/java/build`. JDK: Microsoft OpenJDK 21 portable, under `%USERPROFILE%/tools/jdk-21.0.13.1+2`. |

## Measurement rules

- **Energy.** The CPU package comes from the Windows Energy Meter accumulator
  `\Energy Meter(RAPL_Package0_PKG)\Energy`.
  - Its unit is the **picowatt-hour**, not the picojoule; this was checked against the counter's own
    `Power` reading.
  - DRAM reads 0 on this PC, so CPU figures exclude memory.
  - The GPU figure is NVML total board energy, plus the host package while it waits. The host
    blocks instead of spinning (`cudaDeviceScheduleBlockingSync`).
  - Gross and net (idle-subtracted) energy are both recorded. The claim uses gross.
- **Events** are reaction firings.
  - The GPU and RSSALib codes count them in the timed run.
  - Julia counts in a separate `count` run, because the counting callback slows the solver. The
    count per trajectory is a property of the model and T, not of the exact method.
  - CPU and GPU counts agree: birth–death 3,901.5 ± 0.6 against 3,899.4 per trajectory;
    dimerisation 274.2 against 273.3.
- **Correctness before timing.** Every engine must pass the exact tests in `test_models.py`
  before its numbers count.
- **A quiet machine.** The CPU figures need nothing else running. `energy.py` refuses above 20 W
  idle package power.

## Status (2026-12-14)

| Check | Result |
|---|---|
| Exact tests, GPU (double and float) | Pass at 10⁵ trajectories: birth–death mean/variance z = −1.7/−1.6; dimerisation mean/variance z = −1.3/+1.4 |
| Exact tests, Julia Direct, SortingDirect, RSSA, RSSACR | Pass at 2 × 10⁴ trajectories (all \|z\| ≤ 1.1) |
| GPU float vs double, multisite2, same seed | 64 species, RMS z 0.81, max \|z\| 2.1; events agree to 7 ppm |
| Exact tests, RSSALib DM, RSSA, RSSA_CR, RSSA_Binary | Pass at 2 × 10⁴ trajectories (dimerisation mean A 26.31–26.37 vs exact 26.36; birth–death 99.93/99.78) |
| **RSSALib PRSSA** | **Fails on homodimerisation:** dimerisation mean A 24.75 ± 0.03 against exact 26.36, and the event count is 12 % high. The error is not a simple doubling of the rate (that would give 21.6). Passes without homodimers: birth–death, and agrees with DM/RSSA_CR on multistate. **Excluded on BCR and egfr_net**, which have 137 and 24 homodimerisation reactions. |
| Event counts across engines | multistate T = 50: Julia 70,090, GPU 70,100, RSSALib 70,080–70,125 per trajectory |

**Exploratory GPU throughput.** These are RTX 4060 Ti figures, measured while other work loaded
the CPU; the GPU throughput is not affected much. They are not baselines yet: no energy, and
ensemble sizes not yet tuned.

| Model (species/reactions) | Trajectories | events/s, float | events/s, double |
|---|---:|---:|---:|
| multistate (9/18) | 262,144 | 1.9 × 10⁹ | 1.15 × 10⁹ |
| multisite2 (66/288) | 16,384 | 2.2 × 10⁸ | 1.2 × 10⁸ |
| multisite2 | 65,536 | 4.0 × 10⁷ | 4.0 × 10⁷ |
| egfr_net (356/3,749) | 2,048 | 4.1 × 10⁷ | – |
| BCR (1,122/24,388) | 1,024 | T = 1 did not finish in 600 s | – |

- multistate at 1.9 × 10⁹ events/s equals the published RTX 6000 Ada figure for the 9-species
  Vilar oscillator (Vilar & Saiz 2026), so the GPU baseline is competitive.
- The GPU is cache-bound. multisite2 runs 5× slower when its propensity arrays (75 MB at 65k
  trajectories) no longer fit the 32 MB L2. Ensemble size must be tuned per model.

**Events per trajectory** (Julia RSSACR counting runs, `results/event_counts.json`):

| Model | T | Events per trajectory | Note |
|---|---:|---:|---|
| multistate | 50 | 7.01 × 10⁴ | |
| multisite2 | 10 | 2.62 × 10⁵ | |
| egfr_net | 10 | 2.57 × 10⁶ | |
| BCR | 100 | 2.36 × 10⁸ | about 10 M events/s on one thread (RSSACR, while counting, on a loaded machine) |
| fceri_gamma2 | 10 | 8.7 × 10³ | per-trajectory set-up dominates; needs a much longer T |

**BCR's event rate decays after a transient** (resolves most of an apparent discrepancy).
- T = 100: 2.36 × 10⁸ events per trajectory, an average of 2.4 × 10⁶ events per time unit.
- T = 1,000: 7.56 × 10⁸ events per trajectory (4 trajectories, range 7.52–7.59 × 10⁸). From T = 100
  to 1,000 the rate is therefore about 5.8 × 10⁵ events per time unit, 4× lower.
- At a steady 2.4 × 10⁶ per unit, the published Catalyst RSSACR run (T = 15,996 in 428 s, one core)
  would have meant an implausible 88 M events/s. With the decay, its event count is at most about
  9.5 × 10⁹, which gives at most about 22 M events/s on one core.
- Our counting runs give about 8.4 M events/s per thread. They carry the counting callback and ran
  on a loaded machine, so the remaining gap of up to 2.6× is for the quiet-machine timed run to
  settle.
- Consequence for the benchmark: J/event on BCR depends on the time window. The protocol must
  either fix the window (the published T = 15,996) or report the early and late phases separately.

**RSSALib speed.** About 2 × 10⁶ events/s per thread on multistate, roughly 8× slower than
JumpProcesses. It is a correctness and algorithm-statistics reference (acceptance, bound updates),
not a speed bar.

## Blockers

1. **A quiet CPU.** Other simulations (ngspice) hold the package at 80–87 W. CPU baselines wait
   until they finish.

## Next

1. Benchmark protocol per model:
   - end time T so a 1-thread run lasts 30–60 s;
   - ensemble sized for 20 threads and for the GPU's L2;
   - methods Direct, SortingDirect, RSSA, RSSACR, plus RSSALib's RSSA family.
2. CPU tau-leaping baseline (approximate methods are in scope).
3. Add the Vilar oscillator (9/16) to compare directly with the GPU literature figure.
4. A results table in joules per event; then stage 1.
