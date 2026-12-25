<p align="center"><img src="docs/assets/logo.png" width="116" alt="SSA project logo"></p>

# Heterogeneous simulation of stochastic reaction networks

Simulate ensembles of chemical reaction networks on **CPUs, CUDA GPUs and the Zynq ZC706**.
Load a BioNetGen `.net` or SBML model, choose the outputs and accuracy you need,
and let the supervisor compare compatible engines. You can also restrict a run to one device.

[User guide](docs/user_guide.md) · [Python API](docs/python_api.md) · [CLI](docs/command_reference.md) · [Examples](docs/examples.md) · [Work plan](docs/work_plan.md)

## Run a first ensemble

Use Python 3.10 or later and GCC with OpenMP. Run these commands from the checkout.
Keep the install editable so the package can use the compiler, stage code and studies in place.

```sh
python -m pip install -e .
python -m ssafpga build-c
python -m ssafpga info stage1/tests/models/decay.net
python -m ssafpga supervise stage1/tests/models/decay.net 1 --devices cpu --threads 2 -n 256 --order 2 --times 0.5 1 --outputs "A()" --seed 73 --json decay.json
```

This model starts with eight molecules. Each decays independently at unit rate.
The expected count at time 1 is `8/e ≈ 2.94`. Compare the sample mean with that value
using the reported standard error. The same experiment in a Python script looks like this.

```python
from ssafpga import Model, Preferences, run

if __name__ == "__main__":
    model = Model.load("stage1/tests/models/decay.net")
    prefs = Preferences(devices=("cpu",), threads=2, n=256, order=2, outputs=("A()",))
    result = run(model, T=1, prefs=prefs, times=(0.5, 1), seed=73)
    for t in result.times:
        point = result.at(t)
        print(t, point["stats"]["mean"][0], point["se"]["mean"][0])
```

Omit `--devices cpu` to consider all available devices. Add `--plan-only` to inspect the
choice before production. Planning can run pilots. Use `ssafpga simulate` for the
[bit-exact C model](stage1/README.md) of a direct FPGA lane.

## System architecture

![A shared compiler and supervisor route ensembles to CPU, CUDA and ZC706 engines, then combine and validate the results.](docs/assets/system.svg)

The compiler preserves model features in a common intermediate representation (IR).
The supervisor checks each engine against those features, the requested time grid and
the available hardware. It estimates time and energy, assigns trajectories and merges
moments with standard errors. The result records the chosen methods and execution costs.

- **Exact methods** are the default. Options include Gillespie's direct method and rejection
  SSA. Hardware uses finite-precision arithmetic verified against matching software models.
- **Approximate methods** such as tau leaping and [spatial splitting](docs/voxel_lane.md)
  require a positive bias tolerance. The [validation policy](docs/python_api.md#checking-an-approximation)
  compares selected outputs with exact samples and reports unresolved checks.
- **Model support** varies by engine. The [compiler](compiler/README.md) and
  [work plan](docs/work_plan.md) describe growth, events, higher-order reactions,
  rational laws, [rate rules](docs/w3b_rate_rules.md) and spatial models.

## System roadmap

The [release roadmap](docs/work_plan.md#release-roadmap-and-current-priorities)
tracks scientific features separately from W7 FPGA images and ARM servers.
System v19 adds two opt-in paths. [Adaptive MFK–SSA](docs/mfk_hybrid.md)
runs on CPU or the [CUDA prototype](docs/cuda_mfk.md) and checks its
approximation against independent exact trajectories.
[Statistical stopping](docs/stopping.md) ends an exact ensemble when the
selected population means meet a simultaneous absolute error target or
the trajectory cap is reached. [Exact batches on CPU, persistent CUDA
and ZC706 over 10G](docs/v19_execution.md) support both paths.
The [programmable W7 v27](docs/w7_ddr_ext.md) and [v28](docs/w7_ddr_sparse.md)
images support up to 61,440 reactions and 4,096 species. System v20 covers large-scale spatial
simulation and checkpointing.

For W8, [fit rate constants to measured means](docs/forward.md) with
`ForwardModel` or the `fit` command. [Exchange experiments and results](docs/exchange.md)
with SED-ML/OMEX, COPASI, CSV and HDF5.

```powershell
ssafpga supervise stage1/tests/models/decay.net 1 --times .3 1 -n 8192 --stop-atol .3 --order 2 --csv decay.csv
```

## ZC706 execution over 10G

**[Compare FPGA images and ARM servers](docs/fpga_images.md)** by workload,
capacity, image ID, server version and build or launch switch.

The supervisor can reuse a running image or load a compatible
[saved bundle](stage3/README.md#saved-10g-images). JTAG bootstraps a new image.
Jobs, polling and results travel over the SFP+ Ethernet link. The release store
sits outside the checkout and pairs each bitstream with its ARM server and startup files.

| Family | Capacity per model | How it runs |
|---|---|---|
| [Direct](docs/board_tier1.md) | 16, 24 or 32 reactions × 16 species | 9, 7 or 5 W5 lanes respectively, each interleaving 64 trajectories. W5b adds affine sources and thresholds. |
| [Spatial](docs/voxel_lane.md) | 16 reactions × 16 species per local network | Four lanes with voxel slots and optional first-step refinement |
| [Resident RSSA](docs/w7_design_b.md#autonomous-five-lane-service) | 4,096 reactions, 512 species | Five autonomous lanes, up to 320 concurrent trajectories |
| [DDR-backed RSSA](docs/w7_ddr_parallel.md) | 61,440 reactions, 4,096 species on v27–v40 | One hierarchical selector, 16 trajectories, up to 128 blocks and five resident subtrees |

These are geometry limits. The supervisor also checks reaction features, arithmetic,
memory layout and firmware. For large coupled networks, a mass fluctuation kinetics (MFK)
pilot estimates activity and helps choose blocks. The FPGA generates proposals and random
draws, selects reactions and tests acceptance. [Version 17](docs/w7_ddr_flow.md)
starts a new round every 50 clocks while proposals hit resident blocks and
bounds hold. [Version 16](docs/w7_ddr_pipe.md)
overlaps PL DRAM reads with reaction searches and prefetches dependency lines
during population scans. The [v15 image](docs/w7_ddr_mig.md)
reads cold descriptors and dependency lists from the PL DDR3 SODIMM. It
monitors die temperature and restores the model from PS DDR after recalibration.
The [v14 image](docs/w7_ddr_hp.md) fetches cold descriptors through HP0.
The [v13 fallback](docs/w7_ddr_auto.md) uses the ARM for misses.
Repeated runs reuse compiled models, adjust block
residency from measured proposals and skip uploads when the board already
holds the same model.

Inspect installed bundles and plan a layout offline. The BCR example requires
`python stage0/fetch_third_party.py` first.

```sh
ssafpga images
ssafpga partition third_party/catalyst_models/BCR.net 0.1
```

## Measured board performance

Accepted events per second on the physical ZC706 at 200 MHz. Host rates include 10G
communication with the image already running. The DDR comparison reuses an uploaded model.

| Workload | Configuration | Host rate |
|---|---|---:|
| [egfr_net](docs/w7_design_b.md#autonomous-five-lane-service) | Five resident lanes, v10 | 582.9 M/s |
| [multisite2](docs/w7_design_b.md#autonomous-five-lane-service) | Five resident lanes, v10 | 295.4 M/s |
| [BCR](study/results/w7_ddr_pl_bcr16.json) | ARM proposals, v12 | 0.734 M/s |
| [BCR](study/results/w7_ddr_pl_bcr16.json) | FPGA proposals, four resident blocks, v12 | 17.414 M/s |
| [BCR](docs/w7_ddr_auto.md#zc706-measurements) | Autonomous repair, four reused blocks, v13 | 19.107 M/s |
| [BCR](docs/w7_ddr_hp.md#four-block-follow-up) | Direct HP0 reads, four reused blocks, v14 | 20.839 M/s |
| [BCR](docs/w7_ddr_mig.md#zc706-results-over-10g) | PL DDR3, four reused blocks, v15 | 20.677 M/s |
| [BCR](docs/w7_ddr_pipe.md#zc706-results-over-10g) | Pipelined PL DDR3, four reused blocks, v16 | 20.770 M/s |
| [BCR](docs/w7_ddr_flow.md#zc706-results-over-10g) | Overlapping rounds, four reused blocks, v17 | **43.804 M/s** |
| [BCR](docs/w7_ddr_wide.md#zc706-results-over-10g) | Concurrent cold search, four reused blocks, v18 | **43.749 M/s** |
| [61,440-reaction decay](study/results/w7_wide_18_decay60.json) | Five resident blocks, v18 | 2.716 M/s |
| [61,440-reaction decay](study/results/w7_prefetch_19_decay60.json) | Concurrent repair reads, v19 | 3.235 M/s |
| [61,440-reaction decay](study/results/w7_pair_20_decay60.json) | Paired cold selection, v20 | 4.456 M/s |
| [61,440-reaction decay](study/results/w7_quad_21_decay60.json) | Four-way cold selection, W7 v21 | **5.337 M/s** |
| [61,440-reaction decay](study/results/w7_burst_22_decay60.json) | Eight-way cold selection and pipelined repair, W7 v22 | **6.440 M/s** |

[W7 v28](docs/w7_ddr_sparse.md) tightens rejection bounds for sparse
low-copy networks. On full FcεRI at T=100, warm 10G throughput rose from
38,191 to **726,123 accepted events/s**, and board energy fell from 424.4
to **20.3 µJ/event**. Use `--sparse` for v28. Its 166.67 MHz clock costs
about 16% on EGFR and BCR, where the 200 MHz v27 image remains faster.
The [supervisor](docs/w7_activity.md) uses population counts and
reaction rates to choose the DDR image. The [population rule](docs/w7_holdout.md)
missed fast reactions involving fixed or initially empty reactants in
Jak2 and APC. The new selector detects excess padding in both Jak2 inputs
and runs a bounded C pilot for APC. It keeps BCR and EGFR on v27.
Reuse a `Session` to pay the classification cost once per model snapshot.

The [bounded MFK layout pilot](docs/w7_layout.md) limits planning to
64 accepted steps and 512 derivative evaluations. Across 15 published
network and horizon combinations on the ZC706 over 10G, summed cold
execution time fell from 311.14 to 40.71 s with the matching images
already loaded. Fyn at T=100 fell from 152.01 to 2.61 s. The FPGA still
simulates the complete network to the requested horizon.

For repeated 10G runs, set `Preferences(board_runs=6)` in a reusable
`Session` to budget for six calls. [Adaptive partition refinement](docs/w7_refine.md)
uses FPGA proposal and repair counters to choose page boundaries and
resident blocks. Warm throughput improved 34% for Lyn 745 and 27% for
Fyn at T=10. Across all 15 published cases, the measured six-call gain
was only 0.8%. The default keeps the original layout policy.

[W7 v40](docs/w7_rapid.md) shortens proposal rounds from 50 to 42 clocks
and fetches dependency lines during population scans. On the ZC706 over
10G, throughput across five prepared models rose 12.0% over v39 including
switches, repeats and rate edits. On the 58,276-reaction FcεRI model,
repeat throughput rose 9.6%. Rate edits on Lu and Jia took longer on
average. Select `images.W7_DDR_RAPID` to use the new image.

[W7 v39](docs/w7_restore.md) tracks changed selector groups and restores
only population slots that need initialization or differ from their next
starting values. On the ZC706 over 10G, FcεRI two-rate throughput improved
2.36% over v38. Unchanged repeats on that network were essentially flat.
Lu and Jia benefited most from lower setup cost across many short runs.
The report covers all five models, including thermal recovery times.

[W7 v38](docs/w7_offset.md) updates descriptor pairs at arbitrary PL DDR
addresses. Changing one late FcεRI rate on the ZC706 over 10G reduced
writes from 45,852 lines to two and median 16-trajectory elapsed time
from 215.03 to 186.52 ms. A two-rate edit shared across 96 trajectories
improved throughput by 2.2% in matched repeat trials. The report includes
the original runs with thermal recovery and all five published models.

[W7 v37](docs/w7_resident.md) keeps up to 16 packed networks or parameter
versions in PS DDR. Call `plan.with_rates({index: new_rate})` to create a
trial with the same topology, volume laws and layout. The ARM can switch
models or apply a short list of edits without another full upload.

[W7 v36](docs/w7_compiled.md) caches compiled networks and volume
descriptors across Python sessions. The ARM checks whether the requested
model is still staged before the host skips an upload. Select
`variant=images.W7_DDR_COMPILED` in `w7_envelope.compile_model` to use it.

[W7 v35](docs/w7_groups.md) lets the ARM schedule up to 256 independent
trajectory groups per 10G job once interval selection settles. On the
five-model first-use panel the same FPGA bitstream ran the ensembles
in 5.863 s versus 6.852 s on v34. Most of the savings came from Lu and
Jia, each with 4,096 trajectories. Use the v35 server and
`plan.run_groups(link, seeds)` to opt in.

[Interval selection](docs/w7_intervals.md) on the [W7 v34 image](docs/w7_envelope.md)
uses FPGA proposal counts and setup traffic to choose between 1 and 32
intervals. Matching ensembles reuse local counter history. The compiler
packs each rate once and skips layout search for networks that fit in
the resident pages. Use `ssafpga.w7_envelope.compile_model` for this
experimental path.

[W7 v32 and v33](docs/w7_boundary.md) offer two ways to reduce the cost
of time-varying volumes. v32 updates affected bounds between intervals.
v33 can evaluate a programmable rate multiplier at each proposed event
time on the FPGA. Both retain the DDR-backed network and 16 trajectory
slots. Use `ssafpga.w7_thinning.compile_model` to opt into the v33 path.

[W7 v31](docs/w7_volume.md) adds an experimental Python and ARM path
for time-varying compartment volumes on the v30 FPGA. It approximates
linear and exponential volume laws with interval-averaged reaction rates.
The report compares growth models with continuous moment equations and
tests additional volume perturbations on EGFR, FcεRI and ST against
CPU thinning. Select this approximation explicitly with
`ssafpga.w7_volume.compile_model`.

[W7 v30](docs/w7_ddr_parallel.md) skips provably zero propensity
products and interleaves two repair pipelines. On the ZC706 over 10G,
the 15 published network and horizon cases took 97.48 s versus 102.57 s
on v29, a 5.2% gain in aggregate end-to-end throughput. Set
`SSA_W7_PARALLEL=1` to prefer the archived image. Three additional
[fixed-compartment models](docs/w7_compartments.md) matched the C
reference on every final species count.

[W7 v29](docs/w7_ddr_overlap.md) overlaps population scans with the
previous repair row and reports evaluations and mass changes per block.
Across 15 published network and horizon combinations on the ZC706 over
10G, aggregate end-to-end throughput rose 10.7% over v27/v28. The six
long cases gained 15.5%. Short runs varied with host setup, and the two
dense models ran faster on the v27 device. Set `SSA_W7_OVERLAP=1` to
prefer an archived v29 image for DDR jobs.

[W7 v27](docs/w7_ddr_ext.md) runs the full 58,276-reaction, 3,744-species
FcεRI network. On the ZC706 over 10G, ARM batching and lossless readback
raised median end-to-end throughput from 40.22 to 45.40 M events/s on
EGFR and from 40.20 to 45.20 M events/s on BCR. The report includes
power, recalibration costs, CPU co-runs and the low acceptance rate on
FcεRI. Select the image with `--ext` in the DDR board tool.

[W7 v26](docs/w7_ddr_guard.md) records the first FPGA fault, enables
memory banks on demand and starts cold selection earlier. In fresh
10G measurements versus v25, idle PL core and BRAM power fell from
**4.735 to 3.402 W**. On 1,024 trajectories of the 61,440-reaction
decay case, warm file-to-JSON time fell from **3.235 to 3.159 s** and
board input energy from **2.963 to 2.579 µJ/event**. Select the archived
diagnostic image with `--guard` in the W7 board tools.

[W7 v25](docs/w7_ddr_compact.md) adds programmable compact repair records
and a 16-way group search. On the ZC706, 61,440-reaction strided repair
reached **2.047 M events/s** (+27% over v24). Gross PL core and BRAM
energy fell 8% and board energy fell 19% per event. BCR and coupled
EGFR used more energy. The supervisor still prefers v24 after an
[intermittent FPGA fault](docs/w7_ddr_compact.md#verification-and-open-issue)
on v25. Both images are available separately.

[W7 v24](docs/w7_ddr_window.md) expands programmable repair prefetch to
32 tokens sharing seven reads. At 61,440 reactions, staged throughput
rose **10.3%** on long repairs and **8.5%** on strided repairs versus
v23. For 1,024 diffuse decay trajectories, median file-to-JSON time
fell from **3.426 to 3.333 s**. The [energy comparison](docs/w7_ddr_window.md#power-boundaries)
separates board input, PL core and BRAM, five monitored rails and
Vivado estimates with simulated switching activity.

[W7 v23](docs/w7_ddr_ii2.md) adds a two-clock repair pipeline and
per-group memory stall counters. Matched 10G runs raised staged throughput
from **16.71 to 19.02 M/s** for 16,384 reactions with local metadata
and from **1.39 to 1.48 M/s** for 61,440 with strided repair. On 1,024
diffuse decay trajectories, the file-to-JSON median fell from 3.478 to
3.433 s and gross board energy rose from 3.001 to 3.056 µJ/event.

In a [matched v21 and v22 comparison](docs/w7_ddr_burst.md), the 1,024-stream
decay workload took **4.209 / 3.657 s** from file to JSON. Gross board
energy fell from **3.528 to 3.187 µJ/event**. Indexed rate changes in a
compiled [Python session](docs/python_api.md) cut time per sweep point
from **403 to 97 ms**. Workloads already served almost entirely by
resident blocks saw little change in FPGA time.

The [W7 v20 and v21 comparison](docs/w7_ddr_quad.md) used fresh measurements
on both images. For 1,024 decay trajectories the warm file-to-JSON time
fell from **4.653 to 3.960 s**. Gross board energy per accepted event fell
from **3.936 to 3.357 µJ**. BCR showed little benefit. The short-job
rates in the table exclude file parsing and JSON serialization.

In the [v19 and v20 comparison](docs/w7_ddr_pair.md), searching two entries
per clock reduced FPGA time for the decay model from **82.42 to 57.28 ms**.
With 1,024 trajectories the public supervisor took **6.225 / 4.681 s**
from file to JSON on warm repeats. Whole-board energy measured at the
12 V supply fell from **5.124 to 3.914 µJ per accepted event** over
the same interval. Fully resident BCR saw little change.

To meter production on a GW Instek GPP-3323, install
`python -m pip install -e ".[meter]"` and add `--board-meter auto` to
`ssafpga supervise`. The [meter reader](docs/python_api.md#measuring-zc706-input-energy)
samples CH1 over USB and leaves the output settings unchanged.
[Energy at the board input](docs/board_energy.md) compares the direct, array
and voxel images with the CPU and GPU on the same jobs.
[Board, GPU and CPU on the same requests](docs/device_comparison.md) covers larger
networks, repeatability and the supervisor's choices.

In the [matched v18 and v19 tests](docs/w7_ddr_prefetch.md#zc706-results-over-10g),
the 61,440-reaction decay model spent **27.00 ms on repairs with v18 and
9.31 ms with v19**. Staged throughput increased 19.9% and repeat Python
session time fell from 124 to 104 ms. Adaptive BCR already fits the local
repair memory and stayed at 87.36 ms in the FPGA. A separate
[supervisor change](docs/w7_ddr_prefetch.md#separate-supervisor-measurement)
cut repeated file-to-JSON calls on the large decay model from 2.20 s to
269 ms when a matching board measurement was available.

The [matched v17 and v18 tests](docs/w7_ddr_wide.md#zc706-results-over-10g)
show the benefit when selected blocks are outside the cache. With zero
resident blocks, staged BCR throughput rose from **5.28 to 6.40 M/s** and
repeat file-to-JSON time fell from 911 to 762 ms. Adaptive BCR had no
misses on either image and stayed near 44 M/s. The new image fits 50%
more reactions by keeping some repair records in PL DDR3.

In the [matched v16 and v17 tests](docs/w7_ddr_flow.md#zc706-results-over-10g),
staged BCR throughput rose from 20.61 to 43.80 M events/s. With no
resident blocks, both images achieved about 5.3 M/s. Repeated BCR calls
through the public supervisor fell from **2,258 to 210 ms** including
file loading and JSON serialization. Host changes alone reached 325 ms
on v16. A [reusable Python session](docs/python_api.md#repeated-ensembles)
took 117 ms on v17. These repeat times reuse a recent idle power sample.
Use `--metering fresh` to measure a new baseline on each run.

In the [matched v15 and v16 tests](docs/w7_ddr_pipe.md#zc706-results-over-10g),
repeated BCR file-to-JSON time fell from **602 to 285 ms**. The optimized
Python path alone reached 289 ms on v15. With zero resident blocks,
pipelined reads raised staged throughput from 2.392 to 5.302 M/s and
file-to-JSON time fell from 2.250 to 0.905 s. The v16 image fits 40,960
reactions and five resident blocks.

The [matched v14 and v15 tests](docs/w7_ddr_mig.md#zc706-results-over-10g)
show where PL DDR3 helps. With all 5.47 million descriptors fetched from
DRAM, staged throughput rose from 1.496 to 2.393 M/s and repeated
file-to-JSON time fell from **3.333 to 2.259 s**. With the default four
blocks resident, every proposal hit on chip. Staged throughput fell 0.8%
and repeated execution took 606 ms versus 596 ms on v14. Moving the
dependency lists to PL DDR3 freed 63 BRAM tiles.

In the [v13 and v14 comparison](docs/w7_ddr_hp.md#zc706-results-over-10g),
direct DDR reads reduced repeated BCR file-to-JSON time from 1.160 to
0.673 s with one block resident. The default four-block layout had zero
misses. It gained 9.15% in staged throughput over 20 repeats, with little
change in total execution time (618 to 609 ms).

BCR has 24,388 reactions and 1,122 species. At T = 0.1 the 16-stream run accepted
4,428,967 events. On v12, FPGA proposals improved staged host throughput **23.74×** on
the same image. Including upload gives 13.32 M/s. Including compilation, MFK and
upload for a single launch gives 1.37 M/s. A cold image change took 92.6 s separately.
See the [measurement protocol and controls](docs/w7_design_b.md#ddr-proposal-measurements)
for simulation time, cache misses and verification against C.

In [matched v12 and v13 tests](docs/w7_ddr_auto.md#zc706-measurements),
repeated BCR jobs over 10G improved from 17.380 to 19.107 M/s. From model
file to JSON, median repeated time fell from **2.677 to 0.611 seconds**
on the direct DDR path and from **6.218 to 2.516 seconds** through the
supervisor. First direct execution took 3.336 seconds on v13, about 100 ms
longer than on v12. These timings exclude the image change.

<details>
<summary>Earlier direct-lane energy measurements and software baselines</summary>

These 2026-12-16 runs predate W5. The 16×16 build then had ten lanes.
The board readings cover the FPGA fabric supply rails only. ARM, DDR and
12 V input losses are excluded. The software figures use CPU package or GPU board
power, so the energy measurements have different boundaries.

| Image | Workload | Events/s | nJ/event, gross | nJ/event, net of idle |
|---|---|---:|---:|---:|
| 10 lanes, 16×16 | Vilar oscillator × 10 | 1.99 × 10⁹ | 4.6 | 2.7 |
| 7 lanes, 24×16 | multistate × 7 | 1.40 × 10⁹ | 6.0 | 3.5 |
| 5 lanes, 32×16 | 32-reaction chain × 5 | 1.00 × 10⁹ | 6.4 | 3.3 |

| Baseline | Events/s | nJ/event, gross | nJ/event, net |
|---|---:|---:|---:|
| 20-thread CPU, JumpProcesses Direct | 2.5 × 10⁸ | 339 | 142 |
| GPU ensemble direct method (CUDA, float) | 2.1 × 10⁹ | 50.7 | 25.5 |

See the [baseline study](stage0/README.md) and [board measurements](stage3/README.md).

</details>

## Verification and tools

```sh
python -m pip install -e ".[test]"
python stage0/test_models.py
python -m pytest stage1 compiler tests
```

The suite covers model import, statistical checks, scheduling and hardware interfaces.
For hardware development, use [RTL simulations](stage2/README.md) and the
[board checks](stage3/README.md) to compare records, counters and final populations
against matching references. Statistical checks cover distributional agreement
when engines use different random streams.

- The FPGA flows use Vivado and Vitis 2026.1 on Windows. For 10G, connect a host
  adapter on the board's link-local subnet (`169.254.0.0/16`). Run `ssafpga config`
  for tool paths and see the [environment settings](docs/command_reference.md#5-environment-variables).
- CUDA, Julia with JumpProcesses and Catalyst, and a JDK for RSSALib are optional
  for their respective engines and baselines. Use `pip install -e ".[copasi]"`
  for the optional COPASI checks.

## Layout

| Folder | Contents |
|---|---|
| [ssafpga/](ssafpga/) | Python API and the `ssafpga` command |
| [docs/](docs/) | User guide, command reference, API reference, examples, theory digest, literature survey, design-space estimates, model interface, original project plan |
| [compiler/](compiler/README.md) | SBML import and export, COPASI cross-check |
| [stage0/](stage0/README.md) | CPU and GPU baselines (Julia JumpProcesses, RSSALib, CUDA) with energy measurement |
| [stage1/](stage1/README.md) | Bit-exact Python and C model of the lane, precision study, exact tests |
| [stage2/](stage2/README.md) | RTL (lane, multi-lane top, record DMA), testbenches, simulation and synthesis scripts |
| [stage3/](stage3/README.md) | ZC706 top, block design, ARM programs, board runner, board results |
| [refs/](refs/README.md) | Pointers to source documents (no PDFs are committed) |
| [include/](include/) | `ssa_moments.h` contains the merge-ready moment accumulators every engine shares |
| [tests/](tests/) | Tests of the Python API and command |
| [study/](study/) | MFK planning, performance experiments and recorded measurements |

## Third-party inputs

`stage0/fetch_third_party.py` downloads RSSALib (GPL-3.0) and the Catalyst 2023 benchmark networks
(MIT) into `third_party/`, which is not committed. Each keeps its own license. The Vilar oscillator
model in `stage0/models` was written from the published parameters (Vilar et al., PNAS 2002).

## License

[MIT](LICENSE)
