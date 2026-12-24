# Reducing the cost of time-varying volumes on W7

[ZC706 timings](../study/results/w7_boundary.json) ·
[Benchmark and checks](../study/w7_boundary.py) ·
[Model definitions, papers and v31 results](w7_volume.md) ·
[v32 bring-up](../study/results/w7_incremental_bringup.json) ·
[v33 bring-up](../study/results/w7_thin_bringup.json)

## Results on the ZC706 over 10G

**Incremental repair reduced end-to-end time on all five models while
preserving the v31 window results.** FPGA thinning ran faster on four
models. For ST the incremental window method remained faster. The v33
image supports both methods, so users can switch without reprogramming.

Each cell below gives **seconds / million accepted events per second**,
including setup and host work. v31 and v32 both use 16 rate windows,
the resolution validated against the continuous references in the
[v31 study](w7_volume.md). v33 evaluates rates at proposal timestamps.
The last two columns divide v31 time by the new time. Thinning changes
the simulated process and event counts, so the time ratios can differ
from the throughput ratios.

| Model | v31 | v32 | v33 thinning | v32 speedup | v33 speedup |
|---|---:|---:|---:|---:|---:|
| EGFR | 1.536 / 10.935 | 1.056 / 15.911 | 0.760 / 22.102 | 1.46× | 2.02× |
| FcεRI Gamma 2 | 15.322 / 0.0575 | 8.149 / 0.1081 | 4.548 / 0.2019 | 1.88× | 3.37× |
| ST | 2.982 / 8.368 | 2.867 / 8.704 | 3.999 / 6.240 | 1.04× | 0.75× |
| Lu | 4.311 / 0.4754 | 1.572 / 1.3037 | 0.601 / 3.4285 | 2.74× | 7.18× |
| Jia | 4.358 / 0.0151 | 1.348 / 0.0489 | 0.585 / 0.1139 | 3.23× | 7.45× |

The three signalling experiments together took 19.840, 12.071 and
9.307 seconds respectively, or 2.149, 3.532 and 4.585 million events/s.
Across all five, time fell from 28.509 to 14.991 and 10.493 seconds.
These totals depend on the trajectory counts chosen for each experiment.
The two passes measure timing variability only. On FcεRI they took
15.164 and 15.479 s for v31, 8.141 and 8.157 s for v32, and 4.557 and
4.539 s for v33 thinning.

### Where the time went

The three numbers in each grouped column follow v31, v32, v33 thinning.
The evaluation fraction includes a full first window for each group.
The final column measures the 16-window control on the new v33 image.

| Model | v32 bounds evaluated | Board setup (s) | Device only (million events/s) | v33 windows (s) |
|---|---:|---:|---:|---:|
| EGFR | 40.1% | 0.820 / 0.345 / 0.014 | 41.04 / 41.04 / 31.82 | 1.074 |
| FcεRI Gamma 2 | 15.9% | 10.345 / 3.414 / 0.172 | 0.958 / 0.957 / 0.953 | 8.347 |
| ST | 74.1% | 0.157 / 0.050 / 0.004 | 9.20 / 9.20 / 6.35 | 2.866 |
| Lu | 45.5% | 2.854 / 0.170 / 0.057 | 13.33 / 13.35 / 15.56 | 1.687 |
| Jia | 49.7% | 2.959 / 0.167 / 0.057 | 3.23 / 3.26 / 5.60 | 1.431 |

On the 58,276-reaction FcεRI network the device execution rate hardly
changed. Most of the gain came from avoiding repeated setup. Compilation
now accounts for 3.115 s of the 4.548 s thinning run. On ST, the single
envelope for the whole horizon generated 208,130,913 proposals versus
140,728,042 with 16 windows for nearly identical accepted work.
The extra device time exceeded the 47 ms of setup saved versus v32.
For ST, a useful next experiment is to tighten the envelope at a few
boundaries while retaining time-dependent acceptance within each one.

### Accuracy and repeatability

Every one of the 8,480 thinning trajectories per pass matched the
fixed-point C reference, including the complete endpoint populations
and the group and block counters. On static and window runs, SHA-256
digests over every endpoint count matched between releases at each
common resolution. The first 16 slots of each window series also
matched C at every boundary by checksum and work counters, with
direct comparison of final counts. Both passes reproduced all digests.

The independent comparison uses the archived continuous-time CPU
thinning means from 384 trajectories for each signalling model and
the closed moment equations for the growth models. The signed difference
is in combined standard errors for the two Monte Carlo samples and
reference standard errors for the moment comparison.

| Observable | v33 board mean | Continuous reference | Difference (SE) |
|---|---:|---:|---:|
| EGFR free EGF | 1,072,263.10 | 1,072,277.22 | −0.68 |
| FcεRI free ligand | 5,961.14 | 5,960.18 | +1.46 |
| ST cytoplasmic TF dimer | 7.177 | 7.404 | −0.88 |
| ST nuclear TF dimer | 18.844 | 18.396 | +1.10 |
| Lu protein | 24.408 | 24.368 | +0.19 |
| Jia mRNA | 7.551 | 7.384 | +1.26 |

These are checks of selected endpoint means. They cannot establish
distributional equivalence or resolve biases below the sampling error.

## What changed

**v32 keeps the v31 numerical method.** The first window starts from the
uploaded model. At each subsequent boundary the ARM reads the slot counts
for the audit and population intervals. It traverses the dependency lists
of species whose upper bounds changed and adds channels whose rounded
rate coefficients changed. A bitmap removes duplicate work. Each marked
channel gets a new mass. Decreases precede increases to avoid transient
overflow. All coefficient scaling starts from the immutable upload.

The ARM's selection trees describe the previous *start* state. The FPGA
can also change masses autonomously as a run advances. The ARM restores
the union of pages it changed and the FPGA's stale pages. A warm restart
keeps the slot populations and dependency tables on chip and skips
unreachable padding in the resident trees. Costs remain for scans of
species and coefficients, population readback, page restoration and the
DRAM descriptor prefix through the last edited rate. A new schedule,
a pin change or a recalibration forces a fresh setup. The v32 server
uses the v30/v31 bitstream (`55CA0101`).

**v33 evaluates the rate at the candidate time.** For a relative volume
law V with V(0) = 1 and a power p, let f(t) = V(t)^p and M = max f over
the run. The host compiles the channel with coefficient c M and the
ordinary population bound. A proposal from this envelope is accepted
with the usual population acceptance probability multiplied by f(t)/M.
The [FPGA](../stage2/rtl/lane_b_thinning.sv) multiplies the random
threshold by M/f(t), so no per-event division or additional random draw
is needed. Time advances on rejection. The committed timestamp stays
with its trajectory through a cold PL DRAM lookup and replay.

The compiler rounds the internal horizon up to a power of two in ticks
and scales every coefficient by the physical-to-internal time ratio.
A 28-bit normalized time selects one of 256 linear segments and a
20-bit fraction. Table entries contain the intercept in Q5.27 and the
signed change to the next knot. The threshold retains 16 fractional
guard bits, and overflow rejects. The pipeline fits in the existing
acceptance latency. Class zero is unity. The other three class codes
use two bits of an unused fourth reactant selector. All assignments,
coefficients, topology, time scales and tables are run-time inputs.

This is thinning for a **numerically interpolated rate**. It eliminates
the frozen-rate windows. It still has interpolation, clock, rate packing
and fixed-point errors. For the inverse-linear dilution tests, M/f is
affine and needs no curvature approximation. For exponential volume
doubling with p = −1 the maximum reciprocal interpolation error before
rounding is at most 2 log(2)² / (8 × 256²), about 1.84 × 10⁻⁶. This follows
from the maximum second derivative on the normalized interval. It is
a bound on the function error. Endpoint distributions require separate checks.

## Choosing the path

Use v32 for reproducible v31 trajectories or for more than three varying
classes. v33 also supports the incremental window command. The thinning
command accepts at most three distinct (volume, power) pairs, each with
a coefficient range below 32-fold and representable segment slopes.
Variable channels can have order zero through three. Static channels
retain order four. Both interfaces accept prescribed positive linear or
exponential volumes and one varying compartment per rate. Use explicit
assignments for transport or effective rates. Neither interface adds cell
division, replication, feedback volume dynamics or general SBML events.
The normal solver does not silently choose either approximation.

With a mass-action IR model, horizon T and the corresponding image active,
select **one** plan before the upload.

```python
from ssafpga import ddr, images, net, w7_thinning, w7_volume

plan = w7_volume.compile_model(model, T, 16, variant=images.W7_DDR_INCREMENTAL)
# On v33, use this instead
# plan = w7_thinning.compile_model(model, T)

link = net.Link()
try:
    ddr.upload(link, plan.program)
    row, populations = plan.run(link, seed=8011, slots=16)
finally:
    link.close()
```

For a plain network, pass a dictionary mapping original zero-based
reaction indices to `(w7_volume.Volume(fold, kind), power)` as the third
argument to `w7_thinning.compile_model`. Unmapped channels stay fixed.
Run the **plan** after uploading. The underlying v33 program alone
contains the envelope, without the time-dependent acceptance command.

## Measurement protocol

The [v31 study](w7_volume.md) defines the parameters, initial states,
observables and horizons. EGFR and FcεRI Gamma 2 use linear dilution of
the free ligand. ST uses simultaneous cytoplasmic and nuclear expansion.
These three volume changes are experimental perturbations of published
networks. Lu and Jia use published growth laws before the first division
or replication event. No model-specific logic enters the hardware.

Each timed pass uses six 16-slot groups per signalling model and 256
groups per growth model. Forward and reverse passes reuse the same seeds.
They give two timing samples and one statistical sample. Times start
with the parsed model in memory, include uncached compilation, layout,
model upload, setup, all 10G calls, readback and
observable reduction, and end before C replay. Image activation, file
parsing, process startup and reference checks are separate. Rates divide
total accepted events by summed elapsed time. Device rates use the board
run timer and exclude setup. There is no host step per proposal.

The full study includes 118 timed series and 1,014,120,906 accepted
events including repeats and controls. The raw data use 0 for fixed
volume, positive window counts for integrated rates and null for
candidate-time thinning. There were no UDP retries. Three thermal
replays are included in the elapsed times for the v31 FcεRI four-window,
v32 Lu 64-window and v33 FcεRI static controls. The primary comparisons
had no thermal replays. All reported passes ran after Vivado finished.
The separate capacity checks measured 98.64 s for v32 activation and
65.46 s for v33. Switching images for one short run can dominate the cost.

## Hardware checks

The v33 bitstream (`55CB0101`, server 33) met 166.67 MHz on the XC7Z045
with +0.104 ns setup slack and +0.026 ns hold slack. All six bus-skew
constraints passed with at least 3.661 ns slack. All 159,141 routable
nets were routed with zero errors. All 469 RAM checks passed and the
bank 33 DCI cascade referenced bank 34. Vivado reported 118,875 LUTs,
89,535 registers, 537 of 545 block RAM tiles and 117 DSPs.
The rate table uses distributed RAM.

The complete XSim command replays compared final populations, event
and candidate counts, block selections and repair counters against the
fixed-point C implementation. They passed for Lu and Jia at their full
horizons, ST at T = 0.2, EGFR at T = 0.002 and FcεRI at T = 1. Shortened
replays exercise the entire volume change over a shorter time. All board
benchmarks use the full v31 horizons.

## Reproduction

Follow the [v31 input and environment instructions](w7_volume.md).
The v32 build needs the verified v30 archive. Generate the configurable
RTL package and use the v33 build selector 22 for the new image.

```powershell
python -c "from ssafpga import build_c; build_c(lane_b=True)"
./stage3/arm/build_ssab.ps1 -Incremental
python stage2/gen_model.py stage0/models/vilar_oscillator.net 50 stage3/build/img_w7_ddr_thin_net --configurable 16 16
Push-Location stage3/build/img_w7_ddr_thin_net
vivado -mode batch -source ../../synth/build_image.tcl -tclargs 1 2 1 61440 0 22
Pop-Location
./stage3/arm/build_ssab.ps1 -Thin
python stage2/sim_w7_ddr.py --thin --activity fceri_gamma2 --horizon 1 --no-saif
```

Use an empty results directory. The programming cable is used only
for image changes. All test jobs, counters and populations use 10G.
The final command audits both passes and writes the combined report.

```powershell
python stage3/run_w7_ddr.py --thin --load --check-capacity --slots 16 --repeats 1
python study/w7_boundary.py --run 33 --order forward
python study/w7_boundary.py --run 33 --order reverse
python stage3/run_w7_ddr.py --incremental --load --check-capacity --slots 16 --repeats 1
python study/w7_boundary.py --run 32 --order reverse
python study/w7_boundary.py --run 32 --order forward
python stage3/run_w7_ddr.py --volume --load --slots 16 --repeats 1
python study/w7_boundary.py --run 31 --order forward
python study/w7_boundary.py --run 31 --order reverse
python study/w7_boundary.py
```
