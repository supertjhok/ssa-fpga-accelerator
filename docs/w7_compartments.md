# Fixed-compartment stochastic benchmarks on the ZC706

Three published networks exercise movement between compartments using
the same programmable [W7 v30](w7_ddr_parallel.md) and v29 images as the
large-network panel. We report them separately because two are small,
and the timing path includes all final counts and group reductions.

## What the networks represent

* [Harris, Hogg and Faeder (2009)](https://csbweb.csb.pitt.edu/Faculty/Faeder/Publications/Reprints/Harris_WSC09.pdf)
  describe compartmental signal transduction. We used the archived
  vanilla BNGL version of ST with receptor internalization, endosomes,
  cytoplasm and nucleus. This is a stochastic run of the example.
* [Sarabipour et al. (2024)](https://doi.org/10.1371/journal.pcbi.1011798)
  model VEGF receptor trafficking without ligand. We tracked VEGFR2
  at the surface and in the Rab4/5, Rab11 and Rab7 compartments.
* [Sarabipour et al. (2025)](https://doi.org/10.1371/journal.pcbi.1013254)
  include ligand binding and trafficking. The all-ligand model starts
  with no ligand in the archive. We set only the initial VEGF165a
  population to 6,843,182 molecules, the source comment's 50 ng/mL
  condition. We retained the entire generated graph. The active count
  below shows how much of it this single condition exercised.

We preserved the source network generation limits and remaining initial
populations, without pre-equilibration or parameter fitting. These
experiments test execution and compartment readouts. Reproducing
publication figures would require matching each experimental protocol.

The inputs distinguish locations by species identity or state. Transport
is a reaction and fixed geometry factors are already in the rates. No
solver code depends on a location name. A continuously changing volume
would change hazards **between** firings. The current fixed-rate image
does not implement that waiting-time law. A future benchmark would need
an integrated-hazard or valid thinning reference, including a case where
the volume changes before the next event.

## Board measurements

The links in the first column identify the pinned sources. T is the
horizon in model units. Active counts distinct reactions that fired
at least once in the 96 trajectories. Rates are millions of accepted
events per second. Gain uses end-to-end throughput.

| Model | T | Species | Active/total | Events | v29 s | v30 s | v29 M/s | v30 M/s | Gain | Device v29 M/s | Device v30 M/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [ST](https://raw.githubusercontent.com/RuleWorld/bionetgen/391732d6a2195b7b8a3ae2a343dae6eb4e639ef4/parsers/BNGParser/testModels/ST.bngl) | 200 | 78 | 354/354 | 25,444,251 | 4.668 | 4.583 | 5.451 | 5.552 | +1.9% | 6.401 | 6.403 |
| [VEGFR 2024](https://raw.githubusercontent.com/RuleWorld/RuleHub/c9860e94da93a3577e1b076f34e72a58616846dd/Published/Sarabipour2024/Unligated_VEGFR_model_20230831.bngl) | 1800 | 32 | 84/85 | 20,349,407 | 0.571 | 0.553 | 35.625 | 36.828 | +3.4% | 40.606 | 40.616 |
| [VEGFR 2025](https://raw.githubusercontent.com/RuleWorld/RuleHub/c9860e94da93a3577e1b076f34e72a58616846dd/Published/Sarabipour2025/All_Lig_Traff_model_Bionetgen_20231016.bngl) | 1800 | 281 | 367/1085 | 177,838,451 | 4.999 | 4.993 | 35.577 | 35.615 | +0.1% | 36.350 | 36.363 |

Each version ran one six-call series per model over 10G, v30 first.
Short timings are particularly sensitive to host variation. The direct
Python DDR path starts with a parsed model, open link and idle image.
It includes uncached compilation and layout, upload, six 16-trajectory
launches, full readback and reduction using the BNGL output groups.
It excludes expansion, parsing, image loading and C verification.
The device column uses the ARM timer. All six runs used legacy bounds.

Device throughput changed by less than 0.1% on each model. Repair
accounted for just 0.37%, 0.78% and 0.62% of v29 device time in table
order. Even eliminating repair entirely would save less than 1% on
these inputs. ST illustrates a different bottleneck. It accepted
12.1% of 210.1 million proposals, compared with 77.8% and 69.1% on
the two VEGFR networks. The short end-to-end differences alone provide
little evidence for a hardware speedup.

## Endpoint populations

The [records](../study/results/w7_compartments.json) contain all 96
samples per group. The tables use the original group names and sample
standard deviation across trajectories. Both images agreed on every
endpoint count with the fixed-point C replay. Each version checked
37,536 final species counts. The two images also agreed on the event
and proposal counts and the
per-call numbers of evaluations and changes. This is a deterministic
implementation check using identical seeds.

| Model | Source group | Mean | SD |
|---|---|---:|---:|
| ST | `TF_Dimer_CP` | 11.36 | 2.80 |
| ST | `TF_Dimer_NU` | 26.23 | 3.72 |
| ST | `P1_CP` | 5.68 | 3.46 |
| ST | `P1_NU` | 0.89 | 0.93 |
| ST | `Tot_P2` | 0.72 | 1.43 |
| VEGFR 2024 | `R2tots` | 4886.96 | 60.92 |
| VEGFR 2024 | `R2totRab4a5a` | 1647.51 | 42.75 |
| VEGFR 2024 | `R2totRab11a` | 0.02 | 0.14 |
| VEGFR 2024 | `R2totRab7a` | 369.39 | 19.62 |
| VEGFR 2025 | `R2_surf` | 3026.41 | 63.11 |
| VEGFR 2025 | `R2_Rab4a5a` | 3118.52 | 58.59 |
| VEGFR 2025 | `R2_Rab11a` | 0.07 | 0.30 |

## Reproduction

Use the [BioNetGen setup](w7_holdout.md) and the image loader in the
[board protocol](w7_ddr_parallel.md). The [runner](../study/w7_compartments.py)
verifies the BNGL and expanded network SHA-256 digests and copies only
through the network generation statement before running BioNetGen.
Use a fresh results folder. Only the two commands with `--run` require
a board. Load each requested release before its command.

```powershell
python study/w7_compartments.py --prepare --perl 'C:/Program Files/Git/usr/bin/perl.exe'
# With v30 idle
python study/w7_compartments.py --run 30
# With v29 idle
python study/w7_compartments.py --run 29
python study/w7_compartments.py
```
