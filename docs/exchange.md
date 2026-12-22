# Exchanging stochastic time courses with COPASI

Use an OMEX archive to share a model, an observation grid and an executable
all-species report. Save the supervisor's result separately to retain the
ensemble size, seed, chosen engines and uncertainty estimates.

```powershell
ssafpga export-omex stage1/tests/models/decay.net 1 decay.omex --steps 10
ssafpga run-omex decay.omex -n 1024 --seed 23 --threads 2 --metering off --csv decay.csv
```

The time course has eleven rows, including the initial state at zero and
the final state at one second. COPASI can open the same archive as a
COMBINE archive and run the scheduled Time-Course task. A COPASI report
represents one stochastic trajectory. The supervisor aggregates an ensemble.

```python
from ssafpga import Preferences, export_omex, load_omex

if __name__ == "__main__":
    path = export_omex("stage1/tests/models/decay.net", "decay.omex", T=1, steps=10)
    experiment = load_omex(path)
    prefs = Preferences(devices=("cpu",), threads=2, n=1024, order=2, metering="off")
    result = experiment.run(prefs, seed=23)
    print(result.at(0.5))
```

## Portable results

Install the optional HDF5 binding with `python -m pip install -e ".[hdf5]"`.
CSV requires only the standard library and the simulator's core dependencies.
The same API works with completed ordinary supervisor runs.

```python
from ssafpga import load_result

result.save("ensemble.csv")
result.save("ensemble.h5")
restored = load_result("ensemble.h5")
print(restored.at(.5), restored.provenance)
```

Both formats use schema `ssafpga.result.v1`. The metadata contains the
plan, preferences, execution and validation history, selected outputs,
units, seeds, engine provenance, time and energy measurements. Retain
the input model or archive separately to reproduce the simulation.

- CSV starts with one `# ` line of JSON metadata. Skip that line to read
  the table with ordinary CSV software. Each row holds time, output,
  statistic, estimate, standard error and unit in that order. The loader
  expects the original rows in time, output and statistic order.
- HDF5 stores `estimate` and `standard_error` with shape
  `(time, output, statistic)`. The named axes, `output_unit` and JSON
  `metadata` are separate datasets. The `time` dataset has a unit attribute.
- Population means use counts and variances use squared counts. Skewness
  and excess kurtosis are dimensionless. Derived outputs without unit
  declarations use `unspecified`. OMEX experiments use seconds. Generic
  models retain `model time` when the supervisor lacks a declared time
  unit. Missing uncertainty estimates are NaN.

## Supported profile

The archive contains three UTF-8 XML files.

- `manifest.xml` identifies the [SED-ML](https://sed-ml.org/) document as the master.
- `model.xml` stores SBML Level 3 Version 2. It uses molecule counts in a
  constant unit compartment, species IDs `S0`, `S1`, …, and names from the
  network. The [stochastic exporter](../compiler/sbml_export.py) writes
  propensities explicitly, including the pair correction for repeated
  reactants. It stores numerical rates at libSBML's serialization precision
  (typically 15 significant digits). BioNetGen parameter expressions, group
  definitions and reaction labels remain in the original source. Keep that
  source for [parameter fitting](forward.md).
- `experiment.sedml` uses Level 1 Version 3, one uniform time course from
  zero, a direct Gillespie task (`KISAO:0000029`) and a report of time and
  all species amounts. On replay, the supervisor may select an equivalent
  exact SSA algorithm such as rejection SSA. The experiment rejects
  approximate plans and output restrictions. Supply the seed and ensemble
  size on replay.

Use plain mass-action networks of order at most two with positive finite
rates, integer counts up to 15 decimal digits and unique species names
other than `Time`. The exchange format has no growth, events, spatial
geometry, derived observables or parameter sweeps. The grid supports up to
100,000 intervals and one million species-by-time values.

`load_omex` accepts the specific structure emitted here. It checks the
manifest, references, namespaces, task, data generators and report, and
compares imported SBML with its re-export. A general-purpose editor can
produce valid documents outside this profile. ZIP members must match the
three names exactly. The loader reads them in memory and passes only the
fixed local model file to the SBML importer. It rejects duplicate entries,
external model references, DTDs, encrypted members, XML over 4 MiB per
member and archives over 16 MiB. It never executes an experiment on load.

## Reproducing the COPASI check

From the repository root, install the `copasi` and `hdf5` extras and
build the CPU RSSA engine (`study/hybrid.exe`). Then run
`python -m study.w8_exchange`. The [study](../study/w8_exchange.py) opens
each archive with COPASI, verifies the scheduled direct method, runs it,
checks the report times and initial counts, then exports SBML through
COPASI and reimports it. The check compares original and returned species,
initial counts, stoichiometry and rate constants. It runs both representations
through the same CPU supervisor with 128 trajectories, seed 23 and one
thread, checking all species means and variances at six times from 0 to
0.125 seconds. Each ensemble is also written to CSV and HDF5 and read
back with identical means, variances, errors, axes and provenance.

| Model | Species | Reactions | COPASI report rows × columns | Largest absolute change in supervisor mean or variance |
|---|---:|---:|---:|---:|
| Decay | 1 | 1 | 6 × 2 | 0 |
| Chain15 | 15 | 32 | 6 × 16 | 0 |
| Vilar oscillator | 9 | 16 | 6 × 10 | 0 |

[Recorded results](../study/results/w8_exchange.json) used COPASI 4.49.313.
These differences measure preservation across serialization. The COPASI
trajectory and supervisor ensemble use independent implementations and
random streams. COPASI warned that it supplied default area and length
units, which these nonspatial models do not use.
