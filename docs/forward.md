# Fitting rates to measured ensemble means

`ForwardModel` makes a mass-action model callable from an optimizer.
Construct it once with the measurement times, output names, ensemble size
and seed. Each call builds a fresh network and IR for that rate vector and
returns a NumPy array with one row per time and one column per output.
The original model and input file stay unchanged.

## Rate recovery with independent validation

Run this example from the repository root. It uses the supervisor's exact
CPU RSSA engine. Build it if needed with
`gcc -O3 -fopenmp study/hybrid.c -o study/hybrid.exe -lm`.
The synthetic measurements are the exact mean for A → B with 20 initial
molecules and a true rate of 0.7 per time unit. The fit starts at 0.25.

```python
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from ssafpga import ForwardModel

with TemporaryDirectory() as folder:
    path = Path(folder) / "decay.net"
    path.write_text("""begin parameters
1 k 0.25
end parameters
begin species
1 A 20
2 B 0
end species
begin reactions
1 1 2 k
end reactions
""")
    times = np.array([0., .25, .5, 1., 2.])
    observed = 20 * np.exp(-.7 * times)
    sim = ForwardModel(path, ["k"], times, ["A"], n=1024, seed=11, engine="rssa_cpu")
    result = sim.fit(observed, sigma=.2, bounds=(.05, 1.5))
    if not result.success:
        raise RuntimeError(result.message)
    check = ForwardModel(path, ["k"], times, ["A"], n=2048, seed=27, engine="rssa_cpu")
    print(result.x, result.fun, result.nfev)
    print(np.max(np.abs(check(result.x)[:, 0] - observed)))
```

On the development host the fit returned **0.7051** after 61 forward
evaluations. With the new seed and twice the ensemble size the largest
absolute error was **0.0953 molecules**. This checks one identifiable
parameter against an analytic mean. It does not estimate a confidence
interval or establish identifiability for a new network.

## Measurement and parameter conventions

The `fit` command accepts a UTF-8 CSV with a `time` column followed by
species or group names. For the repository decay example save the
following synthetic means as `measurements.csv`.

```csv
time,A
0.5,4.85225
1,2.94304
```

```powershell
ssafpga fit stage1/tests/models/decay.net measurements.csv --parameters g --bounds .1 2 --sigma .2 -n 1024 --seed 21
```

The command prints JSON with the optimizer status, parameter values,
objective, evaluation count, engine, ensemble size and seed. Use the
Python API for separate bounds and uncertainties per parameter or observation.

- Pass a path or an `ssafpga.Model`. Named parameters require the matching
  original BioNetGen `.net` source at construction. The map follows shared
  parameter expressions through derived constants and applies the .net
  repeated-reactant factorial convention. Initial counts stay fixed.
- An integer in `parameters` selects a **zero-based reaction index** and
  varies its canonical rate `c` multiplying the product of binomial
  coefficients. For example, `["k", 3]` varies `k` and the fourth reaction.
  The fourth reaction must be independent of `k`. The map rejects overlapping
  overrides, rates affecting initial counts and unused named parameters.
- Times are finite, nonnegative and strictly increasing with a positive
  final time. Outputs can include species and linear `.net` groups.
  Use the exact model spelling, including parentheses when present.
- `sim.x0` gives the initial rate vector. Pass a finite nonnegative vector
  in the same order to `sim(theta)`. Use `sim.model_at(theta)` to run a
  candidate separately with `ssafpga.run` and the usual device preferences.
- `sim.residuals(theta, observed, sigma)` flattens
  `(prediction - observed) / sigma` in time-major order. Measurements must
  be finite and match the prediction shape. For one output a time vector
  also works. Supply positive standard errors as a scalar, per-output vector
  or full matrix. The weights model independent errors. The caller supplies
  any correction for correlated measurements or simulation uncertainty.
- `sim.fit(observed, x0=None, *, sigma=1., bounds=(0., np.inf), maxiter=100)`
  returns a SciPy Powell result. Its `fun` is the sum of squared scaled
  residuals. Bounds are a pair of lower and upper scalars or vectors.
  Choose finite physical bounds when possible to limit simulation cost.

## Using another optimizer

Pass `sim` directly to an optimizer that expects predicted means. For a
scalar objective, a bounded search over one rate can use the same map.

```python
from scipy.optimize import minimize_scalar

def loss(k):
    r = sim.residuals([k], observed, sigma=.2)
    return float(r @ r)

best = minimize_scalar(loss, bounds=(.05, 1.5), method="bounded")
```

The default `engine="auto"` selects `rssa_cpu` when built and otherwise
uses the slower, single-threaded Python `ir_ref`. Inspect `sim.engine` or
set it explicitly when comparing runs. RSSA defaults to one thread.
The map skips per-point supervisor planning and uses a fixed trajectory
count and seed throughout a fit. Common seeds reduce noise in comparisons
when the simulated paths stay correlated. Individual event counts can
change discontinuously and tiny finite differences can be zero. Prefer
derivative-free search and check promising candidates with independent
seeds and larger ensembles.
