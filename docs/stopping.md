# Stopping an exact ensemble at a requested precision

Use `StopRule` when the question is how accurately the ensemble estimates
the **mean** of a bounded population. The target is an absolute error in
molecule counts, simultaneously at every requested time and for every
selected species. The supervisor stops at the first successful look or
returns `unresolved` at the trajectory cap. Both outcomes return the
observations, intervals and actual cost.

```powershell
ssafpga supervise stage1/tests/models/decay.net 1 --times .3 1 -n 8192 --stop-atol .3 --order 2 --metering off --csv decay.csv
```

```python
from ssafpga import Model, Preferences, StopRule, run

if __name__ == "__main__":
    model = Model.load("stage1/tests/models/decay.net")
    rule = StopRule(atol=.3, batch=256, confidence=.95)
    prefs = Preferences(n=8192, order=2, stopping=rule, metering="off")
    r = run(model, 1., prefs, times=(.3, 1.), seed=23)
    d = r.profile["stopping"]
    print(d["status"], r.n, d["max_error"], d["looks"])
    print(d["lower"], d["upper"])  # time first, then selected species
```

## Assumptions and limits

- Plain, nonspatial species counts with independent exact trajectories.
  [Cost-based selection](v19_execution.md) chooses one eligible CPU,
  double CUDA or W7 DDR engine. CPU and GPU use distinct batch seeds.
  The board uses disjoint stream ranges and supports a terminal time only.
  All earlier samples remain in the ensemble. There are no pilot trajectories.
  The guarantee assumes independent draws and valid support. It covers
  sampling error for the implemented process and excludes numerical error
  such as FPGA rate quantization.
- If no reaction increases the total number of molecules, every species
  lies between zero and the initial total. Otherwise supply `bounds=(lo, hi)`
  only if the model guarantees that range for every selected trajectory
  value. For example, a conserved weighted sum can bound each component.
  A maximum seen in a sample cannot establish a bound. The code rejects
  inconsistent sample moments but cannot verify an arbitrary declaration.
  Do not use this method for a genuinely unbounded output.
- Set `n` between 2 and 2³¹−1. The first target is the smaller of `batch`
  and `n`. Subsequent targets double until the final target `n`. The cap
  limits trajectories. Forecasts price every scheduled call up to the cap.
  Deadline and energy preferences rank plans using these estimates.
  Actual wall time and available energy counters are reported.
- Keep `accuracy=0` and leave `precision` unset. `precision` ordinarily
  sizes a fixed ensemble before production.
  Higher moments and the ordinary jackknife errors are descriptive at the
  stopping time. Only the reported mean intervals have the coverage
  guarantee. For approximate solver error use the separate
  [MFK–SSA reference check](mfk_hybrid.md).
- Fix the outputs, schedule, confidence, cap and support before inspecting
  the data. Repeatedly restarting with a new cap or selecting a model based
  on the same data requires a separate analysis.

## Why repeated looks retain coverage

Let `K` be the number of time-by-output cells, `L` the number of planned
looks and `α = 1 − confidence`. Apply [Maurer and Pontil, Theorem 4](https://arxiv.org/pdf/0907.3740)
to each bounded variable and its reflection, spending `α/(2KL)` per
one-sided bound. For cumulative sample count `n` and unbiased sample
variance `v` the radius in the original units is

```text
z = log(4 K L / α)
radius = sqrt(2 v z / n) + 7 (hi − lo) z / (3 (n − 1))
```

Intersect the interval with the known support. Stop only if every endpoint
lies within `atol` of its sample mean. The union bound covers all cells
and looks jointly, allowing dependence between time points and outputs
within a trajectory. Even a sample of all zeros retains a positive radius
when the population could be nonzero.

## Coverage and cost checks

Run `python study/v19_stopping.py` to reproduce the
[recorded trials](../study/results/v19_stopping.json). Each trial starts
with eight independent molecules. The script draws nested binomial
survivor counts at the listed survival probabilities and checks every
inspected interval against the analytic mean `8p`. It uses the same rule
as the supervisor, with 95% joint coverage and an initial batch of 256.

| Survival probability | Tolerance | Cap | Mean trajectories | Reached | Covered at all inspected looks |
|---|---:|---:|---:|---:|---:|
| .75, .5, .25 | .18 | 8,192 | 4,091.9 | 500/500 | 500/500 |
| .001 | .05 | 8,192 | 4,096 | 500/500 | 500/500 |
| .00001 | .005 | 2,048 | 2,048 | 0/500 | 500/500 |

The intervals were conservative in these trials. The last case illustrates
a useful refusal to certify precision from mostly empty samples. The
[supervisor study](../study/results/v19_supervisor.json) separately ran
the mixed competition model with exact RSSA. Across three species at two
times it reached a one-count target after 4,096 of 32,768 trajectories,
with maximum error bound 0.96334 and 0.105 s for the supervisor call.
