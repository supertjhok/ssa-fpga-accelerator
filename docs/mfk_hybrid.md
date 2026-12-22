# Adaptive conditional MFK–SSA

This CPU solver implements the hybrid part of the original system v19 plan.
It uses mass fluctuation kinetics (MFK) to predict how fast reactions change
slow hazards. A sampled integer transition of the fast subsystem couples
back into direct SSA. Mixed windows introduce splitting error, so the
supervisor treats the engine as approximate.

Set `Preferences(mfk_ssa=True, accuracy=0.1, devices=("cpu",), order=2, n=4096)`
to let the supervisor evaluate this method with an independent exact check.
Include `"gpu"` and `"board"` in `devices` to enable [cost-based exact
validation and fallback](v19_execution.md). The CPU is the default production device.
For small networks, `mfk_device="gpu"` selects the [CUDA prototype](cuda_mfk.md)
with the same independent check.
See [the supervisor API](python_api.md) for the meaning of accuracy and
check budgets. To exercise the solver directly, without that check, use
the following Python code in the checkout.

```python
from ssafpga import Model
from ssafpga.engines import MfkSsa, Problem

p = Problem(Model.load("stage0/models/vilar_oscillator.net"), 1., times=(.5, 1.))
chunk = MfkSsa().run(p, n=8, seed=23, first=0, timeout=30)
print(chunk.mom.mean.reshape(len(p.times), p.N), chunk.info)
```

## Domain and algorithm

The implementation accepts plain nonspatial mass action of order zero
through two, up to 64 species, with integer counts up to 2⁵², fixed rates
and at least one eligible fast channel. It excludes observables, rules,
events and varying volumes. The species cap bounds the dense exponential
and full covariance cost. Higher-order statistics come from independent
sample paths. No Gaussian reconstruction of skewness or kurtosis is needed.

1. At each window boundary classify a positive-rate single-molecule
   conversion, death or immigration as fast if its reactant pool has at
   least 64 molecules and its current hazard predicts at least four
   firings before the next grid point. Immigration uses the expected
   arrivals over that interval for the pool test. All other state-changing
   reactions stay in SSA, including every bimolecular reaction.
2. With the partition fixed, compute the fast flow over a candidate interval
   of length `h`. In a mixed window, cap `h` so that the largest sum of
   fast exit rates per molecule times `h` is at most 0.2. Predict the
   endpoint slow hazards using the **full conditional covariance** below.
   Halve the window when any slow channel's predicted change in hazard
   times `h` exceeds `0.1 (1 + h a_start)`. This heuristic limits the
   change in expected slow event counts. It provides no global error bound.
3. Run the slow direct method for half a window, sample the fast flow for a
   full window from the resulting counts and run the slow method again for
   half a window. Reclassify using the actual endpoint. No window crosses
   a grid boundary. Requesting a different grid can change the approximation.
4. If no fast channel qualifies, the window predicts fewer than one total
   fast firing, 20 trials fail, or the flow is numerically invalid, run the
   full direct method until eight events or the next grid point, whichever
   comes first. Then reconsider all channels. Count overflow and loss of
   time resolution raise errors.

### Why the fast step has a closed form

For the selected fast channels, the first and second moment equations in
[study/mfk.py](../study/mfk.py) close exactly. Let `P` contain the
single-molecule transition probabilities between species, with columns
indexed by origin. A separate absorbing category accounts for death.
Let `b` be the integrated contribution of immigration. One matrix
exponential per distinct partition and step length supplies both. Starting
from definite counts `x`, the conditional moments are

```text
μ = P x + b
C = diag(μ) − P diag(x) Pᵀ
```

Each initial population contributes one independent multinomial sample
including the loss category. Poisson immigration, followed by independent
movement or loss, contributes independent Poisson counts with means `b`.
This samples the joint law with those moments, preserving nonnegative
integer counts and the conservation laws of the fast subsystem. For mixed
windows the step controller uses `MFK.prop(μ, C)`, so an A+B hazard uses
`μ_A μ_B + C_AB` and a 2A hazard uses `(μ_A² − μ_A + C_AA)/2` before
multiplication by the rate. The fast solver currently excludes branching
and nonlinear moment closure. Strong feedback across the partition can
still bias results even when the endpoint hazard estimate changes little.

## Reproduction and diagnostics

Run `python -m pytest tests/test_mfk_hybrid.py -q` for analytic moments,
conservation, stream offsets, timeouts and numerical fallback. Run
`python study/hybrid_mfk_check.py` for a separate comparison against
[the IR direct method](../ssafpga/ir_engine.py). It starts from
`(A,B,C) = (128,0,0)`, with `A → B` at rate `A` competing with
`2A → C` at rate `0.001 A(A−1)/2`. The fast pool typically falls below
the threshold during the simulation.

For 4,096 trajectories per method (seeds 23 and 49) at times 0.4 and 1.0,
the largest absolute mean difference across six outputs was 1.80 pooled
standard errors. Hybrid/reference variance ratios ranged from 0.965 to
1.035. The run used 28,510 mixed windows, 67,656 SSA firings and 3,964
repartitions. The exact method simulated 332,061 firings. In one local
CPU run the hybrid took 3.26 s and the exact reference took 0.37 s.
Python window overhead dominates this small example. These diagnostics
are a regression check on one problem, with no general accuracy or
performance guarantee.

The chunk reports fast steps, mixed steps, direct events, changes of fast
channel membership, maximum fast channels, step halvings, full SSA windows
and numerical fallbacks. Work counts fast steps plus direct events. A fast
step can represent many physical reactions. Use wall time to compare
engines. Stream `first+i` uses the NumPy generator seeded with
`[seed, first+i]`, so splitting the ensemble preserves paths.

## Supervisor decisions and cost

Run `python -m study.v19_supervisor` from the checkout with the compiled
RSSA tool and one BLAS thread. The [recorded run](../study/results/v19_supervisor.json)
used one CPU worker and seed 23. At the larger starting population the
pair reaction constant scales by `(128 / A_initial)²` to keep its initial
propensity comparable. Both means and variances are checked across
all three species at times 0.4 and 1.0.

| Initial A | Requested paths | Limit | Reference paths | Decision | Hybrid only | Exact check | Full supervisor call | Direct RSSA, same requested paths |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 128 | 2,048 | 0.4 | 1,000 | pass | 1.540 s | 0.023 s | 2.695 s | 0.032 s |
| 128 | 128 | 0.001 | 128 | unresolved, exact fallback | 0.097 s | 0.013 s | 0.125 s | 0.012 s |
| 100,000 | 2,048 | 0.4 | 1,000 | pass | 1.495 s | 2.827 s | 4.679 s | 5.786 s |

Full call time includes analysis, pilots, setup, production, checks and
logging. The direct RSSA comparison uses a separate seed (49), bypasses
planning and measures the exact engine call. Each timing is a single
host observation. The hybrid benefits from many fast firings per
window. At 128 molecules it repartitioned 1,981 times in the 2,048-path
run. At 100,000 the fast pool stayed above threshold throughout.

The limit of 0.4 is a deliberately loose validation test. The largest
observed mean gaps were 0.044 and 0.079 reference standard deviations
for the two passing runs, with maximum relative variance gaps of 13.1%
and 8.8%. The supervisor applies its simultaneous approximate t intervals
to the gaps. Small, sparse or constant samples can leave equivalence
unresolved, including a deterministic initial state at time zero.
Select scientifically meaningful tolerances for real applications.

`Result.profile["mfk_ssa"]` retains the work and stream counters even
on fallback. `Result.bias_check` contains the per-cell decisions,
reference budget, seeds, measured time and fallback outcome. A pass
returns only the requested hybrid paths. On a failed or unresolved
check the default policy prices a top-up on the reference device and
fresh ensembles elsewhere. The returned exact paths come from one
backend. If fallback is disabled or would exceed the configured cost
limit the report flags the retained approximation as unvalidated.
For a bounded exact mean with repeated coverage use [StopRule](stopping.md)
separately.
