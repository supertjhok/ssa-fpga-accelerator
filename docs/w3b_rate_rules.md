# W3b rate rules on CPU and CUDA

The SBML importer keeps fractional amounts for species governed by rate rules.
At fixed compartment volume V a concentration derivative is multiplied by V and
the molecules-per-substance-unit conversion factor. A continuous species can
modulate a reaction through its kinetic law. Only discrete reactants receive
the falling-factorial correction. Stochastic jumps cannot update a rule target.
A constant-rate parameter still uses the existing clock implementation.

## Running the compiled solver

From the repository root with MinGW GCC on the path, run

```powershell
gcc -O3 -Wall -Wextra -fopenmp study/hybrid.c -o study/hybrid.exe -lm
study/hybrid.exe --rate-rules
python study/w3b_check.py
```

For the CUDA engine, run the following from a Visual Studio developer shell
with NVCC available. The example targets the RTX 4060 Ti. The standard
`stage0/cuda/build.bat` also builds this executable.

```powershell
nvcc -O3 -arch=sm_89 -DSSA_IR_ODE -o stage0/cuda/ssa_ode.exe stage0/cuda/ssa_ir.cu
stage0/cuda/ssa_ode.exe --rate-rules
python study/w3b_check.py --compiled --n 65536 --threads 4 --repeats 3
```

Both capability commands print `ssair 2`. Discrete models retain the original
IR v2 and text formats. The importer emits IR v3 for models with explicit
derivatives. The compiled solver receives these through the opt-in `ssair 2`
writer. Older CPU and GPU readers cannot silently discard the derivatives.

```python
from ssafpga import Model, supervise

model = Model.load("feedback.xml")
prefs = supervise.Preferences(n=65536, threads=4, accuracy=0.05, devices=("cpu", "gpu"))
result = supervise.run(model, 2.0, prefs, times=[0, 0.5, 1.0, 1.5, 2.0])
print(result.provenance)
```

The supervisor times the available engines and considers separate CPU and
GPU plans and a shared ensemble. Use `force="ir_ref"` for a reference run.
If the compiled CPU solver is missing or cannot finish a pilot, the Python
reference remains available when CPU execution is allowed. An exact-only
request (`accuracy=0`) excludes all three numerical engines.

## Numerical contract

The continuous state includes an extra coordinate H with derivative equal
to the sum of all stochastic intensities. Each independent unit exponential
draw gives the next threshold for H. On a crossing, the solver chooses the
channel using intensities at the crossing time, updates the discrete state,
resets H and continues. This lets jumps feed back into the derivatives.
Output times sample the interpolated solution without splitting the random
stream. A sample exactly at a jump sees the post-jump state.

The OpenMP engine `ode_cpu` and CUDA engine `ode_gpu` use adaptive Dormand–Prince 5(4) with quartic
interpolation and bisection for the crossing. The Python reference uses
SciPy DOP853. All three cap the step size at one hundredth of the horizon and
use relative and absolute local tolerances of 10⁻⁹ and 10⁻¹¹. These control
integration error. The supervisor leaves statistical bias unknown and records
the solver and tolerances in provenance. A positive accuracy setting permits
numerical integration without certifying a bound on moment bias.

The current scope covers smooth deterministic derivatives and intensities at
fixed positive volumes. Events, changing volumes, division, spatial lattices
and discontinuous derivative programs are excluded. The solvers are intended
for nonstiff systems. CUDA runs one double-precision trajectory per thread,
with at most 16 rate rules, 8 compartments and 64 expression stack entries.
Each trajectory uses a Philox subsequence indexed by trajectory number.
Changing the CUDA batch size preserves that assignment. Different engines
use different random generators, so comparisons across devices use moments.

## Validation and timing

All three solvers passed the L3V2 SBML semantic cases 00031 and 00032 at all 51
times using the official CSV results from suite revision `bbcbc80`. Set
`SSA_SBML_SEMANTIC` to the suite's `cases/semantic` directory before running
`python -m pytest tests/test_w3b_rate_rules.py tests/test_w3b_supervisor.py`.
Tests also cover fractional initial conditions, simultaneous derivatives,
duplicate output times, Poisson birth channels with time-varying intensities
and the feedback process below.

In `study/w3b_check.py`, X starts at 1, S starts at 0, and dS/dt = X.
A single reaction consumes X at intensity S X. Its survival probability is
exp(−t²/2). S is the firing time capped at the sample time. The script checks
both means against their analytic values using the analytic sampling variance.

On 2026-12-20, three warmed runs of 512 trajectories per engine on four
workers gave the following results. Timings include serialization, dispatch
and moment collection. The mean check pools all 1,536 trajectories per engine.

| Engine | Median wall time | Largest mean gap in standard errors |
|---|---:|---:|
| `ode_cpu` | 19.9 ms | 2.178 |
| `ir_ref` | 1.422 s | 0.434 |

The 71.5× speedup applies to this small feedback model. Models with frequent
jumps require more root searches and integration restarts.

The compiled comparison on 2026-12-20 used 65,536 paths per run with the
same five output times, three repeats and seeds 700 through 702. Each mean
check pooled 196,608 paths. The GPU time includes CUDA startup for each call.

| Engine | Median wall time | Largest mean gap in standard errors |
|---|---:|---:|
| `ode_gpu` on an RTX 4060 Ti | 156.0 ms | 1.167 |
| `ode_cpu` with four OpenMP threads | 470.7 ms | 1.124 |

The median ratio was 3.02×. CPU times ranged from 370 to 865 ms during
concurrent Vivado work, so this is a workload-specific observation.
A separate supervisor run with `force="ode_cpu + ode_gpu"`, eight host threads,
seed 75 and 524,288 requested paths returned 61,499 CPU and 462,789 GPU
paths. The largest combined mean gap was 1.958 analytic standard errors.
The split depends on the pilot and device load.
