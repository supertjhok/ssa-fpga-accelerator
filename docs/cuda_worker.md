# Reusing the exact CUDA solver

The v19 supervisor can share one CUDA process across stopping looks,
validation batches and repeated calls on an immutable `Session`. This
avoids loading the model and creating the device context for every batch.
The worker executes the double-precision IR direct method even for a
single observation. Its scope is exact SSA. A separate [adaptive CUDA worker](cuda_mfk.md)
can produce MFK–SSA trajectories before the independent exact check.

## Build and verify

Run these commands from the repository root on the RTX 4060 Ti host with
Visual Studio 2022 Build Tools and the CUDA toolkit available.

```powershell
.\stage0\cuda\build.bat
python -m pytest tests/test_cuda_worker.py -q
```

[build.bat](../stage0/cuda/build.bat) builds both `ssa_ir.exe` and
`ssa_ir_worker.exe` from [ssa_ir.cu](../stage0/cuda/ssa_ir.cu).
The latter build adds `-DSSA_IR_WORKER`. Both target `sm_89`. Stop any
running worker before rebuilding. The Python tests compare all four
moment accumulators and event totals, including a 65,539-path request
spanning multiple GPU batches. They also exercise reuse, seed changes,
timeout cleanup and model changes.

## Use from Python

```python
from ssafpga import Preferences, Session, StopRule

prefs = Preferences(devices=("gpu",), n=8192, stopping=StopRule(.3),
                    persistent_cuda=True, metering="off")
with Session("stage1/tests/models/decay.net", 1., prefs) as session:
    for seed in (23, 24):
        result = session.run(seed)
        print(seed, result.n, result.profile["stopping"]["status"])
```

The first call pays for creating the process, uploading the model and
allocating device storage. It can also pay for lazy kernel initialization.
Use an outer wall clock around the session to include setup and shutdown.
`sim_wall_s` is the CUDA executable's simulation loop, including device
transfers and moment reduction, excluding startup and JSON reporting.
Small batches may still favor CPU execution.

Set `persistent_cuda=False` for a fresh double IR process per batch.
This is also the fallback when the worker binary is absent and the
one-shot binary is installed. The session context manager releases
resident resources. A standalone `run` call releases its resources
when it returns.

## State and reproducibility

The worker retains immutable device tables and scratch buffers sized for
up to 65,536 simultaneous paths with an estimated 256 MiB scratch target.
Larger ensembles reuse the buffers in tiles. Every request initializes
the population, clocks and Philox state anew. The trajectory index within
the request identifies the Philox subsequence across tiles. The supervisor
supplies a distinct seed per look. Repeating the same request reproduces
the same paths and never supplies extra independent evidence.

[The adapter](../ssafpga/cuda_worker.py) serializes requests and checks
the protocol version, mode, seed, output dimensions and trajectory count.
A failed request closes the worker and propagates the error without
replaying the batch. A subsequent call can create a new process. A
different model, grid or horizon requires a new upload.
