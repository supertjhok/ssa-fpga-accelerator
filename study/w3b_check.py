"""Compare W3b engines against a solvable feedback process.

Run from the repository root with python study/w3b_check.py. Timings include
serialization, process dispatch and moment collection after a warm-up.
"""
import argparse
import json
import math
from pathlib import Path
import statistics
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ssafpga import Model, engines as E  # noqa: E402
import ir as I  # noqa: E402


def feedback():
    # Before the sole firing, S'=X=1 and the intensity S*X equals t.
    # Afterwards X=0, and S holds the random time of that firing.
    m = I.ModelIR("feedback", ["S", "X"], [0., 1],
                  [I.Reaction("stop", {1: -1}, I.Program("general", [["n", 0], ["n", 1], ["*"]]), "cell")],
                  ["cell"]*2, [I.Compartment("cell", 1.)],
                  rate_rules=[I.RateRule("species", "0", [["n", 1]])])
    p = E.Problem(Model(None, Path(__file__), m), 2., times=(0., .25, .7, 1.2, 2.))
    live = np.exp(-.5 * np.square(p.times))
    s = np.array([math.sqrt(math.pi/2) * math.erf(t/math.sqrt(2)) for t in p.times])
    mean = np.column_stack([s, live]).ravel()
    var = np.column_stack([2*(1-live) - s*s, live*(1-live)]).ravel()
    return p, mean, var


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=512)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--compiled", action="store_true", help="compare CUDA with OpenMP instead of OpenMP with SciPy")
    a = parser.parse_args()
    if min(a.n, a.threads, a.repeats) < 1:
        parser.error("n, threads and repeats must be positive")
    p, mean, var = feedback()
    out = vars(a).copy()
    fast, baseline = (E.OdeGpu(), E.OdeCpu()) if a.compiled else (E.OdeCpu(), E.IrRef())
    for engine in (fast, baseline):
        why = engine.capable(p) or engine.eligible(p)
        if why:
            raise RuntimeError(why)
        engine.run(p, a.threads, 99, threads=a.threads)
        times, parts = [], []
        for i in range(a.repeats):
            start = time.perf_counter()
            c = engine.run(p, a.n, 700+i, threads=a.threads)
            times.append(time.perf_counter() - start)
            parts.extend(c.parts)
        mom = E.Moments.merge_all(parts)
        live = var > 0
        if mom.n != a.n * a.repeats or not np.array_equal(mom.mean[~live], mean[~live]):
            raise RuntimeError("wrong trajectory count or initial state")
        z = float(np.max(np.abs(mom.mean[live] - mean[live]) / np.sqrt(var[live]/mom.n)))
        if not math.isfinite(z) or z > 6:
            raise RuntimeError(f"{engine.name} mean gap {z} exceeds six standard errors")
        out[engine.name] = dict(seconds=times, median_s=statistics.median(times), worst_mean_se=z)
        if engine.device == "gpu":
            out["gpu"] = c.info["gpu"]
    out["speedup"] = out[baseline.name]["median_s"] / out[fast.name]["median_s"]
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
