"""Does the path-weight estimate of the window averages (ssafpga/window_error.py) give the true error? No board needed.

    python study/window_error_check.py        # about a minute; writes study/results/window_error.json

Five growing models, each with windows 20 to 40 times coarser than the lane's, so that the error is large enough to see:

- law: the lane's trajectories, weighted, against an independent exact solver (rssa_cpu, volume at every instant);
- lane: the same trajectories unweighted, which must differ if the test is to mean anything;
- cover: how often the interval from 4,096 trajectories misses the value from all of them;
- as used: the error with the lane's own windows, and the time to measure it."""
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "stage1"), str(ROOT / "compiler")]
import ir as I  # noqa: E402

from ssafpga import engines as E  # noqa: E402
from ssafpga import window_error as W  # noqa: E402
from ssafpga.model import Model  # noqa: E402
from ssafpga.moments import STATS  # noqa: E402

OUT = ROOT / "study" / "results" / "window_error.json"
GRID = (1.0, 2.0, 3.0)


def problem(name: str) -> E.Problem:
    n, V, c = (lambda i: ["n", i]), ["V", "c"], (lambda v: ["c", v])
    ma, mul, add, div = I.MassAction, ["*"], ["+"], ["/"]
    growth, division = I.VolumeLaw("linear" if "linear" in name else "exponential", 0.6), None
    if "dividing" in name:
        division = I.Division(at=2.0, reset=1.0)
    if "laws" in name:                      # S fed, converted by E and lost with inhibition by P; E made by a Hill law of S / V
        lose = [c(12.0), n(0), mul, c(8.0), V, mul, c(1.0), n(2), c(3.0), V, mul, div, add, mul, n(0), add, div]
        make = [c(6.0), n(0), c(2.0), ["^"], mul, c(6.0), V, mul, c(2.0), ["^"], n(0), c(2.0), ["^"], add, div]
        rx = [("convert", {0: -1, 2: 1}, I.Program("rational", [c(2.5), n(1), mul, n(0), mul, c(10.0), V, mul, n(0), add, div])),
              ("lose", {0: -1}, I.Program("rational", lose)), ("make", {1: 1}, I.Program("rational", make)),
              ("feed", {0: 1}, ma(8.0, {}, {"V:c": 1.0})), ("e-", {1: -1}, ma(0.8, {1: 1})), ("p-", {2: -1}, ma(1.0, {2: 1}))]
        species, x0 = ["S", "E", "P"], [6, 3, 2]
    else:
        rx = [("in", {0: 1}, ma(20.0, {}, {"V:c": 1.0})), ("out", {0: -1}, ma(1.0, {0: 1})),
              ("pair", {0: -2, 1: 1}, ma(0.05, {0: 2}, {"V:c": -1.0})), ("pair-", {1: -1}, ma(0.5, {1: 1}))]
        species, x0 = ["A", "B"], [5, 0]
    ir = I.ModelIR(name, species, x0, [I.Reaction(i, d, p, "c") for i, d, p in rx], ["c"] * len(x0),
                   [I.Compartment("c", 1.0, growth, division)])
    return E.Problem(Model(None, ROOT / f"{name}.net", ir), GRID[-1], times=GRID)


def one(name: str, eps: float, size: int, threads: int) -> dict:
    p, small = problem(name), 4096
    logw, x, info = W.paths(W.compiled(p, eps, 3), size, 3, threads=threads)
    w = np.exp(logw)[:, :, None]
    x = np.concatenate([x, x * x], 2)                                     # means and second moments
    ex = E.RssaCpu().run(p, size, 77, threads=threads).mom
    k = len(p.values)
    m, v = ex.mean.reshape(-1, k), ex.var.reshape(-1, k)
    sd3, k4 = ex.skew.reshape(-1, k) * v ** 1.5, (ex.exkurt.reshape(-1, k) + 3) * v ** 2
    want = np.concatenate([m, v + m * m], 1)
    noise = np.concatenate([v, k4 - v * v + 4 * m * sd3 + 4 * m * m * v], 1) / ex.n
    mean = w.mean()
    fw = ((w - 1) * (x - x.mean(0))) + x                                  # E[w] = 1 removes the noise of the weights' mean
    z_law = (fw.mean(0) - want) / np.sqrt(fw.var(0) / size + noise)
    z_lane = (x.mean(0) - want) / np.sqrt(x.var(0) / size + noise)
    # coverage: samples of 4,096 against all the paths
    x = x[:, :, :k]
    full = W.compare(logw, x, 1.0, detail=True)
    truth = {s: full["signed"][s] for s in STATS}
    miss = tests = 0
    for a in range(0, size - small + 1, small):
        r = W.compare(logw[a:a + small], x[a:a + small], 1.0, detail=True)
        for s in STATS:
            miss += int((np.abs(np.array(r["signed"][s]) - np.array(truth[s])) > np.array(r["radius"][s])).any())
            tests += 1
    used = W.measure(p, 0.05)
    return dict(model=name, window=eps, trajectories=size, events=info["events"] / size, sd_weight=float(np.exp(logw).std(0).max()),
                mean_weight=float(mean), law_max_z=float(np.abs(z_law).max()), lane_max_z=float(np.abs(z_lane).max()), tests_z=int(z_law.size),
                error={s: full["gap"][s] for s in STATS}, intervals=tests, missed=miss,
                as_used={k: used[k] for k in ("status", "n", "sd_weight", "gap", "upper", "seconds")})


def main() -> None:
    t0 = time.perf_counter()
    jobs = [("exponential", 0.2), ("linear", 0.4), ("dividing", 0.2), ("laws", 0.4), ("laws dividing", 0.4)]
    with ThreadPoolExecutor(len(jobs)) as ex:
        rows = list(ex.map(lambda j: one(*j, 409_600, 4), jobs))
    for r in rows:
        print(json.dumps({k: v if not isinstance(v, float) else round(v, 5) for k, v in r.items()}))
    ok = all(r["law_max_z"] < 4 and r["lane_max_z"] > 5 and r["missed"] <= 0.05 * r["intervals"] and math.isclose(r["mean_weight"], 1, abs_tol=0.01)
             for r in rows)
    print("PASS" if ok else "FAIL", f"{time.perf_counter() - t0:.0f} s")
    OUT.write_text(json.dumps(dict(rows=rows, passed=ok), indent=1) + "\n")
    sys.exit(not ok)


if __name__ == "__main__":
    main()
