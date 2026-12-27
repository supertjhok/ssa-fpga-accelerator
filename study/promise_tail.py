"""Are calculated promises (ssafpga/promise.py) missed as rarely as they say? Trajectory lengths drawn from known
distributions, so the true chance that a job is late can be computed. One trajectory per slot (or n in all): the job
ends with its longest trajectory. Writes study/results/promise_tail.json (about a minute).

    python study/promise_tail.py
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ssafpga import promise as P  # noqa: E402

KINDS = {"normal, sd 3 %": stats.norm(1e5, 3e3), "gamma, shape 12": stats.gamma(12, scale=1e4), "beta(2, 3), bounded": stats.beta(2, 3, scale=1e5),
         "lognormal, sigma 0.27": stats.lognorm(.27, scale=1e5), "exponential": stats.expon(1e4, 1e5), "lognormal, sigma 0.8": stats.lognorm(.8, scale=1e5)}
LEVELS, PILOTS = (.99, .999), 60


def survival(fit, x):
    xs, u, scale, shape = fit
    k = max(20, int(P.TAIL * len(xs)))
    if x <= u or scale <= 0:
        return 1 - np.searchsorted(xs, x, "right") / len(xs)
    y = (x - u) / scale
    return k / len(xs) * (np.exp(-y) if abs(shape) < 1e-6 else max(0., 1 + shape * y) ** (-1 / shape))


def miss(job):
    """For one pilot and each level: the true chance that the longest of n exceeds the promise, and promise / true quantile."""
    kind, seed, m, n, guard = job
    P.SHAPE_GUARD = guard
    d, rng = KINDS[kind], np.random.default_rng([seed, m, n])
    x, out = d.rvs(m, random_state=rng), []
    fits = [P.fit_tail(rng.choice(x, m)) for _ in range(40)]             # as P.simulate resamples the pilot
    for p in LEVELS:
        lo, hi = fits[0][0][0], fits[0][0][-1] * 20
        for _ in range(45):
            t = (lo + hi) / 2
            lo, hi = (t, hi) if np.mean([(1 - survival(f, t)) ** n for f in fits]) < p else (lo, t)
        out.append((1 - (1 - d.sf(hi)) ** n, hi / d.isf(1 - p ** (1 / n))))
    return out


def main():
    guard, rows = P.SHAPE_GUARD, []
    cases = [(m, n, g) for m, n in ((16000, 512), (16000, 8000)) for g in (0.0, guard)]
    jobs = [(k, s, m, n, g) for m, n, g in cases for k in KINDS for s in range(PILOTS)]
    with ProcessPoolExecutor(10) as ex:
        r = np.array(list(ex.map(miss, jobs, chunksize=8))).reshape(len(cases), len(KINDS), PILOTS, len(LEVELS), 2)
    for c, (m, n, g) in enumerate(cases):
        for i, k in enumerate(KINDS):
            row = dict(lengths=k, pilot=m, trajectories=n, shape_guard=g)
            for j, p in enumerate(LEVELS):
                row[f"missed_at_{p}"] = float(r[c, i, :, j, 0].mean())
                row[f"time_over_exact_at_{p}"] = float(r[c, i, :, j, 1].mean())
            rows.append(row)
            print(f"{k:24s} n {n:5d} guard {g}: " + "; ".join(f"{p}: missed {100 * row[f'missed_at_{p}']:.3f} %, time x {row[f'time_over_exact_at_{p}']:.3f}" for p in LEVELS))
    (ROOT / "study" / "results" / "promise_tail.json").write_text(json.dumps(dict(pilots=PILOTS, rows=rows), indent=1) + "\n")


if __name__ == "__main__":
    main()
