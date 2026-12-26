"""Independent check of bistable.py: Monte Carlo first passage, low to high state."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np


def run(a):
    kind, seed, N, T, dt = a
    rng = np.random.default_rng(seed)
    f = lambda x: 3 + 100 * x * x / (47.0 ** 2 + x * x)
    x, s, r = np.full(N, 4.0), rng.integers(0, 2, N), rng.integers(0, 2, N)
    hits = 0
    if kind == "exact":                  # Gillespie, event by event
        t = np.zeros(N)
        x = x.round()
        while (t < T).any():
            F = f(x)
            t = t + rng.exponential(size=N) / (F + x)
            on = t < T
            x = x + np.where(rng.random(N) * (F + x) < F, 1, -1) * on
            h = x >= 75
            hits += h.sum(); x[h] = 4.0
        return kind, int(hits), N * T
    time = 0.0
    for _ in range(int(T / dt)):
        F = f(x)
        if kind == "production":
            s ^= rng.random(N) < F / 2 * dt
            x = x + dt * (2 * F * s - x)
        else:
            s ^= rng.random(N) < F * dt
            r ^= rng.random(N) < x * dt
            x = np.maximum(x + dt * (2 * F * s - 2 * x * r), 0)
        time += N * dt
        h = x >= 75
        if h.any():                      # count and restart in the low state
            hits += h.sum(); x[h] = 4.0
    return kind, int(hits), time


if __name__ == "__main__":
    jobs = [("exact", s, 1500, 1000, 0) for s in range(2)] + [(k, s, 700, 400, 3e-4) for k in ("both", "production") for s in range(6)]
    with ProcessPoolExecutor(14) as ex:
        o = list(ex.map(run, jobs))
    B, out = json.load(open("../results/bistable.json"))[0], {}
    for k, ref in (("exact", "exact"), ("both", "switched, all fluxes"), ("production", "switched, production only")):
        h, t = sum(q[1] for q in o if q[0] == k), sum(q[2] for q in o if q[0] == k)
        out[k] = dict(hits=h, mean_time=t / h, rel_se=h ** -0.5, solver=B[ref]["up"])
        print(k, out[k])
    json.dump(out, open("../results/check_switching.json", "w"), indent=1)
