"""Filtered Gaussian noise current driving a log-domain integrator: dX/dt = p - X + X*i_n (unit removal rate).

i_n has variance s2 and bandwidth b (correlation exp(-b|t|)); both follow the present count X.
  "Eq. (4)": s2 constant, b ~ X            (the statistics of a random telegraph signal)
  "Eq. (8)": s2 ~ X,      b ~ X            (after the extra gain sqrt(I_A); flat spectrum fixed)
Both are set to give Poisson variance at 20 molecules.
"""
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np


def run(a):
    law, m, seed = a
    rng = np.random.default_rng(seed)
    kappa, N, T, dt = 2.0, 600, 14.0, 0.04 / (2 * m)   # b = kappa*X, 40 times the removal rate at 20 molecules
    L, z, out, every = np.full(N, np.log(m)), rng.normal(size=N), [], int(1 / dt)
    for i in range(int(T / dt)):
        X = np.exp(L)
        b = kappa * X
        s = np.sqrt(kappa * (X / 20 if law == "Eq. (8)" else 1.0))
        r = np.exp(-b * dt)
        z = z * r + np.sqrt(1 - r * r) * rng.normal(size=N)
        L = L + dt * (m / X - 1 + s * z)
        if i * dt > 5 and i % every == 0:
            out.append(np.exp(L))
    return law, m, np.concatenate(out)


if __name__ == "__main__":
    jobs = [(l, m, s) for m in (320, 80, 20) for l in ("Eq. (4)", "Eq. (8)") for s in range(2)]
    with ProcessPoolExecutor(12) as ex:
        o = list(ex.map(run, jobs))
    res = []
    for l in ("Eq. (4)", "Eq. (8)"):
        for m in (20, 80, 320):
            x = np.concatenate([q[2] for q in o if q[:2] == (l, m)])
            res.append(dict(law=l, set_mean=m, mean=x.mean(), ratio=x.var() / x.mean(), se=x.var() / x.mean() * np.sqrt(4 / len(x))))
            print({k: (round(float(v), 3) if k != "law" else v) for k, v in res[-1].items()})
    json.dump(res, open("../results/generator_2023.json", "w"), indent=1, default=float)
