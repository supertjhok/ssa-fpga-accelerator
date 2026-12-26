"""One generator per reaction, shared by its forward and reverse currents in opposite phase.

A random signal is + or -.  In state + the forward current is doubled and the reverse current is off;
in state - it is the other way round.  The signal changes state at a rate equal to the sum of the two mean
fluxes, so the net flux has the mean and the noise strength of two independent Poisson streams.
A reaction without a reverse is simply switched between twice its mean and zero.
"""
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import quad
from scipy.stats import poisson
import scipy.sparse as sp
from networks import IRREVERSIBLE, chain, dimer, summary_samples
from networks_study import NETS
from pdmp import passage, stationary

# pairs (forward, reverse or None) in the reaction order of networks.py
CASES = {"Kim set a": (NETS["Kim set a"], [(0, 1), (2, 3), (4, 5)], 40, 2e-4),
         "Woo Fig. 4-7(b)": (IRREVERSIBLE, [(0, 1), (2, 3), (4, None), (6, None)], 12, 5e-5),
         "chain of 3": (chain(3), [(0, None), (1, None), (2, None), (3, None)], 24, 2e-4),
         "dimer, driven": (dimer(False), [(0, 1), (2, None), (3, None)], 24, 2e-4)}


def simulate(a):
    name, seed, runs = a
    net, pairs, T, dt = CASES[name]
    rng = np.random.default_rng(seed)
    x = np.tile(net.steady()[:, None], (1, runs))
    s = rng.integers(0, 2, (len(pairs), runs)).astype(bool)
    out, every = [], int(2 / dt)
    for i in range(int(T / dt)):
        v = net.flux(np.maximum(x, 0))
        for p, (f, r) in enumerate(pairs):
            rate = v[f] + (v[r] if r is not None else 0)
            s[p] ^= rng.random(runs) < 0.5 * (1 - np.exp(-2 * rate * dt))
            v[f] = 2 * v[f] * s[p]
            if r is not None:
                v[r] = 2 * v[r] * ~s[p]
        x = x + dt * (net.S @ v)
        if i * dt > T / 2 and i % every == 0:
            out.append(x.copy())
    return name, np.concatenate(out, 1)


def one_species(m):
    """Exact law for 0 -> X -> 0: density proportional to x^(m/2-1) (1 + x/m) exp(-x^2/4m)."""
    top = m + 14 * np.sqrt(m) + 20
    g = lambda x: np.exp((m / 2 - 1) * np.log(x / m) - (x * x - m * m) / (4 * m)) * (1 + x / m)
    I = lambda h, a=0.0, b=top: quad(h, max(a, 1e-12), b, points=[m] if a < m < b else None, limit=400)[0]
    Z = I(g)
    mu = I(lambda x: x * g(x)) / Z
    var = I(lambda x: (x - mu) ** 2 * g(x)) / Z
    sk = I(lambda x: (x - mu) ** 3 * g(x)) / Z / var ** 1.5
    n = np.arange(int(top))
    p = np.array([I(g, k - .5 if k else 0, k + .5) for k in n]) / Z
    return dict(m=m, mean=mu, ratio=var / mu, skew=sk, poisson_skew=m ** -.5, tv=.5 * np.abs(p - poisson.pmf(n, m)).sum())


def gene(a):
    """Self-activating gene of bistable.py: switching times, and the fraction of time spent high."""
    b, V, K, lo, hi, mid, h = a
    x = np.arange(0, 2.4 * (V + b), h)
    n, i = len(x), np.arange(len(x))
    P, R = b + V * x ** 2 / (K ** 2 + x ** 2), x
    up, dn = 2 * P[:-1] / h, 2 * R[1:] / h
    M = sp.coo_matrix((np.concatenate([up, dn, P + R, P + R]),
                       (np.concatenate([i[:-1], n + i[1:], i, n + i]), np.concatenate([i[1:], n + i[:-1], n + i, i]))), shape=(2 * n, 2 * n)).tocsc()
    Q = (M - sp.diags(np.asarray(M.sum(1)).ravel())).tocsc()
    p = stationary(Q, 2, int(lo / h))
    return passage(Q, 2, x, lo, hi), passage(Q, 2, x, hi, lo), float(p[x > mid].sum())


if __name__ == "__main__":
    res = dict(one_species=[one_species(m) for m in (2, 5, 10, 20, 100)], networks={})
    for r in res["one_species"]:
        print({k: round(float(v), 3) for k, v in r.items()})
    with ProcessPoolExecutor(14) as ex:
        old = json.load(open("../results/bistable.json"))
        g = ex.map(gene, [(r["b"], r["V"], r["K"], *r["start"], r["fixed"][1], h) for r in old for h in (.02, .01)])
        got = list(ex.map(simulate, [(n, s, 500) for n in CASES for s in range(4)]))
        g = list(g)
    res["gene"] = []
    for i, r in enumerate(old):          # first-order scheme: extrapolate in the grid step
        q = [2 * f - c for c, f in zip(g[2 * i], g[2 * i + 1])]
        res["gene"].append(dict(b=r["b"], V=r["V"], K=r["K"], up=q[0], down=q[1], high=q[2], coarse=g[2 * i], fine=g[2 * i + 1]))
        print("gene", r["b"], r["V"], r["K"], np.round(q, 3), "exact", [round(r["exact"][k], 3) for k in ("up", "down", "high")])
    for n in CASES:
        q = res["networks"][n] = summary_samples(np.concatenate([x for a, x in got if a == n], 1))
        print(n, "mean", np.round(q["mean"], 2), "var/mean", np.round(q["ratio"], 3), "+-", np.round(q["ratio_se"], 3), "corr", np.round(q["corr"], 3))
    json.dump(res, open("../results/combined_design.json", "w"), indent=1, default=float)
