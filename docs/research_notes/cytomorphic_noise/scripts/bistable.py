"""Self-activating gene with two stable states: switching times under each noise model.

Production b + V n^2/(K^2+n^2), removal n.  Times are in removal lifetimes.
"""
import json
import sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.optimize import brentq
from pdmp import generator, stationary, passage


def birth_death(f, lo, hi, N):
    n = np.arange(N + 1)
    F, D = f(n * 1.0), n * 1.0
    lp = np.concatenate([[0], np.cumsum(np.log(F[:-1] / D[1:]))])
    p = np.exp(lp - lp.max()); p /= p.sum()
    up = sum(p[:i + 1].sum() / (p[i] * F[i]) for i in range(lo, hi))
    dn = sum(p[i:].sum() / (p[i] * D[i]) for i in range(lo + 1, hi + 1))
    return n, p, up, dn


def diffusion(f, two, lo, hi, X):
    """Langevin model, x' = f - x with noise strength f + x (both) or 2f (production only); Ito."""
    x = np.linspace(0, X, 200001)
    a, d = f(x) - x, (f(x) + x if two else 2 * f(x))
    phi = cumulative_trapezoid(2 * a / d, x, initial=0)
    w = np.exp(phi - phi.max()) / d
    W = cumulative_trapezoid(w, x, initial=0)
    e = np.exp(-(phi - phi.max()))
    s = (x >= lo) & (x <= hi)
    up = np.trapezoid(2 * e[s] * W[s], x[s])
    dn = np.trapezoid(2 * e[s] * (W[-1] - W[s]), x[s])
    return x, w / W[-1], up, dn


def mfk(f, K, V, x0):
    """Mean and variance with third and higher central moments dropped (rate expanded to second order)."""
    f1 = lambda m: 2 * V * K * K * m / (K * K + m * m) ** 2
    f2 = lambda m: 2 * V * K * K * (K * K - 3 * m * m) / (K * K + m * m) ** 3
    rhs = lambda t, z: [f(z[0]) + f2(z[0]) * z[1] / 2 - z[0], 2 * (f1(z[0]) - 1) * z[1] + f(z[0]) + f2(z[0]) * z[1] / 2 + z[0]]
    s = solve_ivp(rhs, (0, 400), [x0, x0], method="LSODA", rtol=1e-8, atol=1e-8)
    return [float(q) for q in s.y[:, -1]]


def chip(args):
    b, V, K, lo, hi, mid, X, h, np_, nr, s = args
    f = lambda n: b + V * n ** 2 / (K ** 2 + n ** 2)
    x = np.arange(0, X, h)
    Q, k = generator(x, f, lambda y: y, np_, nr, s)
    p = stationary(Q, k, int(lo / h))
    return passage(Q, k, x, lo, hi), passage(Q, k, x, hi, lo), float(p[x > mid].sum()), float((p * x).sum()), (x[::50].tolist(), (p / h)[::50].tolist())


if __name__ == "__main__":
    res = []
    for b, V, K in ((3, 100, 47), (4, 150, 70)):
        f = lambda n: b + V * n ** 2 / (K ** 2 + n ** 2)
        g = np.linspace(0.1, V + b, 4000)
        sg = np.where(np.diff(np.sign(f(g) - g)))[0]
        lo_, mid, hi_ = [brentq(lambda n: f(n) - n, g[i], g[i + 1]) for i in sg]
        lo, hi = round(lo_), round(hi_)
        X = 2.4 * (V + b)
        n, p, up, dn = birth_death(f, lo, hi, int(X))
        r = dict(b=b, V=V, K=K, fixed=[lo_, mid, hi_], start=[lo, hi])
        r["exact"] = dict(up=up, down=dn, high=float(p[n > mid].sum()), mean=float((n * p).sum()), var=float((n * n * p).sum() - (n * p).sum() ** 2),
                          x=n.tolist(), pdf=p.tolist())
        for name, two in (("Langevin, all fluxes", True), ("Langevin, production only", False)):
            x, q, u, d = diffusion(f, two, lo, hi, X)
            r[name] = dict(up=float(u), down=float(d), high=float(np.trapezoid(q[x > mid], x[x > mid])))
        jobs = [(b, V, K, lo, hi, mid, X, h, *c) for h in (0.02, 0.01) for c in ((1, 1, 1.0), (1, 0, 2.0), (1, 0, 1.41))]
        with ProcessPoolExecutor(6) as ex:
            o = list(ex.map(chip, jobs))
        for i, name in enumerate(("switched, all fluxes", "switched, production only", "switched, production only, f=1.41")):
            c, e = o[i], o[i + 3]     # first-order scheme: extrapolate in the grid step
            ex2 = [float(2 * e[j] - c[j]) for j in range(4)]
            r[name] = dict(up=ex2[0], down=ex2[1], high=ex2[2], mean=ex2[3], coarse=c[:3], fine=e[:3], x=e[4][0], pdf=e[4][1])
        r["mfk"] = dict(from_low=mfk(f, K, V, lo_), from_high=mfk(f, K, V, hi_))
        res.append(r)
        print((b, V, K), "states", np.round(r["fixed"], 1))
        for k2, v in r.items():
            if isinstance(v, dict):
                print("  ", k2, {a: (round(c, 3) if isinstance(c, float) else np.round(c, 2).tolist()) for a, c in v.items() if a not in ("x", "pdf")})
    json.dump(res, open("../results/bistable.json", "w"))
