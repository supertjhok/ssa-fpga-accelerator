"""Production-removal pair (0 -> X -> 0, unit removal rate): stationary law under each noise model."""
import json
import numpy as np
from scipy.stats import poisson, beta
from pdmp import generator, stationary, moments

out = []
for m in (2, 5, 10, 20, 50, 100):
    h = 0.005
    x = np.arange(0, m + 12 * np.sqrt(m) + 20, h)
    row = dict(mean=m, poisson=dict(ratio=1.0, skew=m ** -0.5))
    k = np.arange(0, 400)
    pk = poisson.pmf(k, m)
    # exact law for switched production: 2m * Beta(m/2, m/2)
    row["production_exact"] = dict(ratio=m / (m + 1), skew=0.0, max=2 * m)
    for name, a, b, f in (("production", 1, 0, 2.0), ("removal", 0, 1, 2.0), ("both", 1, 1, 1.0)):
        Q, n = generator(x, lambda y: m + 0 * y, lambda y: y, a, b, f)
        p = stationary(Q, n, int(m / h))
        mean, var, sk = moments(x, p)
        bins = np.add.reduceat(p, np.searchsorted(x, np.concatenate([[0], np.arange(0.5, x[-1], 1)])))
        q = np.pad(bins, (0, 400))[:400]
        row[name] = dict(mean=mean, ratio=var / mean, skew=sk, tv=float(0.5 * np.abs(q - pk).sum()),
                         p_low=float(p[x < 0.5].sum()))
        if m in (5, 20):
            row[name]["x"], row[name]["pdf"] = x[::20].tolist(), (p / h)[::20].tolist()
    row["poisson"]["p_low"] = float(np.exp(-m))
    # independent samples needed to tell zero skew from the Poisson skew at 3 standard errors
    row["samples_for_skew"] = float((3 * np.sqrt(6) * np.sqrt(m)) ** 2)
    out.append(row)
    print(m, {k: {a: round(b, 3) for a, b in v.items() if not isinstance(b, list)} for k, v in row.items() if isinstance(v, dict)})
json.dump(out, open("../results/single_species.json", "w"))
