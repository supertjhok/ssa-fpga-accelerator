"""Compare the Fig. 4-7 waveforms with the exact network and with chip noise models.

usage: python fit_fig47.py DIR   (DIR holds fig47.npz and fig216.npz from extract_fig47.py)
"""
import json
import sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from networks import IRREVERSIBLE as net, summary

rng = np.random.default_rng(0)
D = np.load(sys.argv[1] + "/fig47.npz")


def stats(X):
    r = np.corrcoef(X)[np.triu_indices(len(X), 1)]
    return np.concatenate([X.var(1) / X.mean(1), r])


def block_bootstrap(fun, X, L, B=3000):
    n = X.shape[1]
    o = [fun(np.concatenate([X[:, a:a + L] for a in rng.integers(0, n - L, n // L)], 1)) for _ in range(B)]
    return np.cov(np.array(o).T)


res = {}
for key in ("a_copasi", "a_chip", "b_copasi", "b_chip"):
    X = D[key]
    n = 2700 if "copasi" in key else 4500
    X = X[:, n // 90:-5]          # drop the first 0.1 s (12 lifetimes)
    C = block_bootstrap(stats, X, int(0.08 / 9 * n))
    me = block_bootstrap(lambda Y: Y.mean(1), X, int(0.08 / 9 * n))
    res[key] = dict(mean=X.mean(1).tolist(), mean_se=np.sqrt(np.diag(me)).tolist(), stats=stats(X).tolist(),
                    se=np.sqrt(np.diag(C)).tolist(), cov=C.tolist())
    print(key, "mean", X.mean(1).round(1), "var/mean, corr", stats(X).round(3), "+-", np.sqrt(np.diag(C)).round(3))


def predict(strength):
    d = summary(*net.lna(strength)[:2])
    return np.array(d["ratio"] + d["corr"])


def structure(kind, p):
    p = np.broadcast_to(p, 3)
    if kind == "one-sided":          # noise on the two productions and on binding only
        return predict([p[0], 0, p[1], 0, p[2], 0, 0])
    if kind == "all fluxes":         # exact structure; block strengths scaled
        return predict([p[0], p[0], p[1], p[1], p[2], p[2], p[2]])
    from scipy.linalg import solve_continuous_lyapunov
    m, _, J = net.lna(np.ones(7))    # separate, uncorrelated noise for each species
    d = np.diag(net.S @ np.diag(net.flux(m)) @ net.S.T) * p
    s = summary(m, solve_continuous_lyapunov(J, -np.diag(d)))
    return np.array(s["ratio"] + s["corr"])


fits = []
for key in ("b_copasi", "b_chip"):
    y, W = np.array(res[key]["stats"]), np.linalg.inv(np.array(res[key]["cov"]))
    chi = lambda q: float((y - q) @ W @ (y - q))
    q = structure("all fluxes", 1.0)
    fits.append(dict(data=key, model="exact, nothing fitted", free=0, p=[1.0], chi2=chi(q), dof=6, pred=q.tolist()))
    for kind, start in (("one-sided", 1.5), ("all fluxes", 1.0), ("separate per species", 1.0)):
        for k in (1, 3):
            f = lambda lp: chi(structure(kind, np.exp(lp)))
            o = min((minimize(f, np.log(np.full(k, s)), method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-6, maxiter=4000))
                     for s in (start, start / 2)), key=lambda r: r.fun)
            H = np.zeros((k, k)); h = 0.02
            for i in range(k):
                for j in range(k):
                    e, g = np.eye(k)[i] * h, np.eye(k)[j] * h
                    H[i, j] = (f(o.x + e + g) - f(o.x + e - g) - f(o.x - e + g) + f(o.x - e - g)) / (4 * h * h)
            se = np.sqrt(np.abs(np.diag(np.linalg.pinv(H / 2)))) * np.exp(o.x)
            fits.append(dict(data=key, model=kind, free=k, p=np.exp(o.x).tolist(), p_se=se.tolist(), chi2=o.fun, dof=6 - k,
                             pred=structure(kind, np.exp(o.x)).tolist()))
for f in fits:
    print(f"{f['data']:9s} {f['model']:22s} free {f['free']} p {np.round(f['p'],2)} +- {np.round(f.get('p_se',[0]),2)} chi2 {f['chi2']:8.1f} / {f['dof']}  pred {np.round(f['pred'],3)}")

# lagged correlations: C(tau) = P expm(J' tau)
lags = {}
best = [f for f in fits if f["data"] == "b_chip" and f["model"] == "one-sided" and f["free"] == 1][0]["p"][0]
for name, st in (("exact", np.ones(7)), ("one", net.one_sided(best))):
    m, P, J = net.lna(st)
    s = np.sqrt(np.diag(P))
    tau = np.linspace(-20, 20, 161)
    c = [(expm(J * t * .12) @ P if t >= 0 else P @ expm(-J.T * t * .12)) / np.outer(s, s) for t in tau]  # <x(t+tau) x(t)'>
    lags[name] = dict(tau=tau.tolist(), AC=[float(q[2, 0]) for q in c], BC=[float(q[2, 1]) for q in c], AB=[float(q[1, 0]) for q in c])
for key, dt in (("b_copasi", 9000 / 2700), ("b_chip", 2.0)):
    X = D[key][:, 50:-5]
    Z = (X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True)
    n, M = Z.shape[1], int(20 / dt)
    L = range(-M, M + 1)
    cc = lambda i, j: [float((Z[i][max(0, -l):n - max(0, l)] * Z[j][max(0, l):n - max(0, -l)]).mean()) for l in L]
    lags[key] = dict(tau=[l * dt for l in L], AC=cc(0, 2), BC=cc(1, 2), AB=cc(0, 1))

# gene chip, Fig. 2-16(b): 1600 nA full scale, molecules = nA/2 as on the axes of Fig. 2-17
G, gene = np.load(sys.argv[1] + "/fig216.npz"), []
for k in G.files:
    s = G[k][1500:-5] / 2
    z = s - s.mean()
    ac = np.array([(z[:-q] * z[q:]).mean() for q in range(1, 400)]) / z.var()
    L = 8 * int(np.argmax(ac < np.exp(-1)) + 1)
    f = lambda Y: np.array([Y[0].var() / Y[0].mean(), ((Y[0] - Y[0].mean()) ** 3).mean() / Y[0].std() ** 3])
    e = np.sqrt(np.diag(block_bootstrap(f, s[None], L, 1000)))
    v = f(s[None])
    gene.append(dict(mean=s.mean(), ratio=v[0], ratio_se=e[0], skew=v[1], skew_se=e[1], min=s.min(), max=s.max(),
                     snr_db=10 * np.log10(s.mean() ** 2 / s.var())))
    print("gene chip", {a: round(float(b), 2) for a, b in gene[-1].items()})
# Fig. 2-17, "MATLAB (Gillespie algorithm)" marks read off the raster image as (column, row) pixels.
# Rows: 0 dB at 929.5, 25 dB at 186.  Columns: log scale fixed by the first and last chip traces.
ref = []
for c, r in ((153, 792), (370, 680), (551, 555), (766, 443), (971, 333), (1159, 226)):
    n = gene[1]["mean"] * (gene[-1]["mean"] / gene[1]["mean"]) ** ((c - 153) / (1159 - 153))
    db = (929.5 - r) / (929.5 - 186) * 25
    ref.append(dict(mean=n, snr_db=db, ratio=n / 10 ** (db / 10)))
    print("reference", {a: round(float(b), 2) for a, b in ref[-1].items()})

# circuit noise: add to the one-sided model an independent noise with SD = rho * mean on every output
y, W = np.array(res["b_chip"]["stats"]), np.linalg.inv(np.array(res["b_chip"]["cov"]))


def with_device(p, rho2):
    m, P, _ = net.lna([p[0], 0, p[1], 0, p[2], 0, 0])
    d = summary(m, P + np.diag(rho2 * m ** 2))
    q = np.array(d["ratio"] + d["corr"])
    return float((y - q) @ W @ (y - q))


grid = np.linspace(0, 2e-3, 81)
prof = []
for r2 in grid:
    o = minimize(lambda lp: with_device(np.exp(lp), r2), np.log([1.5, 1.5, 1.2]), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-5, maxiter=3000))
    prof.append(o.fun)
prof = np.array(prof)
ok = grid[prof - prof.min() < 3.84]
device = dict(best_rho2=float(grid[prof.argmin()]), upper95_rho2=float(ok.max()), chi2_min=float(prof.min()))
device["upper95_snr_db"] = 10 * np.log10(1 / max(device["upper95_rho2"], 1e-12))
print("circuit noise", device)
json.dump(dict(waveforms=res, fits=fits, lags=lags, gene_chip=gene, fig217_reference=ref, device=device),
          open("../results/fig47.json", "w"), indent=1, default=float)
