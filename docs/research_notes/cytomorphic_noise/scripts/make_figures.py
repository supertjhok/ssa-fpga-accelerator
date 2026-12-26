"""Figures for the note, from results/*.json (plus short example paths simulated here)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import poisson, norm

BLUE, ORANGE, AQUA, INK, GREY, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.size": 8, "font.family": "serif", "mathtext.fontset": "cm", "axes.edgecolor": GREY, "axes.labelcolor": INK,
                     "xtick.color": GREY, "ytick.color": GREY, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": .6, "legend.frameon": False, "legend.fontsize": 7.5, "axes.titlesize": 8, "axes.titlelocation": "left",
                     "pdf.fonttype": 42})
R = lambda n: json.load(open(f"../results/{n}.json"))
save = lambda f, n: (f.savefig(f"../figures/{n}.pdf", bbox_inches="tight", metadata=dict(CreationDate=None)), plt.close(f))

# 1. what one path looks like, mean 10, three lifetimes
rng, m, T = np.random.default_rng(12), 10, 4.0
fig, ax = plt.subplots(3, 1, figsize=(5.6, 4.3), sharex=True, sharey=True, gridspec_kw=dict(hspace=.42))
t, n, ts, ns = 0.0, m, [0.0], [m]
while t < T:
    t += rng.exponential(1 / (m + n)); n += 1 if rng.random() < m / (m + n) else -1
    ts.append(t); ns.append(n)
ax[0].step(ts, ns, where="post", color=BLUE, lw=1.3)
dt = 1e-3; x = [m]
for _ in range(int(T / dt)):
    x.append(max(x[-1] + (m - x[-1]) * dt + np.sqrt((m + max(x[-1], 0)) * dt) * rng.normal(), 0))
ax[1].plot(np.arange(len(x)) * dt, x, color=BLUE, lw=.9)
x, s, S = [m], 1, []
for _ in range(int(T / dt)):
    if rng.random() < m / 2 * dt: s = 1 - s
    S.append(s); x.append(x[-1] + dt * (2 * m * s - x[-1]))
tt = np.arange(len(x)) * dt
ax[2].plot(tt, x, color=ORANGE, lw=1.6)
ax[2].fill_between(tt[:-1], 0, 1.2, where=np.array(S) > 0, color=GREY, alpha=.55, lw=0, step="post")
for a, c in zip(ax, ("Exact: every reaction is a jump of one molecule (20 jumps per lifetime on average)",
                     "Chemical Langevin: both reactions replaced by Gaussian noise of the same strength",
                     "Chip model: production switched between twice its mean and zero (5 toggles per lifetime)")):
    a.set_title(c, color=INK); a.set_ylabel("molecules"); a.axhline(m, color=GRID, lw=.8, zorder=0)
ax[2].text(4.03, .1, "switch on", color=GREY, fontsize=7); ax[2].set_xlabel("time (lifetimes of one molecule)")
ax[0].set_xlim(0, T); ax[0].set_ylim(0, 22)
save(fig, "paths")

# 2. stationary laws
D = {r["mean"]: r for r in R("single_species")}
fig, ax = plt.subplots(1, 2, figsize=(5.9, 2.3), gridspec_kw=dict(wspace=.28))
for a, mean, top in zip(ax, (5, 20), (15, 42)):
    k = np.arange(top + 1)
    a.plot(k, poisson.pmf(k, mean), "o", color=INK, ms=3.6, label="exact (Poisson)")
    for key, c, l in (("both", BLUE, "both fluxes switched"), ("production", ORANGE, "production switched"), ("removal", AQUA, "removal switched")):
        a.plot(D[mean][key]["x"], D[mean][key]["pdf"], color=c, lw=1.6, label=l)
    a.set_xlim(0, top); a.set_ylim(0, 1.45 * poisson.pmf(k, mean).max() if mean == 5 else None); a.set_xlabel("molecules"); a.set_title(f"mean {mean}")
ax[0].set_ylabel("probability (density)"); ax[0].annotate("rises to 1.7", (2.55, .235), (4.2, .235), color=GREY, fontsize=7, va="center", arrowprops=dict(arrowstyle="-", color=GREY, lw=.6))
h, l = ax[1].get_legend_handles_labels()
fig.legend(h, l, ncol=4, loc="lower center", bbox_to_anchor=(.5, -.16), handlelength=1.4, columnspacing=1.2)
save(fig, "laws")

# 3. the irreversible network: measured waveforms against models
F = R("fig47"); fits = {(f["data"], f["model"], f["free"]): f for f in F["fits"]}
ex, one = fits["b_chip", "exact, nothing fitted", 0]["pred"], fits["b_chip", "one-sided", 1]["pred"]
W = F["waveforms"]
fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.5), gridspec_kw=dict(wspace=.42, width_ratios=(1.15, 1, 1)))
lab = ["A", "B", "C"]
a = ax[0]
for i in range(3):
    a.plot([i - .3, i + .3], [ex[i]] * 2, color=BLUE, lw=2); a.plot([i - .3, i + .3], [one[i]] * 2, color=ORANGE, lw=2)
a.errorbar(np.arange(3) - .1, W["b_copasi"]["stats"][:3], W["b_copasi"]["se"][:3], fmt="o", mfc="white", color=INK, ms=4.5, lw=1)
a.errorbar(np.arange(3) + .1, W["b_chip"]["stats"][:3], W["b_chip"]["se"][:3], fmt="o", color=INK, ms=4.5, lw=1)
a.set_xticks(range(3), lab); a.set_ylim(0, 1.5); a.set_ylabel("variance / mean"); a.set_title("(a) variances")
for a, key, tl in ((ax[1], "AC", "(b) A with later C"), (ax[2], "BC", "(c) B with later C")):
    L = F["lags"]
    a.plot(L["exact"]["tau"], L["exact"][key], color=BLUE, lw=1.6, label="exact network")
    a.plot(L["one"]["tau"], L["one"][key], color=ORANGE, lw=1.6, label="noise on forward fluxes only")
    a.plot(L["b_copasi"]["tau"], L["b_copasi"][key], "o", mfc="white", color=INK, ms=3.6, mew=.8, label="COPASI waveform")
    a.plot(L["b_chip"]["tau"], L["b_chip"][key], "o", color=INK, ms=2.8, label="chip waveform")
    a.axvline(0, color=GRID, lw=.8, zorder=0); a.axhline(0, color=GRID, lw=.8, zorder=0)
    a.set_xlabel("delay (ms)"); a.set_title(tl); a.set_xlim(-20, 20)
ax[1].set_ylabel("correlation")
h, l = ax[1].get_legend_handles_labels()
fig.legend(h, l, ncol=4, loc="lower center", bbox_to_anchor=(.5, -.14), handlelength=1.4, columnspacing=1.2)
save(fig, "fig47")

# 4. switch
B = R("bistable")[0]
fig, ax = plt.subplots(figsize=(5.2, 2.5))
ax.plot(B["exact"]["x"], B["exact"]["pdf"], "o", color=INK, ms=2.6, label="exact")
ax.plot(B["switched, all fluxes"]["x"], B["switched, all fluxes"]["pdf"], color=BLUE, lw=1.6, label="both fluxes switched")
ax.plot(B["switched, production only"]["x"], B["switched, production only"]["pdf"], color=ORANGE, lw=1.6, label="production switched")
x = np.linspace(0, 130, 600)
for (mu, v), lb in ((B["mfk"]["from_low"], "MFK, started low or high (each scaled to 1/2)"), (B["mfk"]["from_high"], None)):
    ax.plot(x, .5 * norm.pdf(x, mu, np.sqrt(v)), color=AQUA, lw=1.4, ls=(0, (4, 2)), label=lb)
ax.set_yscale("log"); ax.set_ylim(1e-5, 6); ax.set_xlim(0, 130); ax.set_xlabel("molecules"); ax.set_ylabel("probability (density)"); ax.legend(loc="upper right", handlelength=1.8)
save(fig, "switch")

