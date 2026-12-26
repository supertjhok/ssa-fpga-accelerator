"""Steady-state statistics of test networks under each noise model."""
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from networks import IRREVERSIBLE, binding, chain, gene, dimer, summary, summary_samples

KIM = [(610, 102, 5100, 102, 2.66, 40), (8400, 120, 36000, 120, 0.44, 60), (60000, 120, 102000, 102, 0.142, 102)]
NETS = {}
for i, k in enumerate(KIM):
    s = k[1]
    NETS[f"Kim set {'abc'[i]}"] = binding(f"kim{i}", *[q / s for q in k], guess=[(6, 50, 20), (70, 300, 150), (500, 1000, 700)][i])
NETS["Woo Fig. 4-7(b)"] = IRREVERSIBLE
NETS["chain of 3"] = chain(3)
NETS["gene, b=2"] = gene(2.0)
NETS["dimer, reversible"] = dimer(True)
NETS["dimer, driven"] = dimer(False)
SIM = {"Kim set a": (40, 2e-4, 30), "Woo Fig. 4-7(b)": (12, 5e-5, 10), "chain of 3": (24, 5e-4, 16),
       "gene, b=2": (120, 5e-4, 60), "dimer, reversible": (24, 2e-4, 12), "dimer, driven": (24, 2e-4, 12)}


def job(a):
    kind, name, f, seed = a
    net, (T, dt, Te) = NETS[name], SIM[name]
    if kind == "ssa":
        return a, net.ssa(3000, Te, seed)
    return a, net.switched(500, T, dt, f, seed, warm=T / 2, every=2.0 if name != "gene, b=2" else 20.0)


if __name__ == "__main__":
    out = {}
    for name, net in NETS.items():
        n = len(net.k)
        m, P, _ = net.lna(np.ones(n))
        D = lambda st: net.S @ np.diag(net.flux(m) * st) @ net.S.T
        out[name] = dict(species=net.species, exact_lna=summary(m, P), one_sided=summary(*net.lna(net.one_sided())[:2]),
                         per_species=summary(*net.independent()), mfk=summary(*net.mfk()),
                         noise_error=(D(net.one_sided()) - D(np.ones(n))).round(6).tolist())
    jobs = [(k, nm, f, s) for nm in SIM for k, f in (("ssa", 0), ("chip", 2.0)) for s in range(4)]
    with ProcessPoolExecutor(14) as ex:
        got = list(ex.map(job, jobs))
    for nm in SIM:
        for kind, key in (("ssa", "exact_ssa"), ("chip", "one_sided_switched")):
            out[nm][key] = summary_samples(np.concatenate([x for a, x in got if a[0] == kind and a[1] == nm], 1))
    # longer conversion chains, equal means
    out["chains"] = {str(L): dict(one_sided=summary(*chain(L).lna(chain(L).one_sided())[:2])["ratio"]) for L in (1, 2, 3, 5, 8)}
    for nm, d in out.items():
        if nm == "chains":
            print(d); continue
        print(nm)
        for k in ("exact_lna", "exact_ssa", "mfk", "one_sided", "one_sided_switched", "per_species"):
            if k in d:
                q = d[k]; print(f"   {k:20s} mean {np.round(q['mean'],2)} var/mean {np.round(q['ratio'],3)} +-{np.round(q.get('ratio_se',[0]),3)} corr {np.round(q['corr'],3)}")
        print("    noise-matrix error", d["noise_error"])
    json.dump(out, open("../results/networks.json", "w"), indent=1)
