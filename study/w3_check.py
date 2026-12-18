"""W3 check (docs/work_plan.md): the C engines (study/hybrid.c as rssa_cpu, exact, and hybrid_cpu) on every
model feature of the IR v2, against independent references: the chemical master equation solved on a
truncated state space (constant volume, no events), closed forms (linear networks stay Poisson: the mean
from an ODE), and the Python reference engine ir_ref (ssafpga/ir_engine.py) where neither exists.

    python study/w3_check.py [--n 20000] [--quick]

Criterion per value and grid time (DSMTS style): Z = (mean - mu) / SE in [-4, 4] (SE from both sides),
and for variances Y = (var - var_ref) / SE in [-5, 5], SE from the fourth moments (see score). Prints one line per case and writes
study/w3_check.jsonl.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "compiler"))

import ir as I  # noqa: E402
from ssafpga import Model, engines as E  # noqa: E402
from ssafpga.ir_engine import simulate  # noqa: E402
from ssafpga.moments import Moments  # noqa: E402

MA, P, R, C = I.MassAction, I.Program, I.Reaction, I.Compartment


def model(name, species, x0, rx, comps=None, **kw):
    comps = comps or [C("cell", 1.0)]
    m = I.ModelIR(name, species, x0, rx, [comps[0].id] * len(species), comps, **kw)
    return Model(None, ROOT / f"{name}.ir", m)


# ---- references ----------------------------------------------------------------------------------
def cme(m: I.ModelIR, times, cap):
    """mean and variance of every species at each time from the CME (constant volume, no events)."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.linalg import expm_multiply
    x0 = tuple(m.x0)
    idx, states, edges = {x0: 0}, [x0], []
    k = 0
    while k < len(states):
        x = states[k]
        for j, r in enumerate(m.reactions):
            a = m.propensity(j, x)
            if a <= 0:
                continue
            y = list(x)
            for i, d in r.net.items():
                y[i] += d
            y = tuple(y)
            if max(y) > cap or min(y) < 0:
                edges.append((k, -1, a))
                continue
            if y not in idx:
                idx[y] = len(states)
                states.append(y)
            edges.append((k, idx[y], a))
        k += 1
    S = len(states)
    out_rate = np.zeros(S)
    rows, cols, vals = [], [], []
    for i, j, a in edges:
        out_rate[i] += a
        if j >= 0:
            rows.append(j); cols.append(i); vals.append(a)
    rows += list(range(S)); cols += list(range(S)); vals += list(-out_rate)
    A = csr_matrix((vals, (rows, cols)), shape=(S, S))
    X = np.array(states, float)
    p0 = np.zeros(S); p0[0] = 1
    mus, vs = [], []
    for t in times:
        p = expm_multiply(A * t, p0) if t > 0 else p0
        p = p / p.sum()
        mu = p @ X
        mus.append(mu); vs.append(p @ X ** 2 - mu ** 2)
    return np.concatenate(mus), np.concatenate(vs)


def poisson_ode(rate_fn, x0, times, dt=1e-4):
    """mean of a linear birth-death x' = rate_fn(t, x) from x0; Poisson: var = mean (x0 = 0)."""
    x, t, out = float(x0), 0.0, []
    for T in times:
        while t < T - 1e-12:
            h = min(dt, T - t)
            k1 = rate_fn(t, x); k2 = rate_fn(t + h / 2, x + h / 2 * k1)
            k3 = rate_fn(t + h / 2, x + h / 2 * k2); k4 = rate_fn(t + h, x + h * k3)
            x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
        out.append(x)
    return np.array(out), np.array(out)


# ---- runs -----------------------------------------------------------------------------------------
def run_engine(eng, mdl, times, n, seed):
    p = E.Problem(mdl, times[-1], times=times)
    why = eng.capable(p) or eng.eligible(p)
    if why:
        raise RuntimeError(f"{eng.name} not capable: {why}")
    if hasattr(eng, "prepare"):
        eng.prepare(p, 20)                   # compile outside the timing (jump_cpu)
    t0 = time.perf_counter()
    ch = eng.run(p, n, seed, threads=20)
    return ch.mom, time.perf_counter() - t0, ch.info


def run_ref(mdl, times, n, seed):
    X, _ = simulate(mdl.ir.to_json(), list(times), n, seed)
    return Moments.from_samples(X)


def score(mom: Moments, mu, var, ref_mom: Moments | None = None):
    """max |Z| for means and max |Y| for variances, against exact values (ref_mom None) or another
    ensemble. Standard errors of a variance use the fourth moment, sqrt((mu4 - mu2^2) / n): the normal
    value sqrt(2/n) var is far too small for rare, heavy-tailed species (Vilar's genes: excess
    kurtosis in the hundreds)."""
    live = var > 1e-12
    n = mom.n
    sev2 = np.maximum(mom.mu4 - mom.mu2 ** 2, 0) / n
    if ref_mom is None:
        se2 = var / n
    else:
        se2 = mom.var / n + ref_mom.var / ref_mom.n
        sev2 = sev2 + np.maximum(ref_mom.mu4 - ref_mom.mu2 ** 2, 0) / ref_mom.n
    with np.errstate(divide="ignore", invalid="ignore"):
        Z = np.where(live & (se2 > 0), (mom.mean - mu) / np.sqrt(se2), 0.0)
        Y = np.where(live & (sev2 > 0), (mom.var - var) / np.sqrt(sev2), 0.0)
    return float(np.max(np.abs(Z))), float(np.max(np.abs(Y)))


def cases():
    """(name, model, grid, reference kind, reference args)"""
    out = []
    bd = lambda k=20.0, g=0.5: [R("prod", {0: 1}, MA(k, {}), "cell"), R("deg", {0: -1}, MA(g, {0: 1}), "cell")]
    # 1. growth: Poisson, mean from the ODE with V(t) = e^(0.2 t)
    m = Model(None, ROOT / "bd.ir", I.with_growth(model("bd", ["X"], [0], bd()).ir, 0.2, None))
    out.append(("growth (exponential), Poisson", m, [1.0, 2.0, 3.0], "ode",
                lambda t, x: 20 * math.exp(0.2 * t) - 0.5 * x))
    # 2. growth + division: Poisson after binomial thinning
    m = Model(None, ROOT / "bd.ir", I.with_growth(model("bd", ["X"], [0], bd()).ir, 0.5, 2.0))
    td = math.log(2) / 0.5

    def div_ode(times):
        x, t, birth, res = 0.0, 0.0, 0.0, []
        for T in times:
            while t < T - 1e-12:
                h = min(1e-4, T - t, birth + td - t)
                x += (20 * math.exp(0.5 * (t - birth)) - 0.5 * x) * h; t += h
                if t >= birth + td - 1e-12:
                    x, birth = x / 2, t
            res.append(x)
        return np.array(res)
    out.append(("growth + division (binomial), Poisson", m, [1.0, 2.0, 3.0, 4.0], "exact",
                (lambda g: (div_ode(g), div_ode(g)))))
    # 3. linear volume law: production k V, V = 1 + 0.5 t
    m0 = model("bdl", ["X"], [0], [R("prod", {0: 1}, MA(20.0, {}, {"V:cell": 1.0}), "cell"),
                                    R("deg", {0: -1}, MA(0.5, {0: 1}), "cell")],
               [C("cell", 1.0, I.VolumeLaw("linear", 0.5))])
    out.append(("linear volume law, Poisson", m0, [1.0, 2.0, 4.0], "ode", lambda t, x: 20 * (1 + 0.5 * t) - 0.5 * x))
    # 4. rational law (Hill repression, n = 2): CME
    hill = [["c", 30.0], ["c", 1.0], ["n", 0], ["c", 10.0], ["/"], ["c", 2.0], ["^"], ["+"], ["/"]]
    m = model("hill", ["X"], [0], [R("prod", {0: 1}, P("rational", hill), "cell"), R("deg", {0: -1}, MA(1.0, {0: 1}), "cell")])
    out.append(("rational law (Hill repression), CME", m, [0.5, 2.0, 6.0], "cme", 200))
    # 5. Michaelis-Menten degradation with constant production: CME
    mm = [["c", 10.0], ["n", 0], ["*"], ["c", 5.0], ["n", 0], ["+"], ["/"]]
    m = model("mm", ["X"], [0], [R("prod", {0: 1}, MA(8.0, {}), "cell"), R("deg", {0: -1}, P("rational", mm), "cell")])
    out.append(("Michaelis-Menten degradation, CME", m, [1.0, 5.0, 10.0], "cme", 400))
    # 6. order 3: 3A <-> B, CME
    m = model("tri", ["A", "B"], [30, 0], [R("f", {0: -3, 1: 1}, MA(2e-3, {0: 3}), "cell"),
                                            R("b", {0: 3, 1: -1}, MA(0.5, {1: 1}), "cell")])
    out.append(("mass action of order 3, CME", m, [0.5, 2.0, 5.0], "cme", 40))
    # 7. continuous forcing k (1 + 0.8 sin t): Poisson
    forc = [["c", 20.0], ["c", 1.0], ["c", 0.8], ["t"], ["sin"], ["*"], ["+"], ["*"]]
    m = model("forced", ["X"], [0], [R("prod", {0: 1}, P("time", forc), "cell"), R("deg", {0: -1}, MA(0.5, {0: 1}), "cell")])
    out.append(("time-dependent law (sinusoidal forcing), Poisson", m, [2.0, 4.0, 6.0, 8.0], "ode",
                lambda t, x: 20 * (1 + 0.8 * math.sin(t)) - 0.5 * x))
    # 8. time event: k doubles at t = 2 (parameter scale), Poisson
    m0 = model("dose", ["X"], [0], [R("prod", {0: 1}, MA(20.0, {}, {"P:kp": 1.0}), "cell"),
                                     R("deg", {0: -1}, MA(0.5, {0: 1}), "cell")],
               parameters={"kp": 1.0},
               events=[I.Event("e", {"time": 2.0}, [I.Assignment("parameter", "kp", [["c", 2.0]])])])
    out.append(("time event on a parameter, Poisson", m0, [1.0, 2.0, 3.0, 6.0], "ode",
                lambda t, x: 20 * (2.0 if t >= 2 else 1.0) - 0.5 * x))
    # 9. time event on a species (dose of 50 at t = 3), linear: mean from the ODE, not Poisson -> ir_ref
    m0 = model("bolus", ["X"], [0], bd(), events=[I.Event("e", {"time": 3.0},
                                                          [I.Assignment("species", "0", [["n", 0], ["c", 50.0], ["+"]])])])
    out.append(("time event on a species (bolus)", m0, [2.0, 3.0, 4.0, 8.0], "ir_ref", None))
    # 10. state event: when X >= 30 remove 20 (a threshold controller)
    m0 = model("thresh", ["X"], [0], bd(), events=[I.Event("e", {"state": [["n", 0], ["c", 30.0], [">="]]},
                                                           [I.Assignment("species", "0", [["n", 0], ["c", 20.0], ["-"]])],
                                                           initial_value=False)])
    out.append(("state event (threshold)", m0, [1.0, 3.0, 6.0], "ir_ref", None))
    # 11. rational law that reads a growing volume (concentration-based Hill), with division
    hv = [["c", 30.0], ["V", "cell"], ["*"], ["c", 1.0], ["n", 0], ["c", 10.0], ["V", "cell"], ["*"], ["/"], ["c", 2.0],
          ["^"], ["+"], ["/"]]
    m0 = model("hillgrow", ["X"], [0], [R("prod", {0: 1}, P("rational", hv), "cell"), R("deg", {0: -1}, MA(1.0, {0: 1}), "cell")],
               [C("cell", 1.0, I.VolumeLaw("exponential", 0.3), I.Division(2.0, 1.0))])
    out.append(("rational law reading a growing volume, division", m0, [1.0, 2.5, 5.0], "ir_ref", None))
    # 12. Vilar with growth, division, the genes kept (replicated)
    v = Model.load(ROOT / "stage0" / "models" / "vilar_oscillator.net")
    genes = [s for s in v.ir.species if s.startswith(("DA", "DR"))]
    m = Model(None, v.path, I.with_growth(v.ir, 0.03, 2.0, keep=genes))
    out.append(("Vilar oscillator, growth + division, genes kept", m, [5.0, 15.0, 30.0], "ir_ref", None))
    # 14. large counts (the hybrid's CLE part runs): Hill production in a growing, dividing cell,
    # against exact rssa_cpu
    hb = [["c", 4000.0], ["V", "cell"], ["*"], ["c", 1.0], ["n", 0], ["c", 3000.0], ["V", "cell"], ["*"], ["/"],
          ["c", 2.0], ["^"], ["+"], ["/"]]
    m0 = model("hillbig", ["X", "Y"], [2000, 0],
               [R("prod", {0: 1}, P("rational", hb), "cell"), R("deg", {0: -1}, MA(1.0, {0: 1}), "cell"),
                R("conv", {0: -1, 1: 1}, MA(0.05, {0: 1}), "cell"), R("ydeg", {1: -1}, MA(0.1, {1: 1}), "cell")],
               [C("cell", 1.0, I.VolumeLaw("exponential", 0.1), I.Division(2.0, 1.0))])
    out.append(("large counts: Hill, growth + division (hybrid's CLE part)", m0, [2.0, 6.0, 10.0], "rssa_cpu", None))
    # 13. observable (total of two species) on the grid: dimerisation, CME
    m0 = model("dim", ["A", "B"], [40, 0], [R("f", {0: -2, 1: 1}, MA(0.02, {0: 2}), "cell"),
                                             R("b", {0: 2, 1: -1}, MA(1.0, {1: 1}), "cell")],
               observables=[I.Observable("total", [["n", 0], ["c", 2.0], ["n", 1], ["*"], ["+"]])])
    out.append(("observable on a grid (dimerisation), ir_ref", m0, [0.2, 1.0, 3.0], "ir_ref", None))
    return out


# approximate engines' known failures: (engine, case) -> what was measured (docs/work_plan.md W3 log)
KNOWN = {("tauleap_cpu", "large counts: Hill, growth + division (hybrid's CLE part)"):
         "explicit leaps lag a target that grows with the volume: mean bias ~0.7 SD of X at eps 0.03 (0.25 at 0.01)"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--n-ref", type=int, default=20000)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--engines", default="rssa_cpu")
    ap.add_argument("--only", default="", help="run only cases whose name contains this")
    ap.add_argument("--out", default=str(ROOT / "study" / "w3_check.jsonl"))
    ap.add_argument("--ref", default="", help="an engine as every case's reference (two-sample test), "
                    "e.g. rssa_cpu: hybrid.c's exact mode")
    a = ap.parse_args()
    n = 4000 if a.quick else a.n
    # the hybrid is approximate: its CLE steps are refined (EPSC 0.001, STAB 0.002) so the check tests that it
    # runs every feature consistently; at its default steps (0.005, 0.01) the large-count case with growth has
    # a mean bias of about 0.06-0.07 SD (Euler-Maruyama; 0.01-0.04 at constant volume), shrinking with the step
    hyb = E.HybridCpu()
    hyb.epsc, hyb.stab = 0.001, 0.002
    engs = {e.name: e for e in (E.RssaCpu(), hyb, E.JumpCpu(), E.TauLeapCpu(), E.DmGpu(), E.LaneC(), E.Board())}
    recs, bad = [], 0
    ref_pool = E.IrRef()
    for name, mdl, times, kind, arg in cases():
        if a.only and a.only not in name:
            continue
        G, K = len(times), len(mdl.ir.species) + len(mdl.ir.observables)
        pp = E.Problem(mdl, times[-1], times=times)
        whys = {en: engs[en].capable(pp) or engs[en].eligible(pp) for en in a.engines.split(",")}
        if all(whys.values()):                      # no engine runs it: no reference either
            for en, why in whys.items():
                print(f"SKIP  {en:11s} {name:52s} ({why})", flush=True)
                recs.append(dict(case=name, engine=en, skipped=why))
            continue
        ref_mom = None
        if a.ref:
            why = engs[a.ref].capable(pp) or engs[a.ref].eligible(pp)
            if why:
                for en in a.engines.split(","):
                    print(f"SKIP  {en:11s} {name:52s} (reference {a.ref}: {why})", flush=True)
                    recs.append(dict(case=name, engine=en, skipped=f"reference {a.ref}: {why}"))
                continue
            kind = a.ref
            ref_mom, _, _ = run_engine(engs[a.ref], mdl, times, a.n_ref if not a.quick else 4000, 777)
            mu, var = ref_mom.mean, ref_mom.var
        elif kind == "cme":
            mu, var = cme(mdl.ir, times, arg)
        elif kind == "ode":
            mu, var = poisson_ode(arg, 0, times)
        elif kind == "exact":
            mu, var = arg(times)
        elif kind == "rssa_cpu":
            ref_mom, _, _ = run_engine(engs["rssa_cpu"], mdl, times, n, 777)
            mu, var = ref_mom.mean, ref_mom.var
        else:
            p = E.Problem(mdl, times[-1], times=times)
            ref_pool.prepare(p, 20)
            ref_mom = ref_pool.run(p, a.n_ref if not a.quick else 4000, 991).mom
            mu, var = ref_mom.mean, ref_mom.var
        for en in a.engines.split(","):
            pp = E.Problem(mdl, times[-1], times=times)
            why = engs[en].capable(pp) or engs[en].eligible(pp)
            if why:
                print(f"SKIP  {en:11s} {name:52s} ({why})", flush=True)
                recs.append(dict(case=name, engine=en, skipped=why))
                continue
            mom, wall, info = run_engine(engs[en], mdl, times, n, 4242)
            zmax, ymax = score(mom, mu, var, ref_mom=ref_mom)
            bias = float(np.max(np.abs(mom.mean - np.asarray(mu)) / np.sqrt(np.maximum(np.asarray(var), 1e-300))))
            ok = zmax <= 4 and ymax <= 5
            known = KNOWN.get((en, name)) if not ok else None
            bad += not ok and known is None
            tag = "PASS" if ok else "KNOWN" if known else "FAIL"
            print(f"{tag:5s} {en:11s} {name:52s} max|Z| {zmax:5.2f}  max|Y| {ymax:5.2f}  |bias|/SD {bias:.3f}  "
                  f"(ref {kind}, {G} times x {K} values, {wall:.2f} s)" + (f"  [{known}]" if known else ""), flush=True)
            recs.append(dict(case=name, engine=en, ref=kind, n=n, times=times, zmax=zmax, ymax=ymax, bias_sd=bias,
                             pass_=ok, known=known, wall_s=wall))
    if not a.only:
        Path(a.out).write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    nk = sum(1 for r in recs if r.get("known"))
    ran = [r for r in recs if "skipped" not in r]
    print(f"{sum(r['pass_'] for r in ran)}/{len(ran)} pass, {nk} known (approximate engines), {bad} fail, "
          f"{len(recs) - len(ran)} skipped (engine not capable)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
