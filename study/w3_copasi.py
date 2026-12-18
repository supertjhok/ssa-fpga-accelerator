"""W3 check against COPASI (python-copasi / basico): the same SBML files through COPASI's stochastic
simulators and through our importer + rssa_cpu (and optionally jump_cpu), compared on whole time
courses: two-sample Z of the means, and of the variances with fourth-moment standard errors.

Cases:
- SBML Test Suite stochastic cases with W3 features: time events (28, 29, 32), a state event (33),
  negative-terms rate laws (34-36), mass-action baselines (1, 23); COPASI's direct method;
- distrib draws with a clock parameter (40 normal, 43 exponential, 45 gamma, 47 Poisson, 53 Bernoulli,
  57 binomial, 58 truncated binomial, 69 truncated normal): COPASI's direct method does not advance a
  rate rule (the clock stays at 0, the event never fires: X = 0 throughout), so these use COPASI's
  hybrid RK-45 method with every reaction stochastic; its quantity unit is mol there (substance units
  undeclared), so its particle numbers are divided by N_A (our importer reads undeclared units as items);
- four generated models with what the suite lacks: exponential growth (dV/dt = g V, production k V),
  linear growth, a Hill law that reads the growing volume, and sinusoidal forcing (a law that reads
  time); written here with libsbml, COPASI's hybrid RK-45 method (it integrates the volume and the
  propensities between reactions). Three have closed forms (Poisson), which also check COPASI.
Every case with a known answer (the suite's reference results, or a closed form) is also scored COPASI vs
reference and engine vs reference; where COPASI departs from the reference and the engine does not, the
engine passes on the reference and the line says so (findings: docs/work_plan.md, W3 log). Where the direct
method disagrees, the model is also imported with COPASI's law reading (convention="copasi") and compared
again: like for like, the engines must then agree with COPASI.
Division is not compared: in SBML it is a deterministic halving, which our importer replaces by
binomial partitioning on purpose (study/w3_check.py checks division against partition theory).

The suite is not redistributed: --suite points at a checkout (default paper/external/...).

    python study/w3_copasi.py [--n-copasi 4000] [--n 20000] [--engines rssa_cpu,jump_cpu] [--only 40]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from scipy import stats as sst

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
DEFAULT_SUITE = ROOT / "paper" / "external" / "sbml-test-suite" / "cases" / "stochastic"
GEN = ROOT / "study" / "w3_copasi_models"
N_A = 6.02214076e23

SUITE_DIRECT = [1, 23, 28, 29, 30, 32, 33, 34, 35, 36]
SUITE_HYBRID = [40, 43, 45, 47, 53, 57, 58, 69]


# ---- generated models ---------------------------------------------------------------------------
def write_models() -> dict[str, tuple[Path, float, object]]:
    """name -> (SBML file, T, closed-form mean/var function of t or None)."""
    import libsbml
    GEN.mkdir(exist_ok=True)
    out = {}

    def build(name, size, vrule, laws, T, ref):
        doc = libsbml.SBMLDocument(3, 1)
        m = doc.createModel()
        m.setId(name)
        m.setSubstanceUnits("item")
        m.setTimeUnits("second")
        m.setVolumeUnits("litre")
        c = m.createCompartment()
        c.setId("cell"); c.setSize(size); c.setConstant(vrule is None); c.setSpatialDimensions(3)
        s = m.createSpecies()
        s.setId("X"); s.setCompartment("cell"); s.setInitialAmount(0); s.setHasOnlySubstanceUnits(True)
        s.setBoundaryCondition(False); s.setConstant(False)
        if vrule is not None:
            r = m.createRateRule()
            r.setVariable("cell"); r.setMath(libsbml.parseL3Formula(vrule))
        for rid, formula, prod in laws:
            rx = m.createReaction()
            rx.setId(rid); rx.setReversible(False); rx.setFast(False)
            sr = rx.createProduct() if prod else rx.createReactant()
            sr.setSpecies("X"); sr.setStoichiometry(1); sr.setConstant(True)
            kl = rx.createKineticLaw()
            kl.setMath(libsbml.parseL3Formula(formula))
        f = GEN / f"{name}.xml"
        libsbml.writeSBMLToFile(doc, str(f))
        out[name] = (f, T, ref)

    def poisson(rate_int):
        """X(0) = 0, production lambda(t), degradation d X: X(t) ~ Poisson(m(t)), m' = lambda - d m."""
        return rate_int

    build("growth_exp", 1.0, "0.2 * cell", [("prod", "20 * cell", True), ("deg", "0.5 * X", False)], 4.0,
          ("ode", lambda t: 20 * math.exp(0.2 * t), 0.5))
    build("growth_lin", 1.0, "0.3", [("prod", "20 * cell", True), ("deg", "0.5 * X", False)], 4.0,
          ("ode", lambda t: 20 * (1 + 0.3 * t), 0.5))
    build("hill_growing_volume", 1.0, "0.15 * cell",
          [("prod", "30 * cell / (1 + (X / (10 * cell))^2)", True), ("deg", "0.3 * X", False)], 6.0, None)
    build("sin_forcing", 1.0, None, [("prod", "20 * (1 + 0.8 * sin(time))", True), ("deg", "0.5 * X", False)], 8.0,
          ("ode", lambda t: 20 * (1 + 0.8 * math.sin(t)), 0.5))
    return out


def poisson_mean(lam, d, times):
    """m' = lam(t) - d m, m(0) = 0, integrated finely (RK4)."""
    out, m, t, h = [], 0.0, 0.0, 1e-3
    for T in times:
        while t < T - 1e-12:
            s = min(h, T - t)
            k1 = lam(t) - d * m
            k2 = lam(t + s / 2) - d * (m + s / 2 * k1)
            k3 = lam(t + s / 2) - d * (m + s / 2 * k2)
            k4 = lam(t + s) - d * (m + s * k3)
            m += s / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t += s
        out.append(m)
    return np.array(out)


# ---- COPASI ensembles (worker processes) -------------------------------------------------------
def _copasi_chunk(args):
    path, T, intervals, method, seeds, ids, scale = args
    import basico
    dm = basico.load_model(str(path))
    if dm is None:
        return None
    out = np.empty((len(seeds), intervals + 1, len(ids)))
    for q, s in enumerate(seeds):
        df = basico.run_time_course(duration=T, intervals=intervals, method=method, use_numbers=True,
                                    use_seed=True, seed=int(s), model=dm, use_sbml_id=True)
        out[q] = df[ids].values[: intervals + 1] * scale
    basico.remove_datamodel(dm)
    return out


def copasi_ensemble(path, T, intervals, method, ids, n, scale, procs=20):
    seeds = np.arange(1, n + 1)
    chunks = [(path, T, intervals, method, seeds[i::procs], ids, scale) for i in range(procs)]
    with mp.get_context("spawn").Pool(procs) as pool:
        parts = pool.map(_copasi_chunk, chunks)
    if any(q is None for q in parts):
        return None
    return np.concatenate(parts)                                    # n x (intervals + 1) x vars


def quantity_scale(path) -> float:
    import basico
    dm = basico.load_model(str(path))
    if dm is None:
        return 1.0
    u = basico.get_model_units(model=dm)["quantity_unit"]
    basico.remove_datamodel(dm)
    return 1.0 / N_A if u in ("mol", "mole") else 1.0


# ---- comparison ----------------------------------------------------------------------------------
def compare(c_samples, mom, idx, K, G):
    """two-sample Z of means and of variances, per grid time and variable (grid times > 0)"""
    n1 = c_samples.shape[0]
    Zm, Zv = [], []
    for g in range(G):
        for v, i in enumerate(idx):
            x = c_samples[:, g + 1, v]
            m1, v1 = x.mean(), x.var(ddof=1)
            mu4 = np.mean((x - m1) ** 4)
            s1 = math.sqrt(max(mu4 - v1 ** 2, 0) / n1)
            m2, v2 = mom.mean[g * K + i], mom.var[g * K + i]
            s2 = math.sqrt(max(mom.mu4[g * K + i] - mom.mu2[g * K + i] ** 2, 0) / mom.n)
            se_m = math.sqrt(v1 / n1 + v2 / mom.n)
            Zm.append((m1 - m2) / se_m if se_m > 0 else (0.0 if abs(m1 - m2) < 1e-9 else math.inf))
            se_v = math.hypot(s1, s2)
            Zv.append((v1 - v2) / se_v if se_v > 0 else (0.0 if abs(v1 - v2) < 1e-9 else math.inf))
    return np.array(Zm), np.array(Zv)


# approximate engines' measured method bias (docs/work_plan.md, W3 log)
KNOWN = {("tauleap_cpu", "00023"): "leap bias at 1e4 molecules: +0.93 SD at eps 0.03, +0.04 at 0.003"}


def ok_direct(Zm, Zv, allow):
    outside = int((np.abs(Zm) > 3).sum() + (np.abs(Zv) > 3).sum())
    return outside <= allow and np.max(np.abs(Zm)) < 4.5 and np.max(np.abs(Zv)) < 4.5


def vs_ref(mean, var, mu4, n, ref, vars_):
    """max |Z| of means and of variances against a reference (mean, var per grid time); arrays G x V"""
    zm, zv = [], []
    for v, name in enumerate(vars_):
        mu, vr = ref[1][name]
        se = np.sqrt(np.maximum(vr, 1e-300) / n)
        zm.append(np.where(vr > 0, (mean[:, v] - mu) / se, np.where(np.abs(mean[:, v] - mu) < 1e-9, 0.0, np.inf)))
        sv = np.sqrt(np.maximum(mu4[:, v] - var[:, v] ** 2, 0) / n)
        zv.append(np.where(sv > 0, (var[:, v] - vr) / np.where(sv > 0, sv, 1),
                           np.where(np.abs(var[:, v] - vr) < 1e-9 * np.maximum(vr, 1), 0.0, np.inf)))
    return float(np.max(np.abs(zm))), float(np.max(np.abs(zv)))


def main() -> int:
    from ssafpga import Model, engines as E
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", default=str(DEFAULT_SUITE))
    ap.add_argument("--n-copasi", type=int, default=4000)
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--engines", default="rssa_cpu")
    ap.add_argument("--only", default="")
    ap.add_argument("--out", default=str(ROOT / "study" / "w3_copasi.jsonl"))
    a = ap.parse_args()
    suite = Path(a.suite)
    engs = {e.name: e for e in (E.RssaCpu(), E.JumpCpu(), E.TauLeapCpu(), E.HybridCpu(), E.DmGpu())}
    cases = []
    for k in SUITE_DIRECT + SUITE_HYBRID:
        d = suite / f"{k:05d}"
        st = {}
        for line in (d / f"{d.name}-settings.txt").read_text().splitlines():
            if ":" in line:
                key, v = line.split(":", 1)
                st[key.strip()] = v.strip()
        vars_ = [v.strip() for v in st["variables"].split(",") if v.strip()]
        T, steps = float(st["duration"]), int(st["steps"])
        rows = list(csv.DictReader(open(d / f"{d.name}-results.csv")))[1:]    # times > 0
        sref = ("suite", {v: (np.array([float(r[f"{v}-mean"]) for r in rows]),
                              np.array([float(r[f"{v}-sd"]) ** 2 for r in rows])) for v in vars_})
        cases.append((d.name, d / f"{d.name}-sbml-l3v1.xml", T, steps, vars_,
                      "directMethod" if k in SUITE_DIRECT else "hybridODE45", sref))
    for name, (f, T, ref) in write_models().items():
        if ref is not None:                                           # Poisson: variance = mean
            _, lam, d = ref
            mu = poisson_mean(lam, d, [T * (q + 1) / 8 for q in range(8)])
            ref = ("closed form", {"X": (mu, mu)})
        cases.append((name, f, T, 8, ["X"], "hybridODE45", ref))
    recs, bad = [], 0
    for name, path, T, steps, vars_, method, ref in cases:
        if a.only and a.only not in name:
            continue
        m = Model.load(path)
        times = [T * (q + 1) / steps for q in range(steps)]
        p = E.Problem(m, T, times=times)
        names = list(p.values)
        vars_ = [v for v in vars_ if v in names]                    # boundary species are not simulated
        idx = [names.index(v) for v in vars_]
        K, G = len(names), len(times)
        t0 = time.perf_counter()
        cs = copasi_ensemble(path, T, steps, method, vars_, a.n_copasi, quantity_scale(path))
        tc = time.perf_counter() - t0
        line = [f"{name:20s} {method:12s} COPASI n={a.n_copasi} ({tc:.0f} s)"]
        if cs is None:
            print(f"{name:20s} COPASI refuses the model (basico.load_model returns None): not compared", flush=True)
            recs.append(dict(case=name, method=method, engine=None, copasi_loads=False))
            continue
        cz = None
        if ref is not None:                                           # COPASI against the reference
            x = cs[:, 1:, :]
            cm, cv = x.mean(0), x.var(0, ddof=1)
            cz = vs_ref(cm, cv, np.mean((x - cm) ** 4, axis=0), a.n_copasi, ref, vars_)
            line.append(f"COPASI vs {ref[0]} max|Z| mean {cz[0]:.2f} var {cz[1]:.2f}")
        for en in a.engines.split(","):
            e = engs[en]
            why = e.capable(p) or e.eligible(p)
            if why:
                line.append(f"{en}: not run ({why})")
                continue
            if hasattr(e, "prepare"):
                e.prepare(p, 20)
            mom = e.run(p, a.n, 4242, threads=20).mom
            Zm, Zv = compare(cs, mom, idx, K, G)
            allow = int(sst.binom.ppf(0.999, len(Zm) * 2, 2 * sst.norm.sf(3)))
            outside = int((np.abs(Zm) > 3).sum() + (np.abs(Zv) > 3).sum())
            ok = ok_direct(Zm, Zv, allow)
            verdict = "PASS" if ok else "FAIL"
            ze = None
            if ref is not None:                       # our engine against the same reference
                sel = lambda arr: np.array([[arr[g * K + i] for i in idx] for g in range(G)])
                ze = vs_ref(sel(mom.mean), sel(mom.var), sel(mom.mu4), mom.n, ref, vars_)
                if not ok and max(cz) >= 4.5 and max(ze) < 4.5:
                    ok, verdict = True, (f"PASS on the {ref[0]} (|Z| mean {ze[0]:.2f} var {ze[1]:.2f}; "
                                         f"COPASI is off it)")
            zc_read = None
            known = KNOWN.get((en, name)) if not ok else None
            if known:
                verdict = f"KNOWN ({known})"
            elif method == "directMethod" and not ok_direct(Zm, Zv, allow):
                # COPASI's direct method reads count-form laws its own way (compiler/README.md, copasi_check
                # convention): import with that reading and compare like for like
                pc = E.Problem(Model.load(path, convention="copasi"), T, times=times)
                if hasattr(e, "prepare"):
                    e.prepare(pc, 20)
                mc = e.run(pc, a.n, 4243, threads=20).mom
                Zm2, Zv2 = compare(cs, mc, idx, K, G)
                zc_read = (float(np.max(np.abs(Zm2))), float(np.max(np.abs(Zv2))))
                verdict += (f"; with COPASI's law reading {'PASS' if ok_direct(Zm2, Zv2, allow) else 'FAIL'} "
                            f"(max|Z| mean {zc_read[0]:.2f} var {zc_read[1]:.2f})")
            bad += not ok and not known
            line.append(f"{en}: {verdict} max|Z| mean {np.max(np.abs(Zm)):.2f} var "
                        f"{np.max(np.abs(Zv)):.2f}, outside {outside} (allowed {allow})")
            recs.append(dict(case=name, method=method, engine=en, n_copasi=a.n_copasi, n=a.n, times=G,
                             vars=vars_, max_z_mean=float(np.max(np.abs(Zm))), max_z_var=float(np.max(np.abs(Zv))),
                             outside=outside, allowed=allow, pass_=bool(ok), verdict=verdict, engine_vs_closed_form=ze,
                             reference=(ref[0] if ref else None), copasi_vs_ref=cz, engine_with_copasi_reading=zc_read, known=known))
        print("; ".join(line), flush=True)
    if not a.only:
        Path(a.out).write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    ran = [r for r in recs if r.get("engine")]
    print(f"{sum(r['pass_'] for r in ran)}/{len(ran)} pass, {sum(1 for r in ran if r['known'])} known, {bad} fail; "
          f"{len(recs) - len(ran)} models COPASI refuses")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
