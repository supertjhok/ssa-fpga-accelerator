"""W3 check: the SBML Test Suite's stochastic cases through the model IR v2 on the C engine (rssa_cpu,
study/hybrid.c), on each case's whole published output grid in one ensemble per case.

The suite is not redistributed; point --suite at a checkout of github.com/sbmlteam/sbml-test-suite
(cases/stochastic). Criterion, per variable and grid time (the suite's): Z = sqrt(n)(mean - mu)/sd within
the case's meanRange (default (-3, 3)), Y = sqrt(n/2)(var/sd^2 - 1) within its sdRange (default (-5, 5)).
The suite's Y assumes a normal distribution (SE of a variance sqrt(2/n) var); near extinction (00003 at
T = 50: excess kurtosis ~ 20) it is far too small, and the stored E6b run failed there on the old path too.
So the decision uses Y4 = (var - sd^2) / sqrt((mu4 - mu2^2)/n), the fourth-moment SE, within the same
range; the suite's Y is reported beside it. With about 50 times x 2 statistics per variable, a few points
outside the range are expected by chance (0.3 % per point at |Z| > 3); a case FAILs if more points fall
outside than the binomial 99.9 % quantile of that expectation, or any point is beyond 1.5 x the range.

Cases 40-100 (SBML distrib: an event draws X from a distribution every time unit) report other outputs:
ln(X)-mean/sd (lognormal: an observable log(X) is added and scored like a species); X-mean alone (Cauchy):
a truncated Cauchy has a finite mean and variance, so Z uses the sample SD; an untruncated one has
neither, so the median (the location, the suite's "mean") is tested instead through the observable
1[X <= location] (mean 1/2), and the scale through 1[X <= location + scale] (mean 3/4).

    python study/w3_suite.py [--suite DIR] [--cases 1-100] [--n 10000] [--engine rssa_cpu]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import stats as sst

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from ssafpga import Model, engines as E  # noqa: E402

sys.path.insert(0, str(ROOT / "compiler"))
import ir as I  # noqa: E402

DEFAULT_SUITE = ROOT / "paper" / "external" / "sbml-test-suite" / "cases" / "stochastic"


def settings(case: Path) -> dict:
    d = {}
    for line in (case / f"{case.name}-settings.txt").read_text().splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            d[k.strip()] = v.strip()
    return d


def rng_of(s: str, default):
    s = s.strip().strip("()")
    return tuple(float(x) for x in s.split(",")) if s else default


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", default=str(DEFAULT_SUITE))
    ap.add_argument("--cases", default="1-100")
    ap.add_argument("--n", type=int, default=10000)
    ap.add_argument("--engine", default="rssa_cpu")
    ap.add_argument("--out", default=str(ROOT / "study" / "w3_suite.jsonl"))
    a = ap.parse_args()
    suite = Path(a.suite)
    lo, hi = (int(x) for x in a.cases.split("-"))
    eng = {e.name: e for e in (E.RssaCpu(), E.HybridCpu(), E.JumpCpu(), E.TauLeapCpu(), E.DmGpu(), E.IrRef())}[a.engine]
    recs, tally = [], dict(pass_=0, fail=0, unsupported=0)
    for k in range(lo, hi + 1):
        case = suite / f"{k:05d}"
        f = case / f"{case.name}-sbml-l3v1.xml"
        if not f.exists():
            continue
        st = settings(case)
        m = Model.load(f)
        rows = list(csv.DictReader((case / f"{case.name}-results.csv").open()))
        outputs = [o.strip() for o in st.get("output", "").split(",") if o.strip()]
        derived = {}                     # suite variable -> (observable id, expected mean, expected sd) or None
        for o in outputs:
            if o.startswith("ln(") and o.endswith(")-mean"):
                v = o[3:-6]
                if v in m.ir.species:
                    m.ir.observables.append(I.Observable(f"ln({v})", [["n", m.ir.species.index(v)], ["log"]]))
        if outputs and all(o.endswith("-mean") for o in outputs):
            for o in outputs:
                v = o[:-5]
                if v not in m.ir.species:
                    continue
                cau = [op for e in m.ir.events for a in e.assignments if a.target == "species"
                       and int(a.id) == m.ir.species.index(v) for op in a.code if op[0] == "draw" and op[1] == "cauchy"]
                if cau and cau[0][2] <= 2:                   # untruncated: no mean; median and quartile
                    i = m.ir.species.index(v)
                    asg = next(a for e in m.ir.events for a in e.assignments if a.target == "species"
                               and int(a.id) == i and any(op[0] == "draw" for op in a.code))
                    kd = next(q for q, op in enumerate(asg.code) if op[0] == "draw")
                    args = [op[1] for op in asg.code[kd - cau[0][2]:kd]]
                    loc, scale = (0.0, args[0]) if cau[0][2] == 1 else (args[0], args[1])
                    i = m.ir.species.index(v)
                    m.ir.observables.append(I.Observable(f"{v}<=median", [["n", i], ["c", loc], ["<="]]))
                    m.ir.observables.append(I.Observable(f"{v}<=quartile", [["n", i], ["c", loc + scale], ["<="]]))
                    derived[v] = [(f"{v}<=median", 0.5, 0.5), (f"{v}<=quartile", 0.75, (0.75 * 0.25) ** 0.5)]
                else:
                    derived[v] = None                          # mean only: Z with the sample SD
        grid = [float(r["time"]) for r in rows]
        times = [t for t in grid if t > 0] or grid
        p = E.Problem(m, times[-1], times=times)
        why = eng.capable(p) or eng.eligible(p)
        if why:
            tally["unsupported"] += 1
            recs.append(dict(case=case.name, supported=False, reason=why))
            print(f"{case.name}: not run ({why[:110]})", flush=True)
            continue
        vars_ = [v.strip() for v in st.get("variables", "").split(",") if v.strip()]
        vars_ = [f"ln({v})" if f"ln({v})" in [o.id for o in m.ir.observables] else v for v in vars_]
        conc = {v.strip() for v in st.get("concentration", "").split(",") if v.strip()}
        names = [v.removesuffix("()") for v in p.values]
        fixed = [v for v in vars_ if v not in names]       # boundary species: not simulated, constant
        for v in fixed:
            ms = {float(r[f"{v}-mean"]) for r in rows}
            if len(ms) > 1 or any(float(r[f"{v}-sd"]) for r in rows):
                raise RuntimeError(f"{case.name}: variable {v} is not simulated but varies in the results")
        vars_ = [v for v in vars_ if v in names]
        idx = [names.index(v) for v in vars_]
        zr, yr = rng_of(st.get("meanRange", ""), (-3.0, 3.0)), rng_of(st.get("sdRange", ""), (-5.0, 5.0))
        if hasattr(eng, "prepare"):
            eng.prepare(p, 20)
        t0 = time.perf_counter()
        mom = eng.run(p, a.n, 9000 + k, threads=20).mom
        wall = time.perf_counter() - t0
        K = len(names)
        Zs, Ys, Y4s = [], [], []
        for g, t in enumerate(times):
            row = rows[grid.index(t)]
            for v, i in zip(vars_, idx):
                if v in derived:
                    for oid, mu, sd in (derived[v] or []):
                        q = names.index(oid)
                        mean = mom.mean[g * K + q]
                        Zs.append(np.sqrt(mom.n) * (mean - mu) / sd)   # an indicator's variance follows its mean
                    if derived[v] is None:
                        mu = float(row[f"{v}-mean"])
                        Zs.append(np.sqrt(mom.n) * (mom.mean[g * K + i] - mu) / np.sqrt(mom.var[g * K + i]))
                    continue
                mean, var = mom.mean[g * K + i], mom.var[g * K + i]
                sev = np.sqrt(max(mom.mu4[g * K + i] - mom.mu2[g * K + i] ** 2, 0) / mom.n)
                if v in conc:                                    # constant compartments in these cases
                    sz = m.ir.compartment(m.ir.species_compartment[i]).size
                    mean, var, sev = mean / sz, var / sz ** 2, sev / sz ** 2
                mu, sd = float(row[f"{v}-mean"]), float(row[f"{v}-sd"])
                n = mom.n
                if sd > 0:
                    Zs.append(np.sqrt(n) * (mean - mu) / sd)
                    Ys.append(np.sqrt(n / 2) * (var / sd ** 2 - 1))
                    Y4s.append((var - sd ** 2) / sev if sev > 0 else (0.0 if abs(var - sd ** 2) < 1e-9 else np.inf))
                else:
                    Zs.append(0.0 if abs(mean - mu) < 1e-9 else np.inf)
                    Ys.append(0.0 if var < 1e-12 else np.inf)
                    Y4s.append(Ys[-1])
        Z, Ysuite, Y = np.array(Zs), np.array(Ys or [0.0]), np.array(Y4s or [0.0])
        outZ = int(((Z < zr[0]) | (Z > zr[1])).sum())
        outY = int(((Y < yr[0]) | (Y > yr[1])).sum())
        outYs = int(((Ysuite < yr[0]) | (Ysuite > yr[1])).sum())
        # expected by chance under normality: P(|Z| > 3) = 0.27 %, P(|Y| > 5) ~ 0 (allow the Z rate)
        pz = 2 * sst.norm.sf(zr[1])
        allow = int(sst.binom.ppf(0.999, len(Z) * 2, pz))
        far = bool(np.any(np.abs(Z) > 1.5 * zr[1]) or np.any(np.abs(Y) > 1.5 * yr[1]))
        ok = outZ + outY <= allow and not far
        tally["pass_" if ok else "fail"] += 1
        feats = sorted(m.features)
        recs.append(dict(case=case.name, supported=True, engine=a.engine, n=a.n, times=len(times), vars=vars_, fixed=fixed,
                         features=feats, max_abs_z=float(np.max(np.abs(Z))), max_abs_y4=float(np.max(np.abs(Y))),
                         max_abs_y_suite=float(np.max(np.abs(Ysuite))), out_z=outZ, out_y4=outY, out_y_suite=outYs,
                         allowed=allow, pass_=ok, wall_s=wall))
        print(f"{case.name}: {'PASS' if ok else 'FAIL'}  {len(times)} times x {len(vars_)} vars; max|Z| {np.max(np.abs(Z)):.2f} "
              f"max|Y4| {np.max(np.abs(Y)):.2f}; outside {outZ}+{outY} (allowed {allow}); suite Y: max {np.max(np.abs(Ysuite)):.2f}, "
              f"{outYs} outside; {', '.join(feats)}; {wall:.1f} s",
              flush=True)
    Path(a.out).write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    print(f"pass {tally['pass_']}, fail {tally['fail']}, not run {tally['unsupported']}")
    return 1 if tally["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
