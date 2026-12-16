#!/usr/bin/env python3
"""Checks of the SBML importer against COPASI (python-copasi / basico), the independent tool the
importer promises to agree with (docs/model_interface.md §1, principle 4).

  convention  How COPASI's stochastic direct method reads a law: for 2A -> 0 with A(0) = 10 the
              readings k*A^2 and k*A*(A-1) give clearly different means, both known exactly from
              the master equation (finite state space). Run for laws written k*A^2 (amounts),
              k*A*(A-1)/2 (DSMTS style) and k*[A]^2*V (concentrations, moles).
  reexport    Every benchmark .net -> SBML (our writer) -> COPASI -> SBML written by COPASI
              (its own function definitions, units, structure) -> our importer: the tables
              must equal the .net tables.
  stats       Ensembles from COPASI's direct method vs the stage-1 C lane on the same SBML file:
              means and variances of every species at T, two-sample z-scores.

Usage: python compiler/copasi_check.py convention|reexport|stats [...]
"""
from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "compiler"), str(ROOT / "stage1"), str(ROOT / "stage0")]
import basico  # noqa: E402
import bngnet  # noqa: E402
from sbml_export import export  # noqa: E402
from sbml_import import import_sbml  # noqa: E402

N_A = 6.02214076e23
TMP = Path(tempfile.gettempdir()) / "ssa_copasi_check"
TMP.mkdir(exist_ok=True)


# ---- COPASI ensembles -------------------------------------------------------------------------
def copasi_ensemble(sbml: Path, T: float, n: int, seed0: int = 1, method: str = "directMethod") -> tuple[list[str], np.ndarray]:
    """n trajectories of COPASI's stochastic method; particle numbers of every species at T."""
    dm = basico.load_model(str(sbml))
    sp_df = basico.get_species(model=dm)
    names = list(sp_df.index)
    ids = list(sp_df["sbml_id"]) if "sbml_id" in sp_df else names
    out = np.empty((n, len(names)))
    for i in range(n):
        df = basico.run_time_course(duration=T, intervals=1, method=method, use_numbers=True,
                                    use_seed=True, seed=seed0 + i, model=dm, use_sbml_id=True)
        out[i] = [df[s].iloc[-1] if s in df else np.nan for s in ids]   # fixed species: not output
    basico.remove_datamodel(dm)
    return ids, out


# ---- 1. convention ----------------------------------------------------------------------------
def cme_mean_dimer_decay(f, k: float, A0: int, T: float) -> float:
    """E[A(T)] for 2A -> 0 with propensity k*f(A): exact, by matrix exponential."""
    from scipy.linalg import expm
    states = list(range(A0, -1, -2))
    idx = {a: i for i, a in enumerate(states)}
    Q = np.zeros((len(states), len(states)))
    for a in states:
        r = k * f(a) if a >= 2 else 0.0
        if r:
            Q[idx[a], idx[a]] -= r
            Q[idx[a], idx[a - 2]] += r
    p = np.zeros(len(states)); p[0] = 1.0
    p = p @ expm(Q * T)
    return float(sum(pi * a for pi, a in zip(p, states)))


def sbml_dimer_decay(law: str, conc: bool, k: float, A0: int, V: float = 1e-15) -> str:
    import libsbml
    mathml = libsbml.writeMathMLToString(libsbml.parseL3Formula(law))
    mathml = mathml[mathml.index("<math"):]
    sub = "mole" if conc else "item"
    init = f'initialConcentration="{A0 / (N_A * V)!r}"' if conc else f'initialAmount="{A0}"'
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
 <model id="dimer_decay" substanceUnits="{sub}" timeUnits="second" extentUnits="{sub}" volumeUnits="litre">
  <listOfCompartments><compartment id="c" size="{V if conc else 1.0!r}" constant="true" spatialDimensions="3"/></listOfCompartments>
  <listOfSpecies><species id="A" compartment="c" {init} hasOnlySubstanceUnits="{str(not conc).lower()}" boundaryCondition="false" constant="false"/></listOfSpecies>
  <listOfParameters><parameter id="k" value="{k!r}" constant="true"/></listOfParameters>
  <listOfReactions><reaction id="R" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
   <kineticLaw>{mathml}</kineticLaw></reaction></listOfReactions>
 </model>
</sbml>"""


def convention(n: int) -> None:
    A0, T, kk = 10, 0.5, 0.1
    lit = cme_mean_dimer_decay(lambda a: a * a, kk, A0, T)
    ma = cme_mean_dimer_decay(lambda a: a * (a - 1), kk, A0, T)
    print(f"2A -> 0, A(0) = {A0}, T = {T}, propensity scale k = {kk}: exact E[A(T)] = {lit:.4f} if the law "
          f"is read k*A^2, {ma:.4f} if read k*A(A-1)")
    V = 1e-15
    cases = [("k*A^2, amounts (items)", "k * A^2", False, kk),
             ("k*A*(A-1), amounts (items)", "k * A * (A - 1)", False, kk),
             ("k*[A]^2*V, concentrations (mol, V = 1 fl)", "k * A^2 * c", True, kk * N_A * V)]
    for label, law, conc, k in cases:
        f = TMP / "dimer_decay.xml"
        f.write_text(sbml_dimer_decay(law, conc, k, A0, V))
        _, x = copasi_ensemble(f, T, n)
        m, se = x[:, 0].mean(), x[:, 0].std(ddof=1) / math.sqrt(n)
        im = import_sbml(f)
        ours = "; ".join(f"{c.source}: c={c.c:.6g} pattern {c.reactants}" for c in im.channels)
        print(f"  {label:<44} COPASI mean {m:.4f} +- {se:.4f}  (z vs k*A^2: {(m - lit) / se:+.1f}, "
              f"vs k*A(A-1): {(m - ma) / se:+.1f})   ours: {ours}")


# ---- 2. COPASI re-export ------------------------------------------------------------------------
def reexport(nets: list[Path]) -> int:
    bad = 0
    for net in nets:
        nw = bngnet.read_net(net)
        for style in ("stochastic", "deterministic"):
            f1, f2 = TMP / f"{net.stem}_{style}.xml", TMP / f"{net.stem}_{style}_copasi.xml"
            f1.write_text(export(nw, style))
            dm = basico.load_model(str(f1))
            basico.save_model(str(f2), type="sbml", model=dm)
            basico.remove_datamodel(dm)
            im = import_sbml(f2)
            want = {f"R{j}": r for j, r in enumerate(nw.reactions) if r.c > 0}
            got = {c.source: c for c in im.channels}
            errs = []
            if im.x0 != nw.x0:
                errs.append("x0 differ")
            if set(got) != set(want):
                errs.append(f"reaction sets differ ({len(got)} vs {len(want)})")
            worst = 0.0
            for rid, r in want.items():
                c = got.get(rid)
                if c is None:
                    continue
                if c.reactants != r.reactants or c.net != r.net():
                    errs.append(f"{rid} structure")
                worst = max(worst, abs(c.c - r.c) / r.c)
            if worst > 1e-9:
                errs.append(f"max rel. rate error {worst:.2e}")
            kinds = sorted({r.kind for r in im.report})
            print(f"  {net.stem:<22} {style:<13} {'OK ' if not errs else 'BAD'} rel. err {worst:.1e}  "
                  f"kinds {kinds}  {'; '.join(errs)}  warnings {len(im.warnings)}")
            bad += bool(errs)
    return bad


# ---- 3. statistics vs the C lane ----------------------------------------------------------------
def lane_ensemble(sbml: Path, T: float, n: int, seed: int = 11, convention: str = "default") -> tuple[list[str], np.ndarray]:
    from ssa_model.lane_a import CompiledModel, LaneConfig, export_text
    m = CompiledModel.from_network(import_sbml(sbml, convention=convention).lane_network(), LaneConfig.Mc)
    cfg = LaneConfig(count_bits=17)
    f = TMP / "lane_model.txt"
    f.write_text(export_text(m, cfg, T))
    env = dict(os.environ, PATH=os.environ.get("SSA_MINGW_BIN", r"C:\msys64\mingw64\bin") + os.pathsep + os.environ.get("PATH", ""))
    out = subprocess.run([str(ROOT / "stage1" / "c" / "lane_a.exe"), str(f), str(seed), "0", str(n), "traj", "20"],
                         capture_output=True, text=True, check=True, env=env).stdout
    rows = [list(map(int, l.split()[9:])) for l in out.strip().splitlines()]
    return m.species, np.array(rows, dtype=float)


def stats(cases: list[tuple[Path, float]], n_copasi: int, n_lane: int) -> int:
    worst_all = 0.0
    for path, T in cases:
        nw = bngnet.read_net(path) if path.suffix == ".net" else None
        f = TMP / f"{path.stem}_stats.xml"
        f.write_text(export(nw, "deterministic") if nw else path.read_text())
        names, xc = copasi_ensemble(f, T, n_copasi)
        im = import_sbml(f)
        _, xl = lane_ensemble(f, T, n_lane)
        order = [names.index(s) if s in names else None for s in im.species]
        zs = []
        for i, j in enumerate(order):
            if j is None or np.isnan(xc[0, j]):
                continue
            a, b = xc[:, j], xl[:, i]
            se = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)) or 1e-300
            zm = (a.mean() - b.mean()) / se
            # variance: compare via the delta method on the squared deviations
            da, db = (a - a.mean()) ** 2, (b - b.mean()) ** 2
            sev = math.sqrt(da.var(ddof=1) / len(a) + db.var(ddof=1) / len(b)) or 1e-300
            zv = (da.mean() - db.mean()) / sev
            zs.append((abs(zm), abs(zv), im.species[i], a.mean(), b.mean(), a.var(ddof=1), b.var(ddof=1)))
        zm_max = max(z[0] for z in zs)
        zv_max = max(z[1] for z in zs)
        worst_all = max(worst_all, zm_max, zv_max)
        w = max(zs, key=lambda z: max(z[0], z[1]))
        print(f"  {path.stem:<22} T={T:<6g} {len(zs):>2} species  max|z| mean {zm_max:.2f}  variance {zv_max:.2f}   "
              f"(worst {w[2]}: mean {w[3]:.3f} vs {w[4]:.3f}, var {w[5]:.3f} vs {w[6]:.3f})")
    return worst_all


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=("convention", "reexport", "stats"))
    ap.add_argument("-n", type=int, default=4000, help="COPASI trajectories")
    a = ap.parse_args()
    tests = ROOT / "third_party" / "converted" / "tests"
    if a.what == "convention":
        convention(a.n)
    elif a.what == "reexport":
        nets = sorted(tests.glob("*.net")) + [ROOT / "third_party" / "catalyst_models" / "multistate.net",
                                              ROOT / "stage0" / "models" / "vilar_oscillator.net"]
        return 1 if reexport(nets) else 0
    else:
        cases = [(tests / "dimerisation.net", 5.0), (tests / "two_stage.net", 5.0), (tests / "telegraph.net", 20.0),
                 (tests / "birth_death.net", 2.0), (ROOT / "third_party" / "catalyst_models" / "multistate.net", 1.0),
                 (ROOT / "stage0" / "models" / "vilar_oscillator.net", 5.0)]
        dsmts = ROOT / "third_party" / "RSSALib" / "test-models"
        cases += [(dsmts / "dsmts-003-sbml-l3v1.xml", 10.0), (dsmts / "dsmts-004-sbml-l3v1.xml", 10.0)]
        stats(cases, a.n, 200000)
    return 0


if __name__ == "__main__":
    sys.exit(main())
