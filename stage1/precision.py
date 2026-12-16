#!/usr/bin/env python3
"""Precision study for the Design A lane: which number formats are statistically invisible?

Runs the bit-exact C lane (stage1/c/lane_a.exe) for a set of configurations, each differing from
the reference in ONE parameter, on the exact-answer test models (including the large-count stress
models). Reports, per configuration and model, the largest |z| of the means and variances against
the exact stationary values, and the stall/truncation counts.

A format is acceptable if its |z| stays within what the reference itself shows: at these ensemble
sizes a mean is resolved to about 1e-5 relative, so this detects errors down to about that level.

Usage: python stage1/precision.py [--k 20000] [--threads 20] [--only SUBSTR] [--models a,b]
Writes stage1/results/precision.json and precision.md.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ssa_model.funcunit import NegLog, Recip  # noqa: E402
from ssa_model.lane_a import CompiledModel, LaneConfig, export_text  # noqa: E402

TESTS = HERE.parent / "third_party" / "converted" / "tests"
EXE = HERE / "c" / "lane_a.exe"
MINGW = os.environ.get("SSA_MINGW_BIN", r"C:\msys64\mingw64\bin")

REFERENCE = dict(W=52, Mc=24, Hm=0, Wsel=0, Wtau=0, nl_k=8, nl_deg=2, rc_k=8, rc_deg=2)
SWEEP = (
    [("Hm", v) for v in (20, 16, 12, 10, 8, 6)]
    + [("Mc", v) for v in (18, 14, 10, 8, 6)]
    + [("W", v) for v in (40, 32, 24, 16)]
    + [("Wsel", v) for v in (32, 24, 18, 12)]
    + [("Wtau", v) for v in (32, 24, 18, 12)]
    + [("nl_k", v) for v in (5, 3)] + [("nl_deg", 1)]
    + [("rc_k", v) for v in (5, 3)] + [("rc_deg", 1)]
)
MODELS = ["birth_death", "dimerisation", "two_stage", "telegraph", "isomerisation", "isomerisation_big", "dimerisation_big",
          "birth_death_t5", "isomerisation_transient"]


def make_cfg(p: dict) -> LaneConfig:
    return LaneConfig(W=p["W"], Mc=p["Mc"], Hm=p["Hm"], Wsel=p["Wsel"], Wtau=p["Wtau"],
                      neglog=NegLog(k=p["nl_k"], degree=p["nl_deg"]),
                      recip=Recip(k=p["rc_k"], degree=p["rc_deg"]))


def run(model: str, p: dict, T: float, K: int, threads: int, seed: int) -> dict:
    cfg = make_cfg(p)
    m = CompiledModel.from_net_file(TESTS / f"{model}.net", Mc=p["Mc"])  # model = .net stem
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(export_text(m, cfg, T))
        path = f.name
    try:
        env = dict(os.environ, PATH=MINGW + os.pathsep + os.environ.get("PATH", ""))
        out = subprocess.run([str(EXE), path, str(seed), "0", str(K), "moments", str(threads)], capture_output=True,
                             text=True, check=True, env=env).stdout
    finally:
        os.remove(path)
    r = json.loads(out.strip().splitlines()[-1])
    r["c_rel_err_max"] = max(m.c_rel_err)
    return r


def zscores(r: dict, ex: dict) -> list[float]:
    K = r["trajectories"]
    zs = []
    for i, (mu_ex, var_ex) in enumerate(zip(ex["mean"], ex["var"])):
        if var_ex == 0:
            continue
        mu, s2, m4 = r["mean"][i], r["var"][i], r["m4"][i]
        zs.append((mu - mu_ex) / math.sqrt(s2 / K))
        zs.append((s2 - var_ex) / math.sqrt(max(m4 - s2 * s2, 1e-300) / K))
    return zs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--k", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=20)
    ap.add_argument("--only", default="", help="run only sweep entries whose name contains this")
    ap.add_argument("--models", default=",".join(MODELS))
    ap.add_argument("--relax", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    exact = json.loads((TESTS / "exact.json").read_text())
    configs = [("reference", dict(REFERENCE))]
    rec = dict(W=48, Mc=17, Hm=24, Wsel=48, Wtau=24, nl_k=8, nl_deg=2, rc_k=8, rc_deg=2)
    if not a.only or a.only in "recommended":
        configs.append(("recommended", rec))
    for key, v in SWEEP:
        name = f"{key}={v}"
        if a.only and a.only not in name:
            continue
        configs.append((name, {**REFERENCE, key: v}))
    results = []
    for cname, p in configs:
        for model in a.models.split(","):
            ex = exact[model]
            T = ex.get("T", a.relax * ex["t_relax"])
            t0 = time.time()
            r = run(ex.get("net", model), p, T, a.k, a.threads, a.seed)
            zs = zscores(r, ex)
            rec = {"config": cname, "params": p, "model": model, "K": r["trajectories"], "T": T,
                   "events": r["events"], "max_abs_z": max(abs(z) for z in zs), "z": zs,
                   "stalls": r["stalls"], "truncated_to_zero": r["truncated_to_zero"],
                   "negative": r["negative"], "c_rel_err_max": r["c_rel_err_max"],
                   "rel_bias_mean0": r["mean"][0] / ex["mean"][0] - 1, "wall_s": time.time() - t0}
            results.append(rec)
            print(f"{cname:12s} {model:18s} max|z| {rec['max_abs_z']:6.2f}  bias(mean0) {rec['rel_bias_mean0']:+.2e}"
                  f"  events {r['events']:.3g}  stalls {r['stalls']}  trunc0 {r['truncated_to_zero']}"
                  f"  ({rec['wall_s']:.0f} s)", flush=True)
    out = HERE / "results"
    out.mkdir(exist_ok=True)
    (out / "precision.json").write_text(json.dumps(results, indent=1))
    models = a.models.split(",")
    lines = ["# Precision study, Design A lane (generated by stage1/precision.py)", "",
             f"K = {a.k} trajectories per run, T = {a.relax} relaxation times. Cells: max |z| over the means and",
             "variances of all species against the exact stationary law. Reference: "
             + ", ".join(f"{k}={v}" for k, v in REFERENCE.items()) + ".", "",
             "| Config | " + " | ".join(models) + " |", "|---|" + "---:|" * len(models)]
    for cname, _ in configs:
        cells = []
        for model in models:
            rr = [r for r in results if r["config"] == cname and r["model"] == model]
            cells.append(f"{rr[0]['max_abs_z']:.1f}" + (" **!**" if rr[0]["max_abs_z"] > 4 else "") if rr else "–")
        lines.append(f"| {cname} | " + " | ".join(cells) + " |")
    (out / "precision.md").write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
