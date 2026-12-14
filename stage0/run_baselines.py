#!/usr/bin/env python3
"""Run the stage-0 baseline protocol: every case through stage0/energy.py, one after another.

Each case is one ensemble run. Results append to stage0/results/energy_runs.jsonl, labelled
"<engine>/<model>/<method>/t<threads>/K<trajectories>". Event counts: the GPU code counts its own;
Julia "time" runs take events per trajectory from stage0/results/event_counts.json (count runs).

Usage:
    python stage0/run_baselines.py [--only SUBSTRING] [--dry-run]

This PC is shared and never fully idle (30-50 W of background), so runs do not wait for quiet
(--force). Every run records idle power before and after; net energy = gross - idle x time, and the
before/after drift is its uncertainty (summarize.py reports it).
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NETS = ROOT / "third_party" / "catalyst_models"
CONV = ROOT / "third_party" / "converted"
OWN = ROOT / "stage0" / "models"          # our own model files (committed)


def net(model: str) -> Path:
    return NETS / f"{model}.net" if (NETS / f"{model}.net").exists() else OWN / f"{model}.net"

JULIA = os.path.expandvars(r"%LOCALAPPDATA%\Microsoft\WindowsApps\julia.exe")
CUDA = ROOT / "stage0" / "cuda" / "ssa_dm_f32.exe"
RUN_SSA = ROOT / "stage0" / "julia" / "run_ssa.jl"

# (model, T, K for 1 thread, K for 20 threads, methods). T and K are chosen so each run lasts
# roughly 20-90 s; Direct and SortingDirect are left out where they would take hours (M > 20k).
CPU = [
    ("multistate", 50, 10_000, 100_000, ["Direct", "SortingDirect", "RSSA", "RSSACR"]),
    ("multisite2", 10, 2_000, 20_000, ["Direct", "SortingDirect", "RSSA", "RSSACR"]),
    ("egfr_net", 10, 200, 2_000, ["Direct", "SortingDirect", "RSSA", "RSSACR"]),
    ("fceri_gamma2", 1000, 8, 160, ["RSSA", "RSSACR"]),
    ("BCR", 1000, 1, 20, ["RSSA", "RSSACR"]),
    ("vilar_oscillator", 1000, 2_000, 20_000, ["Direct", "SortingDirect", "RSSA", "RSSACR"]),
]
# (model, T, list of K) for the GPU: the sweep over K finds the L2-cache optimum.
GPU = [
    ("multistate", 150, [65_536, 262_144]),
    ("multisite2", 10, [8_192, 16_384, 32_768]),
    ("egfr_net", 10, [1_024, 2_048]),
    ("vilar_oscillator", 1000, [65_536, 262_144]),
]


def cases():
    for model, T, k1, k20, methods in CPU:
        for meth in methods:
            # Direct's linear search is O(M): on networks of thousands of reactions it is never the
            # best method, so it gets a 10x smaller ensemble there (runs otherwise take 10-20 min).
            shrink = 10 if meth == "Direct" and model in ("egfr_net",) else 1
            for th, K in ((1, max(1, k1 // shrink)), (20, max(20, k20 // shrink))):
                label = f"julia/{model}/{meth}/t{th}/K{K}"
                cmd = [JULIA, f"--project={ROOT / 'stage0' / 'julia'}", "-t", str(th), str(RUN_SSA),
                       str(net(model)), meth, str(T), str(K), "time", "1"]
                yield label, cmd, False
    for model, T, ks in GPU:
        for K in ks:
            label = f"cuda_f32/{model}/DM/gpu/K{K}"
            yield label, [str(CUDA), str(CONV / f"{model}.flat"), str(T), str(K), "1"], True


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="", help="run only cases whose label contains this")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--skip-done", action="store_true", help="skip labels already in energy_runs.jsonl")
    a = ap.parse_args()
    todo = [c for c in cases() if a.only in c[0]]
    if a.skip_done:
        runs = ROOT / "stage0" / "results" / "energy_runs.jsonl"
        done = {json.loads(l)["label"] for l in runs.read_text(encoding="utf-8").splitlines()} if runs.exists() else set()
        todo = [c for c in todo if c[0] not in done]
    print(f"{len(todo)} cases", flush=True)
    for n, (label, cmd, gpu) in enumerate(todo, 1):
        print(f"[{n}/{len(todo)}] {label}", flush=True)
        if a.dry_run:
            continue
        full = [sys.executable, str(ROOT / "stage0" / "energy.py"), "--idle", "10", "--force", "--label", label]
        if gpu:
            full.append("--gpu")
        r = subprocess.run(full + ["--"] + cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
        summary = [l for l in r.stderr.splitlines() if l.startswith("[energy]")]
        print("   " + (summary[-1] if summary else f"no summary, rc={r.returncode}: {r.stderr[-400:]}"), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
