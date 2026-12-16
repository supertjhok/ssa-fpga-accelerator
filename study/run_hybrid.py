"""Run study/hybrid.exe on a model (resolved as in run_netstat.py).

Usage: python study/run_hybrid.py MODEL T [--n 1000] [--theta 1000] [--fmin 100] [--npart 100] [--mode cle|ode]
                                   [--delta 0.1] [--epsc 0.005] [--stab 0.01] [--seed 1] [--threads 20]
                                   [--growth G] [--divide]
--theta 0 disables the fast set (exact RSSA through the same code).
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_netstat import Model, config, export, resolve  # noqa: E402

EXE = HERE / "hybrid.exe"


def run(model: str, T: float, n=1000, theta=1000.0, fmin=100.0, npart=100, mode="cle", delta=0.1, epsc=0.005,
        stab=0.01, seed=1, threads=20, growth=0.0, divide=False) -> dict:
    """growth: exponential volume growth rate (1/time); divide: binomial division at volume doubling."""
    m = model if hasattr(model, "network") else Model.load(resolve(model))   # a Model, or study/spatial.Spatial
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(export(m))
        path = f.name
    try:
        r = subprocess.run([str(EXE), path, f"{T:g}", str(n), str(seed), f"{theta:g}", f"{fmin:g}", str(npart),
                            "1" if mode == "cle" else "0", f"{delta:g}", f"{epsc:g}", f"{stab:g}", str(threads)],
                           capture_output=True, text=True,
                           env=dict(config.tool_env(), HYBRID_GROWTH=f"{growth:g}", HYBRID_DIVIDE="1" if divide else "0"))
    finally:
        Path(path).unlink()
    if r.returncode != 0:
        raise SystemExit(r.stderr)
    d = json.loads(r.stdout)
    d["model"] = m.name
    return d


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model"); ap.add_argument("T", type=float)
    ap.add_argument("--n", type=int, default=1000); ap.add_argument("--theta", type=float, default=1000)
    ap.add_argument("--fmin", type=float, default=100); ap.add_argument("--npart", type=int, default=100)
    ap.add_argument("--mode", default="cle", choices=("cle", "ode")); ap.add_argument("--delta", type=float, default=0.1)
    ap.add_argument("--epsc", type=float, default=0.005); ap.add_argument("--stab", type=float, default=0.01)
    ap.add_argument("--growth", type=float, default=0.0); ap.add_argument("--divide", action="store_true")
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--threads", type=int, default=20)
    a = ap.parse_args()
    d = run(a.model, a.T, a.n, a.theta, a.fmin, a.npart, a.mode, a.delta, a.epsc, a.stab, a.seed, a.threads, a.growth, a.divide)
    print(json.dumps({k: v for k, v in d.items() if k not in ("mean", "var")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
