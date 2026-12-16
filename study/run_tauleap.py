"""Run study/tauleap.exe on a model. Usage: python study/run_tauleap.py MODEL T EPS [--n 20000] [--seed 1] [--threads 20]
MODEL is resolved as in run_netstat.py. Prints the JSON (and keeps it in study/results/ with --save)."""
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

EXE = HERE / "tauleap.exe"


def run(model: str, T: float, eps: float, n: int = 20000, seed: int = 1, threads: int = 20, stab: float = 0) -> dict:
    m = model if hasattr(model, "network") else Model.load(resolve(model))   # a Model, or study/spatial.Spatial
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(export(m))
        path = f.name
    try:
        r = subprocess.run([str(EXE), path, f"{T:g}", str(n), str(seed), f"{eps:g}", str(threads), f"{stab:g}"],
                           capture_output=True, text=True, env=config.tool_env())
    finally:
        Path(path).unlink()
    if r.returncode != 0:
        raise SystemExit(r.stderr)
    d = json.loads(r.stdout)
    d["model"], d["species"] = m.name, m.species
    return d


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("model"); ap.add_argument("T", type=float); ap.add_argument("eps", type=float)
    ap.add_argument("--n", type=int, default=20000); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=20); ap.add_argument("--save", action="store_true")
    ap.add_argument("--stab", type=float, default=0, help="stiffness cap: tau <= STAB / lambda (0: off)")
    a = ap.parse_args()
    d = run(a.model, a.T, a.eps, a.n, a.seed, a.threads, a.stab)
    if a.save:
        out = HERE / "results" / f"tauleap_{d['model']}_T{a.T:g}_e{a.eps:g}_st{a.stab:g}_s{a.seed}.json"
        out.parent.mkdir(exist_ok=True)
        out.write_text(json.dumps(d, indent=1))
    print(json.dumps({k: v for k, v in d.items() if k not in ("mean", "var", "species")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
