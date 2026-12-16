"""Run study/netstat.exe on a model and keep its JSON in study/results/.

Usage: python study/run_netstat.py MODEL T [--K 1] [--E 20] [--delta 0.1] [--wmin 4] [--eps 0.03]
                                    [--nsamp 100] [--seed 1] [--threads 20] [--tag TAG]
MODEL: a .net or SBML file, or the name of a fetched benchmark (third_party/catalyst_models/NAME.net)
or a test model (third_party/converted/tests/NAME.net).
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from ssafpga import Model, config  # noqa: E402

EXE = HERE / "netstat.exe"


def resolve(name: str) -> Path:
    p = Path(name)
    if p.exists():
        return p
    for d in (ROOT / "third_party" / "catalyst_models", ROOT / "third_party" / "converted" / "tests",
              ROOT / "stage0" / "models", ROOT / "stage1" / "tests" / "models"):
        if (d / f"{name}.net").exists():
            return d / f"{name}.net"
    raise SystemExit(f"model not found: {name}")


def export(m: Model) -> str:
    nw = m.network
    out = [f"{len(nw.reactions)} {len(nw.species)}", " ".join(map(str, nw.x0))]
    for r in nw.reactions:
        re = sorted(r.reactants.items())
        net = sorted(r.net().items())
        out.append(" ".join(map(str, [repr(r.c), len(re), *[v for p in re for v in p],
                                      len(net), *[v for p in net for v in p]])))
    return "\n".join(out) + "\n"


def run(model: str, T: float, K=1, E=20, delta=0.1, wmin=4, eps=0.03, nsamp=100, seed=1, threads=20, nwin=0) -> dict:
    m = model if hasattr(model, "network") else Model.load(resolve(model))   # a Model, or study/spatial.Spatial
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(export(m))
        path = f.name
    try:
        r = subprocess.run([str(EXE), path, f"{T:g}", str(K), str(E), str(seed), f"{delta:g}", str(wmin),
                            f"{eps:g}", str(nsamp), str(threads), str(nwin)], capture_output=True, text=True,
                           env=config.tool_env())
    finally:
        Path(path).unlink()
    if r.returncode != 0:
        raise SystemExit(r.stderr)
    d = json.loads(r.stdout)
    d["model"] = m.name
    return d


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model")
    ap.add_argument("T", type=float)
    for k, v in (("K", 1), ("E", 20), ("wmin", 4), ("nsamp", 100), ("seed", 1), ("threads", 20)):
        ap.add_argument(f"--{k}", type=int, default=v)
    ap.add_argument("--delta", type=float, default=0.1)
    ap.add_argument("--eps", type=float, default=0.03)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    d = run(a.model, a.T, a.K, a.E, a.delta, a.wmin, a.eps, a.nsamp, a.seed, a.threads)
    out = HERE / "results" / f"netstat_{d['model']}_T{a.T:g}_K{a.K}_d{a.delta:g}_w{a.wmin}{a.tag}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(d, indent=1))
    show = {k: d[k] for k in ("model", "K", "trajectories", "events", "wall_s", "acceptance", "quick_accept",
                              "exits_per_event", "bound_updates_per_event", "dm_updates_per_event",
                              "max_count", "count_bits", "species_lt10", "tau_geomean_events", "tau_ge10")}
    print(json.dumps(show))
    print("top_share (all, 2nd half with 1st-half hot set):",
          {k: [round(v[0], 4), round(v[1], 4)] for k, v in d["top_share"].items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
