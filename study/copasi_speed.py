"""Speed against COPASI, the baseline the cytomorphic papers quote (Kim, Woo & Sarpeshkar 2018: 311x over
COPASI for an 80-reaction network; docs/literature_survey.md §5.1).

The same model, written as stochastic SBML (compiler/sbml_export.py), runs through COPASI's direct method
(basico, one process: COPASI's own speed on one core) and through our engines on the whole device (CPU 20
threads, GPU). Speed-up = COPASI's time per trajectory on one core / ours per trajectory on the device; also
per core for the CPU. Event counts come from rssa_cpu. Results: study/results/copasi_speed.json.

    python study/copasi_speed.py [--n-copasi 40] [--n 4000]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for d in (ROOT, ROOT / "study"):
    sys.path.insert(0, str(d))
import run_netstat  # noqa: E402
from ssafpga import Model, engines as E  # noqa: E402

CASES = [("vilar_oscillator", 50.0), ("multistate", 50.0), ("two_stage", 50.0), ("dimerisation_big", 10.0)]


def copasi_time(sbml: Path, T: float, n: int) -> float:
    import basico
    dm = basico.load_model(str(sbml))
    basico.run_time_course(duration=T, intervals=10, method="stochastic", use_numbers=True, use_seed=True,
                           seed=1, model=dm)                                     # warm-up
    t0 = time.perf_counter()
    for s in range(2, n + 2):
        basico.run_time_course(duration=T, intervals=10, method="stochastic", use_numbers=True, use_seed=True,
                               seed=s, model=dm)
    dt = (time.perf_counter() - t0) / n
    basico.remove_datamodel(dm)
    return dt


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-copasi", type=int, default=40)
    ap.add_argument("--n", type=int, default=4000)
    a = ap.parse_args()
    out = []
    for name, T in CASES:
        net = run_netstat.resolve(name)
        m = Model.load(net)
        with tempfile.TemporaryDirectory() as td:
            x = Path(td) / f"{name}.xml"
            subprocess.run([sys.executable, str(ROOT / "compiler" / "sbml_export.py"), str(net), str(x), "--style",
                            "stochastic"], check=True, capture_output=True)
            c = copasi_time(x, T, a.n_copasi)
        row = dict(model=name, M=len(m.ir.reactions), N=len(m.ir.species), T=T, copasi_ms_per_traj=round(1e3 * c, 4),
                   copasi_trajectories=a.n_copasi)
        p = E.Problem(m, T, times=(T / 2, T))                     # the IR path on every engine
        for eng in (E.RssaCpu(), E.DmGpu()):
            if hasattr(eng, "prepare"):
                eng.prepare(p, 20)
            r = eng.run(p, a.n, 3, threads=20)
            s = r.info.get("sim_wall_s") or r.wall_s
            row[f"{eng.name}_ms_per_traj"] = round(1e3 * s / a.n, 5)
            row[f"{eng.name}_speedup"] = round(c / (s / a.n), 1)
            if eng.name == "rssa_cpu":
                row["events_per_traj"] = r.info.get("slow_events_per_traj")
                row["rssa_cpu_speedup_per_core"] = round(c / (20 * s / a.n), 1)
        print(json.dumps(row), flush=True)
        out.append(row)
    (ROOT / "study" / "results").mkdir(exist_ok=True)
    json.dump(out, open(ROOT / "study" / "results" / "copasi_speed.json", "w"), indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
