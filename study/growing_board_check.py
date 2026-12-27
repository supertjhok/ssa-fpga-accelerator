"""Growing cells through the supervisor on the board (about 4 minutes with two image loads; nothing else on the PC).

    python study/growing_board_check.py [NAME ...]      # default all; writes study/results/growing_board.json

The dividing cell of board_energy.py (mass action) and a growing cell with three nonlinear laws (window_error_check.py):
and the pairs of window_error_check.py with a hundred times the feed. For each,
what the supervisor picks, its board result against rssa_cpu, and whole engine calls on each device."""
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "study"), str(ROOT / "stage1"), str(ROOT / "compiler")]
from ssafpga import engines as E  # noqa: E402
from ssafpga import supervise as S  # noqa: E402

OUT = ROOT / "study" / "results" / "growing_board.json"


def busy():
    """Feed 2,000 V, loss 1 per molecule, pairs 0.0005 / V and their loss, exponential growth."""
    from window_error_check import problem
    m = problem("exponential").model
    for r, c in zip(m.ir.reactions, (2000.0, 1.0, 0.0005, 0.5)):
        r.prop.c = c
    return m


def main() -> None:
    from board_energy import division
    from window_error_check import problem
    S.LOG = Path(tempfile.mkdtemp()) / "runs.jsonl"
    out = json.loads(OUT.read_text()) if OUT.exists() else {}
    cases = {"three laws, dividing": (problem("laws dividing").model, 3.0, 400_000), "dividing cell": (division(), 8.0, 400_000),
             "busy cell": (busy(), 3.0, 60_000)}
    for name in sys.argv[1:] or cases:
        model, T, size = cases[name]
        p = E.Problem(model, T)
        prefs = S.Preferences(accuracy=0.05, order=2, n=size, metering="off", pilot_s=1.0)
        E.Board().run(p, 2000, 1)                                            # loads the image
        r = S.run(model, T, prefs, seed=11, verbose=False, force="board")
        first = S.run(model, T, prefs, seed=11, verbose=False, plan_only=True).plan
        assert {c["engine"] for c in r.chunks} == {"board"} and r.bias_check is None
        ex = E.RssaCpu().run(p, size, 12)
        m = ex.mom
        z = (r.stats["mean"] - m.mean) / np.sqrt(r.stats["var"] / r.n + m.var / m.n)
        zv = (r.stats["var"] - m.var) / np.sqrt((m.mu4 - m.mu2 ** 2) * (1 / r.n + 1 / m.n))
        rate = {}
        for k in range(3):
            for e in (E.Board(), E.DmGpu(), E.RssaCpu(), E.LaneC()):
                t0 = time.perf_counter()
                c = e.run(p, size, 50 + k)
                rate.setdefault(e.name, []).append(c.n / (time.perf_counter() - t0))
        we = r.profile["window_error"]
        out[name] = dict(T=T, trajectories=r.n, first_choice=first.label(), events=ex.work / ex.n, z_mean=np.abs(z).max(), z_var=np.abs(zv).max(),
                         window_error={k: we[k] for k in ("status", "n", "gap", "upper", "seconds")}, traj_per_s=rate)
        print(name, json.dumps(out[name], default=float), flush=True)
    OUT.write_text(json.dumps(out, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
