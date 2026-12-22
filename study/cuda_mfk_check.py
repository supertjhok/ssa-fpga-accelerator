"""Independent high-count CUDA check, outside all energy and timing windows."""
import json
from pathlib import Path

from ssafpga import Preferences, supervise
from ssafpga.cuda_mfk import CudaMfk
from ssafpga.cuda_worker import PersistentGpu
from ssafpga.engines import Problem
from study.v19_supervisor import competition


def main():
    prefs = Preferences(accuracy=.05, order=2, n=131072)
    rows = []
    with CudaMfk() as hybrid, PersistentGpu() as exact:
        for count in (128, 100000):
            p = Problem(competition(count), 1., times=(.4, 1.))
            a = hybrid.run(p, prefs.n, 23)
            b = exact.run(p, prefs.n, 49)
            check = supervise._bias_check(a.parts, b.parts, prefs, a.engine, p.times)
            print(count, check["status"], check["worst"], check["worst_upper"], flush=True)
            rows.append(dict(initial=count, times=p.times, hybrid_seed=a.seed, exact_seed=b.seed,
                             hybrid_mean=a.mom.mean.tolist(), hybrid_var=a.mom.var.tolist(),
                             exact_mean=b.mom.mean.tolist(), exact_var=b.mom.var.tolist(),
                             hybrid=a.info, exact_events=b.work, check=check))
    path = Path(__file__).with_name("results") / "cuda_mfk_check.json"
    path.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
