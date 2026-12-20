"""Compare automatic startup cuts to uniform CPU/GPU splitting on W6 fixtures.

From the repository root, e.g.
    python study/split_startup.py --device gpu --cases lin2d div2d --repeats 3

JSON lines on stdout. Each repeat shares an independent exact reference across
schedules. The W6 filtered mean diagnostic and the all-output supervisor check
answer different questions. Wall times include the engine call and transfers.
"""
import argparse
import json
from collections import Counter

import numpy as np

from w6_growth_check import ROOT, cases
from ssafpga import Model, engines as E, supervise as S


def compare(name, device, repeats, threads):
    fixtures = cases()
    make, T, n, nr = fixtures[name]
    p = E.Problem(Model(None, ROOT / f"{name}.net", make(True)), T)
    for rep in range(repeats):
        seed = 60000 + 1000 * rep + 100 * list(fixtures).index(name)
        ref = E.RssaCpu().run(p, nr, seed, threads=threads)
        x = ref.mom
        live = (x.mean > 1) & (x.var > .5)
        for i, (kdt, levels) in enumerate(((.05, 0), (.05, "auto"), (.0125, 0), (.0125, "auto"))):
            engine = E.SplitGpu() if device == "gpu" else E.SplitCpu()
            prefs = S.Preferences(accuracy=.1, order=2, **{engine.name + "_kdt": kdt,
                                                          engine.name + "_levels": levels})
            schedule = S._configure_splits(p, prefs, [engine])[engine.name]
            trial = engine.run(p, n, seed + i + 1, threads=threads)
            b = S._bias_check(trial.parts, ref.parts, prefs, engine.name, p.times)
            gap = np.abs(trial.mom.mean[live] - x.mean[live]) / np.sqrt(x.var[live])
            yield dict(case=name, device=device, rep=rep, reference_seed=seed, seed=seed + i + 1,
                       n=n, nref=nr, **schedule, wall_s=trial.wall_s, reference_s=ref.wall_s,
                       values=int(live.sum()), max_sd=float(gap.max()), status=b["status"],
                       counts={s: Counter(v) for s, v in b["decisions"].items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    parser.add_argument("--cases", choices=list(cases()), nargs="+", default=["lin2d"])
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--threads", type=int, default=12)
    args = parser.parse_args()
    for case in args.cases:
        for row in compare(case, args.device, args.repeats, args.threads):
            print(json.dumps(row, allow_nan=False), flush=True)
