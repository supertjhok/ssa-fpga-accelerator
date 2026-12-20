"""Measure extra exact work for CUDA splitting on lin2d. Run from the repository root.

    python study/w6_validation_cost.py
    python study/w6_validation_cost.py --trials 200

A forced split_gpu + sequential rssa_cpu comparison. The benchmark isolates
its engine list and logs from the user's planner history. It disables fallback
to measure the validation phase alone. Failing and unresolved rows are diagnostic.
"""
import argparse
import json
import tempfile
from pathlib import Path

from w6_growth_check import ROOT, cases


def calibration(trials):
    """Replay fixed and staged decisions on paired Gaussian samples with known mean shifts."""
    from collections import Counter
    from dataclasses import replace
    import numpy as np
    from ssafpga import supervise as S
    from ssafpga.moments import Moments

    rng = np.random.default_rng(1147)
    n = 8192
    shifts = (0., .2, .5)
    policies = [(1, None), (2, None), (1, .8), (2, .8)]
    counts = {(s, p, d): Counter() for s, p in policies for d in shifts}
    for _ in range(trials):
        ap = [Moments.from_samples(x) for x in np.array_split(rng.normal(size=(n, 3)), 32)]
        reference = rng.normal(size=(n, 3))
        for stages, power in policies:
            pref = S.Preferences(accuracy=.2, order=2, n=n, check_stages=stages, check_power=power)
            budget = S._n_check(pref, n, 3)
            refs, start = [], 0
            for target in S._check_targets(budget, stages):
                refs.append([Moments.from_samples(x) for x in np.array_split(reference[start:target], 32)])
                start = target
            for shift in shifts:
                a = [replace(q, mean=q.mean + [shift, 0., 0.]) for q in ap]
                exact = []
                for part in refs:
                    exact += part
                    check = S._bias_check(a, exact, pref, "gaussian")
                    if check["status"] != "unresolved":
                        break
                c = counts[stages, power, shift]
                c[check["status"]] += 1
                c["exact"] += check["exact_n"]
                c["early"] += int(check["exact_n"] < budget)
    for (stages, power, shift), c in counts.items():
        print(json.dumps(dict(stages=stages, power=power, shift=shift, trials=trials, avg_exact=c["exact"] / trials,
                              early=c["early"], decisions={s: c[s] for s in ("pass", "fail", "unresolved")})))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, help="run paired CPU-only Gaussian trials instead of CUDA")
    args = parser.parse_args()
    if args.trials is not None:
        if args.trials < 1:
            parser.error("trials must be positive")
        return calibration(args.trials)
    from ssafpga import Model, engines as E, supervise as S
    make, T, _, _ = cases()["lin2d"]
    model = Model(None, ROOT / "lin2d.net", make(True))
    corner = ("A@0", "B@0", "C@0")
    scenarios = [(0, 2, corner, None), (6, 2, corner, None), (6, 1, corner, None),
                 (6, 1, None, None), (6, 1, corner, .8), (6, 2, corner, .8)]
    engines, log = E.ALL, S.LOG
    try:
        E.ALL = [E.RssaCpu, E.SplitGpu]
        with tempfile.TemporaryDirectory() as folder:
            for i, (levels, stages, outputs, power) in enumerate(scenarios):
                S.LOG = Path(folder) / f"trial{i}.jsonl"
                prefs = S.Preferences(n=8192, accuracy=.2, order=2, threads=12, split_gpu_levels=levels,
                                      check_stages=stages, outputs=outputs, check_power=power, fallback_exact=False)
                r = S.run(model, T, prefs, seed=830, verbose=False, allow_board=False,
                          force="split_gpu, then check on rssa_cpu")
                fields = ("budget", "looks", "added_wall_s", "added_exact_n", "approx_n", "status",
                          "constant_outputs", "untested_rare_species")
                print(json.dumps(dict(levels=levels, stages=stages, power=power, outputs=outputs or "all",
                                      predicted_check_s=r.plan.check_time_s,
                                      **{k: r.bias_check[k] for k in fields}), allow_nan=False), flush=True)
    finally:
        E.ALL, S.LOG = engines, log


if __name__ == "__main__":
    main()
