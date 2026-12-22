"""Coverage and cost of the production StopRule on known survival distributions."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ssafpga import Model, StopRule
from ssafpga.engines import Problem
from ssafpga.moments import Moments


def experiment(probabilities, atol, cap, seed, repeats=500):
    # An initial population of 8 with independent unit-rate decay.
    # Draw nested survivor counts to preserve within-path dependence.
    rng = np.random.default_rng(seed)
    p = np.asarray(probabilities)
    model = Model.load(ROOT / "stage1/tests/models/decay.net")
    times = tuple(-np.log(p))
    problem = Problem(model, times[-1], times=times)
    rule = StopRule(atol)
    costs, reached, covered, all_looks = [], 0, 0, 0
    for _ in range(repeats):
        design = rule.design(problem, problem.species, cap)
        total = Moments.empty(p.size)
        simultaneous = True
        for target in design["targets"]:
            x = np.full(target - int(total.n), 8)
            rows = []
            for q in p / np.r_[1., p[:-1]]:
                x = rng.binomial(x, q)
                rows.append(x)
            total = total.merge(Moments.from_samples(np.column_stack(rows)))
            done = rule.observe(design, total)
            inside = bool(np.all((design["lower"] <= 8*p) & (8*p <= design["upper"])))
            simultaneous &= inside
            if done:
                break
        covered += inside
        all_looks += simultaneous
        reached += design["status"] == "reached"
        costs.append(int(total.n))
    return dict(survival=probabilities, truth=(8*p).tolist(), seed=seed, repeats=repeats,
                confidence=rule.confidence, atol=atol, cap=cap, reached=reached, unresolved=repeats-reached,
                covered_at_stop=covered, covered_all_looks=all_looks, mean_n=float(np.mean(costs)),
                min_n=min(costs), max_n=max(costs), saved_fraction=float(1-np.mean(costs)/cap))


if __name__ == "__main__":
    print(json.dumps([experiment([.75, .5, .25], .18, 8192, 20),
                      experiment([.001], .05, 8192, 21),
                      experiment([.00001], .005, 2048, 22)], indent=2))
