"""Compare mixed conditional MFK–SSA against independently seeded exact IR paths."""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssafpga import Model, mfk_hybrid
from ssafpga.engines import Problem
from ssafpga.ir_engine import simulate
from ssafpga.moments import Moments
import bngnet


def check(n):
    channels = [bngnet.Reaction({0: 1}, {1: 1}, 1., 1., "1"),
                bngnet.Reaction({0: 2}, {2: 1}, .001, .001, "0.001")]
    net = bngnet.Network("competition", ["A", "B", "C"], [128, 0, 0], channels, {})
    p = Problem(Model(net, None), 1., times=(.4, 1.))
    start = time.perf_counter()
    parts, work, info = mfk_hybrid.run(p, n, 23)
    hybrid = Moments.merge_all(parts)
    split = time.perf_counter()
    X, events = simulate(p.ir.to_json(), p.times, n, 49)
    ref = Moments.from_samples(X)
    end = time.perf_counter()
    se = np.sqrt((hybrid.var + ref.var) / n)
    rows = []
    for j, (t, species) in enumerate((t, s) for t in p.times for s in p.species):
        rows.append(dict(time=t, species=species, mean=hybrid.mean[j], reference_mean=ref.mean[j],
                         mean_z=(hybrid.mean[j] - ref.mean[j]) / se[j], variance=hybrid.var[j],
                         reference_variance=ref.var[j], variance_ratio=hybrid.var[j] / ref.var[j]))
    return dict(n=n, hybrid_seed=23, reference_seed=49, diagnostics=info, hybrid_work=work,
                reference_events=events, hybrid_s=split - start, reference_s=end - split, results=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4096)
    args = parser.parse_args()
    if args.n < 2:
        parser.error("need at least two trajectories")
    print(json.dumps(check(args.n), indent=2))
