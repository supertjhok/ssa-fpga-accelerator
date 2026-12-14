#!/usr/bin/env python3
"""Statistical validation of the bit-exact Design A model against exact answers.

For each test model (stage0/test_models.py), run K trajectories to T = burn-in, compare the mean and
variance of each species at T with the exact stationary values:
    z_mean = (mean - mu) / sqrt(s^2 / K)
    z_var  = (s^2 - sigma^2) / sqrt((m4 - s^4) / K)      (m4: sample fourth central moment)
A model passes if every |z| < Z_FAIL. With ~20 z-scores in total, |z| > 4 by chance has probability
about 1e-3.

Usage: python stage1/validate.py [--k 4000] [--workers 1] [--only NAME] [--relax 10]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ssa_model.lane_a import CompiledModel, LaneConfig, run_ensemble  # noqa: E402

TESTS = HERE.parent / "third_party" / "converted" / "tests"
Z_FAIL = 4.0


def _chunk(args):
    name, T, first, n, seed = args
    m = CompiledModel.from_net_file(TESTS / f"{name}.net")
    finals, stats = run_ensemble(m, LaneConfig(), T, n, seed=seed, first=first)
    return finals, [s.__dict__ for s in stats]


def moments(vals: list[int]) -> tuple[float, float, float]:
    K = len(vals)
    mu = sum(vals) / K
    d2 = [(v - mu) ** 2 for v in vals]
    s2 = sum(d2) / (K - 1)
    m4 = sum(d * d for d in d2) / K
    return mu, s2, m4


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--k", type=int, default=4000)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--only", default="")
    ap.add_argument("--relax", type=float, default=10.0, help="T = relax x the model's relaxation time")
    ap.add_argument("--seed", type=int, default=20261214)
    a = ap.parse_args()
    exact = json.loads((TESTS / "exact.json").read_text())
    ok_all = True
    report = {}
    for name, ex in exact.items():
        if a.only and a.only not in name:
            continue
        T = a.relax * ex["t_relax"]
        per = math.ceil(a.k / a.workers)
        jobs = [(name, T, i * per, min(per, a.k - i * per), a.seed) for i in range(a.workers) if i * per < a.k]
        t0 = time.time()
        if a.workers > 1:
            with ProcessPoolExecutor(a.workers) as ex_:
                parts = list(ex_.map(_chunk, jobs))
        else:
            parts = [_chunk(j) for j in jobs]
        finals = [f for p in parts for f in p[0]]
        stats = [s for p in parts for s in p[1]]
        dt = time.time() - t0
        K = len(finals)
        zs, lines = [], []
        for i, (mu_ex, var_ex) in enumerate(zip(ex["mean"], ex["var"])):
            if var_ex == 0:
                continue
            mu, s2, m4 = moments([f[i] for f in finals])
            zm = (mu - mu_ex) / math.sqrt(s2 / K) if s2 > 0 else float("inf")
            zv = (s2 - var_ex) / math.sqrt(max(m4 - s2 * s2, 1e-300) / K)
            zs += [zm, zv]
            lines.append(f"    species {i}: mean {mu:.4f} (exact {mu_ex:.4f}, z {zm:+.2f}); "
                         f"var {s2:.4f} (exact {var_ex:.4f}, z {zv:+.2f})")
        ev = sum(s["events"] for s in stats)
        bad = [z for z in zs if abs(z) >= Z_FAIL]
        ok = not bad and not any(s["negative"] or s["count_overflow"] for s in stats)
        ok_all &= ok
        print(f"{'PASS' if ok else 'FAIL'} {name}: K={K}, T={T:g}, {ev / K:.0f} events/trajectory, "
              f"{dt:.0f} s; stalls {sum(s['stalls'] for s in stats)}, "
              f"truncated-to-zero {sum(s['truncated_to_zero'] for s in stats)}")
        print("\n".join(lines))
        report[name] = {"pass": ok, "K": K, "T": T, "z": zs, "events_per_traj": ev / K}
    out = HERE / "results"
    out.mkdir(exist_ok=True)
    (out / "validate_lane_a.json").write_text(json.dumps(report, indent=1))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
