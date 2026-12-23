"""Check the W7 fixed-point sparse envelope on the complete FcεRI network."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_ext import source
from ssafpga import Model, ddr, engines as E, images
from ssafpga.moments import Moments

N = 16
COMPONENTS = ["Lig", "Lyn", "Syk", "Rec"]


def collect(groups, workers):
    path = source("fceri_gamma2")
    model = Model.load(path)
    net = model.network
    parts = [[x.split("(")[0] for x in s.split(".")] for s in net.species]
    if parts[:4] != [[c] for c in COMPONENTS] or set(sum(parts, [])) != set(COMPONENTS):
        raise ValueError("unexpected species order or molecule names")
    weights = np.array([[lst.count(c) for c in COMPONENTS] for lst in parts])
    totals = net.x0 @ weights
    rows = []

    def fixed(lane, seed):
        r = lane.run(N, seed, deferred=True, timeout=900)
        x = np.asarray(r["final"])
        if x.shape != (N, len(parts)) or np.any(x < 0) or np.any(x @ weights != totals):
            raise ValueError(f"population or conservation failure at seed {seed}")
        y = x[:, :4]
        return dict(mean=y.mean(0).tolist(), var=y.var(0, ddof=1).tolist(),
                    events=r["events"], candidates=r["candidates"])

    exact = E.JumpCpu()
    try:
        for horizon in (10, 100):
            p = E.Problem(model, horizon)
            job = ddr.compile_model(model, horizon, variant=images.W7_DDR_SPARSE)
            if job.policy != "sparse":
                raise ValueError("expected automatic sparse policy")
            arms = {"sparse": job.lane}
            if horizon == 10:
                arms["legacy"] = replace(job, bounds="legacy").lane
            with ThreadPoolExecutor(max_workers=workers) as pool:
                tasks = [(seed, {k: pool.submit(fixed, v, seed) for k, v in arms.items()})
                         for seed in range(28001, 28001 + groups)]
                for seed, jobs in tasks:
                    c = exact.run(p, N, seed, threads=8)
                    m = Moments.merge_all(c.parts)
                    if m.n != N:
                        raise ValueError("incomplete Julia batch")
                    ref = dict(mean=m.mean[:4].tolist(), var=m.var[:4].tolist())
                    row = dict(T=horizon, seed=seed, jump=ref)
                    row.update({k: f.result() for k, f in jobs.items()})
                    rows.append(row)
                    print(horizon, seed, row["sparse"]["candidates"], flush=True)
    finally:
        exact.stop()
    return dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(), n=N,
                species=net.species[:4], totals=totals.tolist(), groups=rows)


def analyze(data):
    """Use one independent 16-stream wave per observation, paired by seed."""
    tests = {}
    for horizon, control in ((10, "legacy"), (10, "jump"), (100, "jump")):
        rows = [r for r in data["groups"] if r["T"] == horizon]
        if len(set(r["seed"] for r in rows)) != len(rows) or len(rows) < 2:
            raise ValueError("need distinct replicate seeds")
        for key in ("mean", "var"):
            for j, name in enumerate(COMPONENTS):
                tests[f"{horizon}_{control}_{key}_{name}"] = np.array(
                    [[r[a][key][j] for a in ("sparse", control)] for r in rows])
        if control == "legacy":
            tests["10_legacy_events"] = np.array(
                [[r[a]["events"] for a in ("sparse", control)] for r in rows])
    results = {}
    for label, pair in tests.items():
        delta = pair[:, 0] - pair[:, 1]
        err = delta.std(ddof=1) / np.sqrt(len(delta))
        half = err * t.ppf(1 - 0.025 / len(tests), len(delta) - 1)
        results[label] = dict(sparse=pair[:, 0].mean(), control=pair[:, 1].mean(),
                              delta=delta.mean(), se=err,
                              simultaneous95=[delta.mean() - half, delta.mean() + half])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--groups", type=int, default=64)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--recheck", action="store_true")
    args = parser.parse_args()
    if args.recheck:
        data = json.loads(args.output.read_text())
        if analyze(data) != data["results"]:
            raise ValueError("summary mismatch")
    else:
        data = collect(args.groups, args.workers)
        data["results"] = analyze(data)
        args.output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    for label, result in data["results"].items():
        print(label, result["delta"], result["simultaneous95"])
