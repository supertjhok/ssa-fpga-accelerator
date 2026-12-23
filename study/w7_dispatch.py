"""Time the concurrent dispatcher against its two warmed component engines."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import random
import os
from statistics import median
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_ext import HORIZON, source
from ssafpga import Model, engines as E, images, supervise as S
from ssafpga.moments import Moments, regroup, jackknife_se


def measure(name, variant, n, repeat):
    p = E.Problem(Model.load(source(name)), HORIZON[name])
    prefs = S.Preferences(n=n, accuracy=0.0, order=2, threads=20, weight=0.0, metering="off")
    cpu, board = E.JumpCpu(), E.BoardB()
    board.variant = variant
    if not board.probe(p):
        raise RuntimeError("expected an idle loaded W7 image")
    engines = {e.name: e for e in (cpu, board)}
    rates = {}
    for engine in engines.values():
        engine.prepare(p)
        size = 128 if engine is cpu else 64
        engine.run(p, 16, 901, first=0)
        probes = [engine.run(p, size, 901 + j, first=0).wall_s for j in range(1, 4)]
        tps = size / median(probes)
        rates[engine.name] = S.Rate(
            engine.name,
            engine.device,
            tps,
            0.0,
            None,
            "warm",
            ddr_wave=16 if engine is board else 0,
            min_s=16 / tps if engine is board else 0.0,
        )
    prof = dict(key=S._key(p), N=p.N, features=list(p.features))
    plans = S.plan(prof, rates, prefs, n)
    report = dict(
        n=n,
        model=name,
        variant=variant,
        rates={k: asdict(r) for k, r in rates.items()},
        predicted={q.label(): q.time_s for q in plans},
        chosen=plans[0].label(),
        trials=[],
    )
    print(name, report["predicted"], flush=True)
    rng = random.Random(377)
    for rep in range(repeat):
        rng.shuffle(plans)
        for q in plans:
            start = perf_counter()
            chunks = S._execute(p, q, rates, engines, prefs, 191021 + rep, {"next": 0}, n, q.engines)
            groups = regroup([part for c in chunks for part in c.parts])
            moments = Moments.merge_all(groups)
            errors = jackknife_se(groups, ["mean", "var"])
            json.dumps(
                [
                    moments.mean.tolist(),
                    moments.var.tolist(),
                    errors["mean"].tolist(),
                    errors["var"].tolist(),
                ],
                allow_nan=False,
            )
            elapsed = perf_counter() - start
            if moments.n != n or set(q.engines) != {c.engine for c in chunks}:
                raise RuntimeError("unexpected split or fallback")
            report["trials"].append(
                dict(
                    rep=rep,
                    label=q.label(),
                    seconds=elapsed,
                    chunks=[dict(engine=c.engine, n=c.n, wall_s=c.wall_s) for c in chunks],
                )
            )
            print(rep, q.label(), round(elapsed, 4), [c.n for c in chunks], flush=True)
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("version", choices=["26", "27"])
    ap.add_argument("folder", type=Path)
    ap.add_argument("--n", type=int, default=512)
    ap.add_argument("--repeat", type=int, default=5)
    args = ap.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    os.environ["SSA_MODEL_CACHE"] = str(args.folder / "dispatch_cache")
    version = images.W7_DDR_GUARD if args.version == "26" else images.W7_DDR_EXT
    for model in ("egfr_net", "BCR"):
        data = measure(model, version, args.n, args.repeat)
        (args.folder / ("dispatch_" + model + ".json")).write_text(json.dumps(data, allow_nan=False))
