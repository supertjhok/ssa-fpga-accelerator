"""Probe existing builds for system v19, without changing supervisor routing.

python -m study.v19_ports          # CPU and CUDA
python -m study.v19_ports --board  # idle W7 v21 only, stages scratch models over 10G
"""
import argparse
import json
from pathlib import Path
from statistics import median
from time import perf_counter
from unittest.mock import patch

import numpy as np

from ssafpga import Model, Preferences, StopRule, mfk_hybrid, supervise
from ssafpga.engines import BATCHES, DmGpu, MfkSsa, Problem, RssaCpu
from ssafpga.moments import Moments
from study.v19_supervisor import competition

ROOT = Path(__file__).resolve().parents[1]
TIMES = (.4, 1.)
SEED = 23


def direct(engine, p, n, seed):
    # Use the double IR implementation even at a single time.
    if engine.device == "gpu":
        c = engine._run_ir(p, n, seed, 120)
        if c.info["mode"] != "exact" or c.info["unbounded"]:
            raise RuntimeError("expected exact IR kernel")
        return c
    return engine.run(p, n, seed, threads=20)


def timed(engine, p, n):
    calls, inner = [], []
    for _ in range(3):
        start = perf_counter()
        c = direct(engine, p, n, 49)
        calls.append(perf_counter() - start)
        if c.mom.n != n:
            raise RuntimeError("incomplete ensemble")
        if engine.device == "gpu":
            inner.append(c.info["sim_wall_s"])
    result = dict(engine=c.engine, n=n, calls_s=calls, median_s=median(calls), events=int(c.work))
    if inner:
        result.update(gpu=c.info["gpu"], cuda_loop_s=inner)
    return c, result


def stopping(p, fetch, cap, batch, atol):
    rule = StopRule(atol=atol, batch=batch)
    d = rule.design(p, p.species, cap)
    total = Moments.empty(d["cells"])
    start = perf_counter()
    for i, target in enumerate(d["targets"]):
        m = fetch(int(total.n), target - int(total.n), i)
        total = total.merge(m)
        if rule.observe(d, total):
            break
    d.update(elapsed_s=perf_counter()-start, n=int(total.n), mean=total.mean.tolist())
    return d


def decay():
    return Problem(Model.load(ROOT / "stage1/tests/models/decay.net"), 1.)


def cases(fetch):
    p = decay()
    return [stopping(p, fetch, 8192, 256, .3), stopping(p, fetch, 75, 32, .001)]


def host():
    rows, flow_counts = [], []
    for x in (128, 100000):
        for times in (TIMES, (1.,)):
            p = Problem(competition(x), 1., times=times)
            with patch.object(mfk_hybrid, "_flow", wraps=mfk_hybrid._flow) as flow:
                hybrid = MfkSsa().run(p, 2048, SEED)
                flow_counts.append(dict(initial=x, times=times, exponentials=flow.call_count,
                                        steps=hybrid.info["mfk_steps"], repartitions=hybrid.info["repartitions"]))
            sizes = [1000, 2048] if x == 128 else [1000, 2048, 8192]
            for n in (sizes if times == TIMES else [1000]):
                for engine in (RssaCpu(), DmGpu()):
                    c, row = timed(engine, p, n)
                    row.update(initial=x, times=times)
                    if n == 1000:
                        validation(row, hybrid, c.parts, times)
                    rows.append(row)

    def exact(engine):
        def fetch(first, count, look):
            seed = SEED * 1_000_003 + look * 7919 + 1
            return direct(engine, p, count, seed).mom
        return fetch

    p = decay()
    return dict(flow_counts=flow_counts, exact_seed=49, threads=20, hybrid_seed=SEED, hybrid_n=2048,
                competition=rows, decay_seed=SEED, decay={e.name: cases(exact(e)) for e in (RssaCpu(), DmGpu())})


def validation(row, hybrid, parts, times):
    prefs = Preferences(order=2, accuracy=.4, n=2048)
    check = supervise._bias_check(hybrid.parts, parts, prefs, hybrid.engine, times)
    row.update(validation=check["status"], worst=check["worst"], upper=check["worst_upper"])


def board():
    from ssafpga import ddr, images, net, w7

    variant = images.W7_DDR_QUAD
    link = net.Link()
    audits = []
    try:
        ddr.require_idle(link, variant)
        report = dict(image=hex(link.info()["image_id"]), server=link.words(net.A_VERSION, 1)[0],
                      transport="10G", decay_seed=SEED, exact_seed=49, hybrid_seed=SEED, hybrid_n=2048, experiments=[])
        for model, n in ((decay().model, None), (competition(128), 1000), (competition(100000), 1000)):
            seed = SEED if n is None else 49
            program = ddr.compile_model(model, 1., variant=variant, cache=False)
            upload = ddr.upload(link, program)
            record = dict(initial=program.lane.initial, upload=upload, jobs=0, events=0,
                          retries=0, recalibrations=0, tail_sizes=[])
            report["experiments"].append(record)

            def fetch(first, count, look):
                samples = []
                for offset in range(0, count, 16):
                    slots = min(count-offset, 16)
                    start = first + offset
                    row, final = ddr.run(link, program, seed, slots, program.pins, first=start)
                    record["jobs"] += 1
                    record["events"] += row["events"]
                    record["retries"] += row["udp"]["retries"]
                    record["recalibrations"] += int(row["recalibrated"])
                    if slots != 16:
                        record["tail_sizes"].append(slots)
                    x = np.asarray(final).reshape(slots, len(program.lane.initial))
                    if len(program.lane.initial) == 3 and not np.all(x @ [1, 1, 2] == program.lane.initial[0]):
                        raise RuntimeError("conservation failure")
                    audits.append((program.lane, start, slots, x, row["events"], seed))
                    samples.append(x)
                return np.concatenate(samples)

            if n is None:
                record["stopping"] = cases(lambda *args: Moments.from_samples(fetch(*args)))
            else:
                calls = []
                for _ in range(3):
                    start = perf_counter()
                    X = fetch(0, n, 0)
                    parts = [Moments.from_samples(X[i::BATCHES]) for i in range(BATCHES)]
                    calls.append(perf_counter()-start)
                m = Moments.merge_all(parts)
                record.update(n=n, calls_s=calls, median_s=median(calls), mean=m.mean.tolist(), var=m.var.tolist())
                # A separate terminal-only experiment, with its own hybrid schedule.
                hybrid = MfkSsa().run(Problem(model, 1.), 2048, SEED)
                validation(record, hybrid, parts, (1.,))
        if not w7.idle(link):
            raise RuntimeError("board still busy")
    finally:
        link.close()

    # Exclude the separate bit-exact oracle from the measured path.
    for lane, first, slots, x, events, seed in audits:
        ref = lane.run(slots, seed, first=first, deferred=True)
        np.testing.assert_array_equal(x, ref["final"])
        if events != ref["events"]:
            raise RuntimeError("W7 event count differs from C")
    report.update(checked_jobs=len(audits), checked_trajectories=sum(a[2] for a in audits))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--board", action="store_true")
    args = parser.parse_args()
    print(json.dumps(board() if args.board else host(), indent=2, allow_nan=False))
