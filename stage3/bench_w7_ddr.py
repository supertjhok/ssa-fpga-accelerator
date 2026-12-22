"""Measure the resident DDR path from model file to result, including cache misses.

Each experiment uses a private host cache. The first trial stages the model
unconditionally. Check C outside each timer. No image switch in these times.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile
import time
from statistics import median

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ssafpga import Model, Preferences, Session, ddr, images, net, run, supervise, w7
from stage3.run_w7_ddr import validate
from study.run_netstat import resolve


def moments(values):
    return dict(mean=values.mean(axis=0).tolist(), var=values.var(axis=0, ddof=1).tolist())


def measure(link, args, variant):
    auto = variant in images.AUTO_DDR_IMAGES
    path = resolve(args.model)
    trials = []
    oracle = None
    for i in range(args.repeats+1):
        start = time.perf_counter()
        model = Model.load(path)
        parsed = time.perf_counter()
        program = ddr.compile_model(model, args.T, args.capacity, variant)
        decision = program.residency(args.slots) if auto else dict(source="fixed", pins=program.pins)
        pins = program.pins[:args.pin_count] if args.fixed else decision["pins"]
        compiled = time.perf_counter()
        upload = None
        if not i or not auto:
            upload = ddr.upload(link, program)
        try:
            row, final = ddr.run(link, program, args.seed, args.slots, pins)
        except ddr.StaleModel:
            upload = ddr.upload(link, program)
            row, final = ddr.run(link, program, args.seed, args.slots, pins)
        if auto and not args.fixed:
            ddr.ddr_cache.learn(program, args.slots, row["selections"], pins, row["cold_refreshes"])
        counts = np.asarray(final).reshape(args.slots, -1)
        json.dumps(moments(counts), allow_nan=False)
        elapsed = time.perf_counter()-start
        if i==0:
            oracle = program.lane.run(args.slots, args.seed, deferred=True)
            ticket = program.ticket
        if program.ticket != ticket:
            raise ValueError("payload changed")
        validate(row, final, oracle, program.sizes)
        trials.append(dict(parse_s=parsed-start, compile_s=compiled-parsed, cache=program.cache_status,
                           decision="fixed" if args.fixed else decision["source"], upload=upload,
                           end_to_end_s=elapsed, end_to_end_events_s=row["events"]/elapsed, **row))
        print(i, program.cache_status, pins, row["misses"], "misses",
              round(row["run_s"],6), round(row["wall_s"],6), round(elapsed,6), flush=True)
    return trials


def public_api(link, args, variant):
    """Same measurement including eligibility, planning, power baseline and full JSON."""
    if args.capacity!=4096 or args.slots!=16 or args.fixed:
        raise ValueError("supervisor chooses its own DDR geometry and residency")
    path = resolve(args.model)
    trials = []
    oracle = session = None
    prefs = Preferences(devices=("board",), n=16, order=2, threads=2, metering=args.metering)
    for i in range(args.repeats+1):
        start = time.perf_counter()
        if args.session:
            if session is None:
                session = Session(path, args.T, prefs)
        else:
            model = Model.load(path)
        parsed = time.perf_counter()
        result = (session.run(seed=args.seed) if args.session else
                  run(model, T=args.T, prefs=prefs, seed=args.seed, verbose=False))
        json.dumps(result.to_json(), default=float)
        elapsed = time.perf_counter()-start
        chunk, = result.chunks
        info = chunk["w7"]
        if info["image_id"] != images.RELEASES[variant] or info["programmed"]:
            raise RuntimeError("expected resident release")
        if i==0:
            program = ddr.compile_model(Model.load(path),args.T,4096,variant)
            oracle = program.lane.run(16,args.seed,deferred=True)
            reference = moments(np.array(oracle["final"]))
        if chunk["work"] != oracle["events"] or info["hits"]+info["misses"] != oracle["candidates"]:
            raise RuntimeError("event or proposal count mismatch")
        differences = {}
        for name in ("mean","var"):
            measured = result.at()["stats"][name]
            np.testing.assert_allclose(measured, reference[name], atol=1e-7, rtol=1e-11)
            differences[name] = float(np.max(np.abs(measured-reference[name])))
        trials.append(dict(parse_s=parsed-start, meter_s=result.profile["meter_s"],
                           baseline=result.profile["baseline"], baseline_age_s=result.profile["baseline_age_s"],
                           analysis_s=result.profile["analysis_s"],
                           setup_s=result.profile["setup_s"], production_s=result.wall_s,
                           max_error=differences, events=chunk["work"], end_to_end_s=elapsed,
                           end_to_end_events_s=chunk["work"]/elapsed, **info))
        print(i, info["pins"], info["upload_s"], result.wall_s, elapsed, flush=True)
    return trials


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default="BCR")
    ap.add_argument("--T", type=float, default=.1)
    ap.add_argument("--capacity", type=int, default=4096)
    ap.add_argument("--seed", type=int, default=73)
    ap.add_argument("--slots", type=int, default=16)
    ap.add_argument("--repeats", type=int, default=4)
    releases = ap.add_mutually_exclusive_group()
    releases.add_argument("--wide", action="store_true", help="v18 extended DDR and concurrent cold search")
    releases.add_argument("--flow", action="store_true", help="v17 continuous issue")
    releases.add_argument("--pipe", action="store_true", help="v16 pipelined PL DDR3")
    releases.add_argument("--mig", action="store_true", help="v15 PL DDR3")
    releases.add_argument("--hp", action="store_true", help="v14 direct DDR over HP0")
    releases.add_argument("--v12", action="store_true")
    ap.add_argument("--supervisor", action="store_true")
    ap.add_argument("--session", action="store_true", help="reuse a supervisor model snapshot")
    ap.add_argument("--metering", choices=("cached", "fresh", "off"), default="cached")
    residency = ap.add_mutually_exclusive_group()
    residency.add_argument("--pin-count", type=int, choices=range(6), help="force the top N resident blocks")
    residency.add_argument("--fixed", action="store_true", help="use every available bank even after learning")
    ap.add_argument("--output", required=True, type=Path)
    args = ap.parse_args()
    args.supervisor |= args.session
    if args.metering!="cached" and not args.supervisor:
        ap.error("--metering needs --supervisor or --session")
    if args.repeats<1 or not 2<=args.slots<=16:
        ap.error("expected repeats >= 1 and 2..16 slots")
    if args.pin_count==5 and not (args.pipe or args.flow or args.wide):
        ap.error("five resident blocks require --pipe, --flow or --wide")
    if args.pin_count is not None:
        args.fixed = True
    variant = (images.W7_DDR_WIDE if args.wide else images.W7_DDR_FLOW if args.flow else images.W7_DDR_PIPE if args.pipe else images.W7_DDR_MIG if args.mig else images.W7_DDR_HP if args.hp else
               images.W7_DDR_PL if args.v12 else images.W7_DDR_AUTO)
    link = net.Link()
    try:
        ddr.require_idle(link,variant)
        # Compare the requested resident release even if a newer one is
        # installed. Limit selection only in this benchmark process.
        w7.DDR_IMAGES = (variant,)
        with tempfile.TemporaryDirectory() as tmp:
            os.environ["SSA_MODEL_CACHE"] = tmp
            supervise.LOG = Path(tmp)/"rates.jsonl"
            trials = (public_api if args.supervisor else measure)(link,args,variant)
        ddr.require_idle(link,variant)
    finally:
        link.close()
    repeated = median(t["end_to_end_s"] for t in trials[1:])
    output = dict(model=args.model, T=args.T, slots=args.slots, seed=args.seed, capacity=args.capacity,
                  image=variant, transport="10G UDP", supervisor=args.supervisor, fixed=args.fixed, pin_count=args.pin_count,
                  session=args.session, metering=args.metering if args.supervisor else None,
                  first_s=trials[0]["end_to_end_s"], repeat_median_s=repeated,
                  repeat_events_s=trials[0]["events"]/repeated, trials=trials)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    print("first", output["first_s"], "median repeat", repeated, "events/s", output["repeat_events_s"])


if __name__ == "__main__":
    main()
