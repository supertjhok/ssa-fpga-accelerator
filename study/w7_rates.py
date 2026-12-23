"""Meter W7 parameter sweeps over 10G with a frozen channel permutation."""
import argparse
from dataclasses import replace
import json
import os
from pathlib import Path
from statistics import median
import sys
import tempfile
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ssafpga import Model, Preferences, Session, ddr, gpp, images, net, resident, supervise, w7
from stage3.bench_w7_ddr import moments
from stage3.run_w7_ddr import validate
from study.w7_pair import MODELS, SERIES, audit_window, release, window

# Exercise both resident and spilled records. The last point restores the
# original rates, which must recover the original populations and tag.
POINTS = [{0: .4}, {61439: .7}, {0: .0005}, {61439: .0005}]


def check_batches(version=22):
    """Check mixed rate changes spanning RAM banks against a fresh C compile."""
    from ssa_model.lane_b import LaneB
    from study.run_netstat import resolve
    variant = release(version)
    link = net.Link()
    try:
        report = dict(transport="10G UDP", board=resident.verify_idle(link, variant), cases=[])
        cases = [("BCR", .1), ("mixed", .05), ("stride60", .04)]
        if version >= 25:
            cases.append(("escape60", .04))
        for name, horizon in cases:
            path = resolve(name) if name == "BCR" else ROOT/MODELS/f"{name}.net"
            m = Model.load(path)
            p = ddr.compile_model(m, horizon, variant=variant, cache=False)
            ddr.upload(link, p)
            ddr.run(link, p, 73, 16, p.pins)
            changes = {}
            for j in sorted({0, 17, 4095, 4096, 24575, 24576, 24577, len(p.order)-1}):
                if j < len(p.order):
                    i = p.order[j]
                    r = m.network.reactions[i]
                    r.c *= .75 if j%2 else 1.5
                    changes[i] = r
            q = p.reprice(changes)
            fresh = LaneB.compile(m.network, horizon)
            fresh.channels = [fresh.channels[j] for j in p.order]
            if q.lane.channels != fresh.channels:
                raise ValueError("recompiled rates disagree")
            upload = ddr.upload(link, q)
            if not upload.get("rates"):
                raise ValueError("expected an incremental update")
            case = dict(model=name, T=horizon, order=p.plan["chosen"], ticket=q.ticket,
                        upload=upload, runs=[])
            for slots, pins in ((16,p.pins), (9,[]), (16,p.pins[::-1])):
                ref = fresh.run(slots, 89, deferred=True)
                row, final = ddr.run(link, q, 89, slots, pins)
                validate(row, final, ref, q.sizes)
                case["runs"].append(dict(slots=slots, seed=89, **row))
            report["cases"].append(case)
            print("PASS", name, upload["rates"], "rate edits, three launches")
        ddr.require_idle(link, variant)
        return report
    finally:
        link.close()


def measure(version, port, cycles):
    variant = release(version)
    w7.DDR_IMAGES = (variant,)
    link = net.Link()
    try:
        info = resident.verify_idle(link, variant)
        path = ROOT/MODELS/"decay60.net"
        model = Model.load(path)
        base = ddr.compile_model(model, .02, variant=variant)
        program = base
        refs = []
        checks = []
        for point in POINTS:
            program = program.reprice({i: replace(model.network.reactions[i], c=c) for i,c in point.items()})
            ref = program.lane.run(16, 73, deferred=True)
            refs.append((ref["events"], ref["candidates"], moments(np.array(ref["final"]))))
            checks.append((program, ref))
        if program.identity != base.identity:
            raise RuntimeError("failed to recover base model")
        ddr.upload(link, base)
        row, final = ddr.run(link, base, 73, 16, base.pins)
        validate(row, final, checks[-1][1], base.sizes)
        audit = []
        for p, ref in checks:
            upload = ddr.upload(link, p)
            if version >= 22 and upload.get("rates") != 1:
                raise RuntimeError("missed rate delta")
            row, final = ddr.run(link, p, 73, 16, base.pins)
            validate(row, final, ref, p.sizes)
            audit.append(dict(upload=upload, ticket=p.ticket, **row))
        # Verify whole-model fallback on an unexpected predecessor.
        if version >= 22:
            upload = ddr.upload(link, checks[1][0])
            if upload.get("rates"):
                raise RuntimeError("accepted a stale predecessor")
            row, final = ddr.run(link, checks[1][0], 73, 16, base.pins)
            validate(row, final, checks[1][1], base.sizes)
        # Give both sessions the same initial board state.
        ddr.upload(link, base)
        ddr.run(link, base, 73, 16, base.pins)
    finally:
        link.close()
    prefs = Preferences(devices=("board",), n=16, order=2, threads=2, metering="off")
    trials = []
    with Session(path, .02, prefs) as session, gpp.GPP3323(port) as meter:
        session.run(seed=73)
        for _ in range(3):
            rows = []
            results = []
            start = perf_counter()
            for _ in range(cycles):
                for point in POINTS:
                    t = perf_counter()
                    session.update_rates(point)
                    r = session.run(seed=73)
                    json.dumps(r.to_json(), allow_nan=False, default=float)
                    results.append((r, perf_counter()-t))
            end = perf_counter()
            for i, (result, elapsed) in enumerate(results):
                chunk, = result.chunks
                w = chunk["w7"]
                events, candidates, reference = refs[i % len(POINTS)]
                if (w["image_id"] != images.RELEASES[variant] or w["programmed"] or
                        chunk["work"] != events or w["hits"]+w["misses"] != candidates):
                    raise RuntimeError("unexpected image or work count")
                for key in ("mean", "var"):
                    np.testing.assert_allclose(result.at()["stats"][key], reference[key], atol=1e-7, rtol=1e-11)
                rows.append(dict(events=events, candidates=candidates, end_to_end_s=elapsed,
                                 **{k:w[k] for k in ("upload_s", "uploads", "load_s", "pins",
                                                     "run_s", "warm_tables", "dram")}))
            power = window(meter, start, end, sum(r["events"] for r in rows))
            power["board_meter"] = ",".join(field for field in power["board_meter"].split(",")
                                           if not field.startswith("SN:"))
            trials.append(dict(rows=rows, end_to_end_s=end-start, **power))
            print(version, round((end-start)/len(rows)*1000, 3), "ms per point",
                  round(power["board_J_per_event"]*1e9, 2), "nJ/event", flush=True)
    return dict(version=version, board=info, transport="10G UDP", points=POINTS, cycles=cycles,
                model=path.stem, n=16, T=.02, seed=73, audit=audit, trials=trials)


def compare(folder, series="burst"):
    reference = None
    for v in SERIES[series]:
        d = json.loads((folder/f"w7_{series}_{v}_rates.json").read_text())
        if (d["version"] != v or d["board"]["image_id"] != images.RELEASES[release(v)] or
                len(d["trials"]) != 3 or len(d["audit"]) != len(POINTS)):
            raise ValueError("missing or wrong release")
        for trial in d["trials"]:
            audit_window(trial)
            if (len(trial["rows"]) != d["cycles"]*len(POINTS) or
                    trial["board_events"] != sum(r["events"] for r in trial["rows"])):
                raise ValueError("incorrect energy denominator")
            for i, r in enumerate(trial["rows"]):
                ref = d["audit"][i%len(POINTS)]
                upload, = r["uploads"]
                if upload["words"] != ref["upload"]["words"] or (v >= 22 and upload.get("rates") != 1):
                    raise ValueError("unexpected rate upload")
                if not ref["checked"] or any(ref[k] != r[k] for k in ("events","candidates")):
                    raise ValueError("incorrect sweep point")
        keys = ("points", "cycles", "model", "n", "T", "seed")
        match = ([d[k] for k in keys], [(p["ticket"], p["events"], p["candidates"]) for p in d["audit"]])
        if reference is not None and match != reference:
            raise ValueError("sweep inputs differ")
        reference = match
        print(v, median(t["end_to_end_s"]/len(t["rows"]) for t in d["trials"])*1e3, "ms",
              median(t["board_J_per_event"] for t in d["trials"])*1e9, "nJ/event",
              median(t["board_events"]/t["board_window_s"] for t in d["trials"])/1e6, "M/s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", nargs="?", type=Path, default=ROOT/"study/results")
    ap.add_argument("--series", choices=("burst", "ii2", "window", "compact", "guard"), default="burst")
    operation = ap.add_mutually_exclusive_group()
    operation.add_argument("--measure", choices=(21,22,23,24,25,26), type=int)
    operation.add_argument("--check-batches", action="store_true")
    ap.add_argument("--board-meter", default="auto")
    ap.add_argument("--cycles", type=int, default=10)
    args = ap.parse_args()
    if args.measure and args.measure not in SERIES[args.series]:
        ap.error("selected version is outside the requested series")
    if args.check_batches:
        from stage3.w7_memory_cases import generate
        generate(ROOT/MODELS)
        args.folder.mkdir(parents=True, exist_ok=True)
        version = SERIES[args.series][-1]
        (args.folder/f"w7_{args.series}_{version}_batches.json").write_text(
            json.dumps(check_batches(version), allow_nan=False)+"\n")
    elif args.measure:
        if args.cycles < 1:
            ap.error("expected a positive cycle count")
        from stage3.w7_memory_cases import generate
        generate(ROOT/MODELS)
        args.folder.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory() as tmp:
            supervise.LOG = Path(tmp)/"rates.jsonl"
            os.environ["SSA_MODEL_CACHE"] = tmp
            report = measure(args.measure, args.board_meter, args.cycles)
        (args.folder/f"w7_{args.series}_{args.measure}_rates.json").write_text(json.dumps(report, allow_nan=False)+"\n")
    else:
        compare(args.folder, args.series)
