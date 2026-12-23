"""Matched 10G W7 sessions. Run with the requested bitstream already loaded."""

import argparse
from dataclasses import replace
import hashlib
import json
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, sleep

import numpy as np


# The hardware instrumentation modules live beside the stage3 board tools.
# ruff: noqa: E402
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "stage3")]
from ssafpga import Model, Session, Preferences, StopRule, images, ddr, net, w7, supervise as S
from ssafpga.gpp import GPP3323
from study.w7_pair import window
from net_power import PowerLog
from run_w7_ddr import validate
import pwr

HORIZON = {"egfr_net": 1.0, "BCR": 0.1, "fceri_gamma2": 100.0}


def source(name):
    path = ROOT / "third_party" / "catalyst_models" / (name + ".net")
    manifest = json.loads((path.parents[1] / "MANIFEST.json").read_text())
    if hashlib.sha256(path.read_bytes()).hexdigest() != manifest["files"]["catalyst_models/" + path.name]:
        raise ValueError(path)
    return path


def call(session, seed, n, variant, audit=None):
    start = perf_counter()
    r = session.run(seed)
    payload = json.dumps(r.to_json(), default=float, allow_nan=False)
    elapsed = perf_counter() - start
    (c,) = r.chunks
    info = c["w7"]
    assert r.n == n and c["work"] > 0 and info["image_id"] == images.RELEASES[variant]
    if audit is not None:
        audit.update(mean=r.stats["mean"], var=r.stats["var"], seed=c["seed"])
    return dict(
        seed=seed,
        events=c["work"],
        seconds=elapsed,
        bytes=len(payload),
        moments_hash=hashlib.sha256(
            np.asarray([r.stats[k] for k in ("mean", "var")], "<f8").tobytes()
        ).hexdigest(),
        info=info,
    )


def reference(program, seed, directory):
    if directory:
        directory.mkdir(parents=True, exist_ok=True)
        cmd = program.command(seed, 16, program.pins)
        key = hashlib.sha256(json.dumps(cmd).encode()).hexdigest()
        path = directory / (key + ".json")
        if path.is_file():
            return json.loads(path.read_text())
    result = program.lane.run(16, seed, deferred=True, timeout=900)
    if directory:
        path.write_text(json.dumps(result))
    return result


def check(link, program, refs, switch=False):
    ddr.upload(link, program)
    checks = []
    trials = [(program, 8011), (program, 8101)]
    if switch:
        alternate = replace(program, bounds="legacy" if program.policy == "sparse" else "sparse")
        trials.extend([(alternate, 8011), (alternate, 8101), (program, 8011)])
    for job, seed in trials:
        row, flat = ddr.run(link, job, seed, 16, program.pins)
        validate(row, flat, reference(job, seed, refs), program.sizes)
        if checks and row["bounds"] != checks[-1]["bounds"] and (row["warm_tables"] or row["reused_list"]):
            raise RuntimeError("stale tables after policy change")
        row["seed"] = seed
        checks.append(row)
        print("reference", seed, row["checked"], row["events"], flush=True)
    return checks


def bench(args, variant, link, name):
    path = source(name)
    t = args.horizon or HORIZON[name]
    model = Model.load(path)
    netw = model.network
    # Each dot-separated part of a complex contributes one molecule.
    weights = [x.count(".") + 1 for x in netw.species]

    def count(side):
        return sum(weights[i] * v for i, v in side.items())

    assert all(count(r.products) == count(r.reactants) for r in netw.reactions)
    bound = float(np.dot(weights, netw.x0))
    out = dict(
        image=link.info(),
        pl_hz=w7.pl_hz(variant),
        model=name,
        T=t,
        n=args.n,
        bound=bound,
        windows=[],
        batching=not args.single and variant in images.EXTENDED_IMAGES,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
    )

    def save():
        dest = args.folder / (name + ".json")
        dest.write_text(json.dumps(out, allow_nan=False, default=float))

    def mark():
        return ddr.submit(link, [ddr.THERMAL, 0, 0, 0]).start_ticks

    def measure(rep):
        before = mark()
        start = perf_counter()
        calls = []
        if rep < 0:
            sleep(2.5)
        else:
            while perf_counter() - start < 1.45:
                calls.append(call(session, 11000 + 100 * rep + len(calls), args.n, variant))
        end = perf_counter()
        after = mark()
        events = sum(c["events"] for c in calls)
        w = window(meter, start, end, events)
        w.pop("board_meter", None)
        w.update(ticks=[before, after], calls=calls, rep=rep)
        out["windows"].append(w)
        print(
            name,
            rep,
            len(calls),
            round(events / (end - start) / 1e6, 3),
            "Mev/s",
            round(w["board_W"], 3),
            "W",
            flush=True,
        )
        save()

    prefs = Preferences(
        n=args.n,
        devices=("board",),
        board_image="loaded",
        threads=20,
        order=2,
        metering="off",
        stopping=StopRule(1.0, batch=args.n, bounds=(0.0, bound)),
    )
    with TemporaryDirectory() as tmp:
        # Each model starts with empty host model and residency caches.
        # Never modify a user's cached profiles or supervisor history.
        os.environ["SSA_MODEL_CACHE"] = str(Path(tmp) / "cache")
        S.LOG = Path(tmp) / "run.jsonl"
        start = perf_counter()
        session = Session(path, t, prefs)
        try:
            audit = {} if args.audit_first else None
            out["first"] = call(session, 8011 if args.audit_first else 7001, args.n, variant, audit)
            out["file_to_json_s"] = perf_counter() - start
            print(name, "first", out["file_to_json_s"], out["first"]["info"], flush=True)
            save()
            if args.audit_first:
                program = ddr.compile_model(model, t, variant=variant)
                ref = reference(program, audit["seed"], args.refs)
                samples = np.asarray(ref["final"], dtype=float)
                for field in ("events", "candidates"):
                    assert ref[field] == out["first"]["info"][field]
                np.testing.assert_allclose(audit["mean"], samples.mean(axis=0), atol=1e-12, rtol=1e-12)
                np.testing.assert_allclose(audit["var"], samples.var(axis=0, ddof=1), atol=1e-12, rtol=1e-12)
                out["first_reference"] = dict(
                    seed=audit["seed"],
                    events=ref["events"],
                    candidates=ref["candidates"],
                    species=samples.shape[1],
                )
                print("first reference", out["first_reference"], flush=True)
                save()
            if args.check or args.switch_check:
                out["checks"] = check(link, ddr.compile_model(model, t, variant=variant), args.refs,
                                      args.switch_check)
                save()
                call(session, 7001, args.n, variant)
            if not args.repeat:
                return
            logger = PowerLog(period_us=20000)
            logger.start()
            try:
                with GPP3323(args.port) as meter:
                    sleep(1)
                    measure(-1)
                    for j in range(args.repeat):
                        sleep(0.45)
                        measure(j)
                    measure(-2)
            finally:
                records, modes, ctl = logger.stop()
                out["logger"] = dict(records=records, modes=modes, ctl=ctl)
                save()
            if (
                ctl["status"] != pwr.ST_DONE
                or ctl["err"]
                or ctl["sweeps_failed"]
                or not 0 < len(records) == ctl["seq"] < ctl["ring_n"]
                or any(x[1] != i for i, x in enumerate(records))
            ):
                raise RuntimeError(ctl)
            for w in out["windows"]:
                a, b = w["ticks"]
                rail = w["rail"] = pwr.window(records, modes, a, b)
                dt = (b - a) / ctl["timer_hz"]
                if (
                    rail["bad_records"]
                    or abs(dt - w["board_window_s"]) > 0.01
                    or abs(rail["records"] - dt / 0.02) > 2
                ):
                    raise RuntimeError(rail)
                if w["calls"]:
                    w["core_nJ"] = rail["VCCINT"]["w"] * dt * 1e9 / w["board_events"]
            save()
        finally:
            session.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("version", choices=["26", "27", "28"])
    parser.add_argument("folder", type=Path)
    parser.add_argument("models", nargs="+", choices=list(HORIZON))
    parser.add_argument("--n", type=int, default=256)
    parser.add_argument("--horizon", type=float)
    parser.add_argument("--port", default="COM4")
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--switch-check", action="store_true", help="test both policies on one v28 upload")
    parser.add_argument("--audit-first", action="store_true", help="audit a 16-stream first call against C")
    parser.add_argument("--refs", type=Path, help="optional cache of native C comparisons keyed by launch")
    parser.add_argument("--single", action="store_true", help="disable ARM batching, keep encoding")
    args = parser.parse_args()
    if args.switch_check and args.version != "28":
        parser.error("--switch-check requires v28")
    if args.audit_first and args.n != 16:
        parser.error("--audit-first requires --n 16")
    if args.single:
        ddr.run_groups = lambda link, program, seed, remaining, first: [
            ddr.run(link, program, seed, min(16, remaining), first=first)
        ]
    args.folder.mkdir(exist_ok=True, parents=True)
    variant = {"26": images.W7_DDR_GUARD, "27": images.W7_DDR_EXT, "28": images.W7_DDR_SPARSE}[args.version]
    link = net.Link()
    try:
        ddr.require_idle(link, variant)
        print("10G", link.info(), flush=True)
        for name in args.models:
            bench(args, variant, link, name)
    finally:
        link.close()


if __name__ == "__main__":
    main()
