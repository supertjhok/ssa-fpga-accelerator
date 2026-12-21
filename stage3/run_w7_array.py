"""Compare active W7 lane counts on identical 64-stream groups over 10G."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stage3.run_w7 import LaneB, Model, check, images, net, resolve, w7


def validate(link, lane, seed, refs, groups, offset, width, private, **opts):
    row, counts = w7.run_array(link, lane, seed, offset*w7.SLOTS, groups, width=width, private=private, **opts)
    size = w7.SLOTS * len(lane.initial)
    for i, page in enumerate(row["pages"]):
        try:
            check(page, counts[i*size:(i+1)*size], refs[offset+i])
        except RuntimeError as exc:
            raise RuntimeError(f"lane {i}, first stream {page['first']}: {exc}") from exc
    return row


def reference(lane, seed, count=4):
    with ThreadPoolExecutor(min(count, 6)) as pool:
        return list(pool.map(lambda i: lane.run(seed=seed, first=w7.SLOTS*i, deferred=True),
                             range(count)))


def check_server(link, width=4, private=False, **opts):
    from bngnet import Network, Reaction
    zero = Reaction({}, {0: 1}, 0., 0., "0")
    high = Reaction({0: 2, 511: 2}, {2: 1, 510: 1}, .125, .125, ".125")
    wide = LaneB.compile(Network("wide", list(map(str, range(512))), [4]*512,
                                 [zero]*4095+[high], {}), 1.)
    matched = []
    refs = reference(wide, 29, width)
    for groups in (width, 1, *range(width-1, 1, -1)):
        row = validate(link, wide, 29, refs, groups, 0, width, private, **opts)
        matched.append(dict(groups=groups, events=row["events"], counts_checked=groups*512*64))
    # Previous model pages must be inaccessible once a new model starts.
    def reject(words, code):
        bad = net.run_job(link, words, cb=24, batches=1, timeout=3)
        if bad.status != net.ST_ERROR or bad.err[0] != code or bad.out:
            raise RuntimeError(f"expected error {code}, got {bad.status} {bad.err}")

    reject([w7.FETCH, 0, 1], 14)
    reject([1, 1, 80, 1, 0, width+1], 1)
    source = Reaction({}, {0: 1}, 2.**23, 2.**23, "birth")
    sink = Reaction({0: 1}, {}, 3.*2**21, 3.*2**21, "death")
    overflow = LaneB.compile(Network("overflow", ["x"], [0], [source, sink], {}), 1e-6)
    autonomous = opts.get("variant") == images.W7_AUTO and not opts.get("arm_service")
    reject(w7._encode(overflow, 29, 0, width | (256 if autonomous else 0), width), 13)
    dense = Reaction({i: 1 for i in range(4)}, {}, .00025, .00025, ".00025")
    full = LaneB.compile(Network("dense", list("abcd"), [2]*4, [dense]*4096, {}), 1.)
    row = validate(link, full, 29, reference(full, 29, width), width, 0, width, private, **opts)
    if any(p["edges"] != 16384 or p["recomputed"] < 16384 for p in row["pages"]):
        raise RuntimeError("missing dependency updates")
    print("PASS 512 x 4096, lane masks, stale page, bad width, overflow and 16384-edge recovery")
    return dict(wide=matched, rejected=["stale page", "bad width", "overflow"],
                recovery_events=row["events"], edges_per_lane=16384)


def batch(link, lane, seed, refs, groups, width=4, private=False, **opts):
    if len(refs) % groups:
        raise ValueError("comparison requires whole waves")
    waves = [validate(link, lane, seed, refs, groups, offset, width, private, **opts)
             for offset in range(0, len(refs), groups)]
    totals = {key: sum(row[key] for row in waves) for key in
              ("events", "candidates", "barriers", "species_scans", "recomputed",
               "load_s", "run_s", "wall_s", "job_s", "service_s", "servicing_s",
               "scan_s", "repair_s", "drain_s")}
    for kind in ("run", "job", "wall"):
        totals[kind+"_events_s"] = totals["events"]/totals[kind+"_s"]
    pauses = totals["barriers"]
    totals["mean_pause_us"] = 1e6*totals["service_s"]/pauses if pauses else None
    totals["arm_service_fraction"] = totals["servicing_s"]/totals["run_s"]
    totals["requests"] = sum(w["udp"]["requests"] for w in waves)
    totals["retries"] = sum(w["udp"]["retries"] for w in waves)
    return dict(lanes=groups, waves=waves, **totals)


def summary(rows):
    means = {}
    for width in sorted({r["lanes"] for r in rows}):
        group = [r for r in rows if r["lanes"] == width]
        data = {k: mean(r[k] for r in group) for k in group[0]
                if k not in ("lanes", "waves") and group[0][k] is not None}
        means[width] = data
        for kind in ("run", "wall"):
            data[kind+"_median_events_s"] = median(r[kind+"_events_s"] for r in group)
            base = means[min(means)][kind+"_events_s"]
            if base:
                data[kind+"_speedup"] = data[kind+"_events_s"]/base
    return means


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default="egfr_net")
    ap.add_argument("--T", type=float, default=10.)
    ap.add_argument("--seed", type=int, default=73)
    ap.add_argument("--repeats", type=int, default=4)
    ap.add_argument("--five", choices=("private", "shared", "auto"))
    ap.add_argument("--arm-service", action="store_true", help="run the v9 pause handler on v10")
    ap.add_argument("--paired-service", action="store_true",
                    help="time both pause handlers on v10, reversing their order each repeat")
    ap.add_argument("--active", nargs="+", type=int, help="override active counts for a fixed-work comparison")
    ap.add_argument("--groups", type=int, help="number of 64-stream groups per ensemble across images")
    ap.add_argument("--load", action="store_true")
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--check-server", action="store_true")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.repeats < 1 or (args.archive and not args.load):
        ap.error("use positive repeats and --load with --archive")
    width, private = (5 if args.five else 4), args.five == "private"
    variant = images.W7_AUTO if args.five == "auto" else None
    if args.arm_service and (not variant or args.archive):
        ap.error("use --arm-service on a tested --five auto image without --archive")
    if args.paired_service and (not variant or args.arm_service):
        ap.error("--paired-service requires --five auto without --arm-service")
    opts = dict(variant=variant, arm_service=args.arm_service)
    name = w7.release(width, private, variant)
    active = sorted(set(args.active or ((1, 4, 5) if args.five else (1, 2, 4))))
    if min(active) < 1 or max(active) > width:
        ap.error("requested lane count outside image geometry")
    wave_multiple = math.lcm(*active)
    count = wave_multiple if args.groups is None else args.groups
    if count <= 0 or count % wave_multiple:
        ap.error(f"--groups must be a positive multiple of {wave_multiple}")
    lane = LaneB.compile(Model.load(resolve(args.model)).network, args.T)
    w7._encode(lane, args.seed, 0, width, width)
    refs = reference(lane, args.seed, count)
    print("C events per lane", [r["events"] for r in refs])
    runs = []
    controls = []
    results = dict(model=args.model, T=args.T, seed=args.seed, slots=count*w7.SLOTS,
                   species=len(lane.initial), reactions=len(lane.channels), transport="10G UDP",
                   image_id=f"{images.RELEASES[name]:08X}", server=images.W7_SERVERS[name],
                   capacity=width, tables="shared" if variant else args.five or "private",
                   service="fpga" if variant and not args.arm_service else "arm",
                   pl_hz=w7.PL_HZ, timer_hz=net.GT_HZ, runs=runs)
    def validate_startup(connection, size, private_tables):
        results["server_checks"] = check_server(connection, size, private_tables, **opts)

    link = net.Link()
    try:
        loaded = args.load and w7.activate(link, width, private, validate=validate_startup, variant=variant)
        if not w7.serving(link, width, private, variant) or not w7.idle(link):
            raise net.NetError(f"Expected idle {name}. Use --load to switch once.")
        print("10G", link.info())
        if args.check_server and not loaded:
            validate_startup(link, width, private)
        for repeat in range(args.repeats):
            modes = [args.arm_service]
            if args.paired_service:
                modes = [True, False] if repeat % 2 else [False, True]
            for groups in (active if repeat % 2 == 0 else reversed(active)):
                for arm in modes:
                    row = batch(link, lane, args.seed, refs, groups, width, private,
                                variant=variant, arm_service=arm)
                    target = controls if args.paired_service and arm else runs
                    target.append(row)
                    print("ARM" if arm or not variant else "FPGA", groups,
                          f'lanes: {row["run_events_s"]/1e6:.3f} M/s, '
                          f'{row["wall_events_s"]/1e6:.3f} M/s over 10G, retries {row["retries"]}')
        if not w7.idle(link):
            raise net.NetError("array still busy")
    finally:
        link.close()
    results["means"] = summary(runs)
    if controls:
        results.update(arm_runs=controls, arm_means=summary(controls), first_service="fpga")
    if loaded:
        folder = w7.image(width, private, variant)
        results["sha256"] = {f: hashlib.sha256((folder/f).read_bytes()).hexdigest() for f in images.FILES}
        if args.archive and folder.parent != images.store():
            images.archive(name, images.server(folder), results["server"])
            images.verify(images.store()/name)
            print("Saved", images.store()/name)
    elif args.archive:
        print("Existing server reused, no local build archived.")
    if args.output:
        args.output.write_text(json.dumps(results, indent=2)+"\n")
    print(json.dumps(results["means"], indent=2))


if __name__ == "__main__":
    main()
