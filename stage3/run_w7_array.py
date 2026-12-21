"""Measure 1/2/4 concurrent W7 lanes over 10G on a fixed ensemble of 256 streams."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from statistics import mean
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stage3.run_w7 import LaneB, Model, check, images, net, resolve, w7

WIDTH = 4


def validate(link, lane, seed, refs, groups, offset):
    row, counts = w7.run_array(link, lane, seed, offset*w7.SLOTS, groups)
    size = w7.SLOTS * len(lane.initial)
    for i, page in enumerate(row["pages"]):
        check(page, counts[i*size:(i+1)*size], refs[offset+i])
    return row


def reference(lane, seed):
    with ThreadPoolExecutor(WIDTH) as pool:
        return list(pool.map(lambda i: lane.run(seed=seed, first=w7.SLOTS*i, deferred=True),
                             range(WIDTH)))


def check_server(link):
    from bngnet import Network, Reaction
    zero = Reaction({}, {0: 1}, 0., 0., "0")
    high = Reaction({0: 2, 511: 2}, {2: 1, 510: 1}, .125, .125, ".125")
    wide = LaneB.compile(Network("wide", list(map(str, range(512))), [4]*512,
                                 [zero]*4095+[high], {}), 1.)
    matched = []
    refs = reference(wide, 29)
    for groups in (4, 1, 3, 2):
        row = validate(link, wide, 29, refs, groups, 0)
        matched.append(dict(groups=groups, events=row["events"], counts_checked=groups*512*64))
    # Previous model pages must be inaccessible once a new model starts.
    def reject(words, code):
        bad = net.run_job(link, words, cb=24, batches=1, timeout=3)
        if bad.status != net.ST_ERROR or bad.err[0] != code or bad.out:
            raise RuntimeError(f"expected error {code}, got {bad.status} {bad.err}")

    reject([w7.FETCH, 0, 1], 14)
    reject([1, 1, 80, 1, 0, 5], 1)
    source = Reaction({}, {0: 1}, 2.**23, 2.**23, "birth")
    sink = Reaction({0: 1}, {}, 3.*2**21, 3.*2**21, "death")
    overflow = LaneB.compile(Network("overflow", ["x"], [0], [source, sink], {}), 1e-6)
    reject(w7._encode(overflow, 29, 0, 4, 4), 13)
    dense = Reaction({i: 1 for i in range(4)}, {}, .00025, .00025, ".00025")
    full = LaneB.compile(Network("dense", list("abcd"), [2]*4, [dense]*4096, {}), 1.)
    row = validate(link, full, 29, reference(full, 29), 4, 0)
    if any(p["edges"] != 16384 or p["recomputed"] < 16384 for p in row["pages"]):
        raise RuntimeError("missing dependency updates")
    print("PASS 512 x 4096, lane masks, stale page, bad width, overflow and 16384-edge recovery")
    return dict(wide=matched, rejected=["stale page", "bad width", "overflow"],
                recovery_events=row["events"], edges_per_lane=16384)


def batch(link, lane, seed, refs, groups):
    waves = [validate(link, lane, seed, refs, groups, offset)
             for offset in range(0, WIDTH, groups)]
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
    for width in (1, 2, 4):
        group = [r for r in rows if r["lanes"] == width]
        data = {k: mean(r[k] for r in group) for k in group[0]
                if k not in ("lanes", "waves") and group[0][k] is not None}
        means[width] = data
        for kind in ("run", "wall"):
            base = means[1][kind+"_events_s"]
            if base:
                data[kind+"_speedup"] = data[kind+"_events_s"]/base
    return means


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default="egfr_net")
    ap.add_argument("--T", type=float, default=10.)
    ap.add_argument("--seed", type=int, default=73)
    ap.add_argument("--repeats", type=int, default=4)
    ap.add_argument("--load", action="store_true")
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--check-server", action="store_true")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.repeats < 1 or (args.archive and not args.load):
        ap.error("use positive repeats and --load with --archive")
    lane = LaneB.compile(Model.load(resolve(args.model)).network, args.T)
    w7._encode(lane, args.seed, 0, WIDTH, WIDTH)
    refs = reference(lane, args.seed)
    print("C events per lane", [r["events"] for r in refs])
    runs = []
    results = dict(model=args.model, T=args.T, seed=args.seed, slots=WIDTH*w7.SLOTS,
                   species=len(lane.initial), reactions=len(lane.channels), transport="10G UDP",
                   image_id=f"{w7.ARRAY_ID:08X}", server=images.W7_SERVERS[images.W7_ARRAY],
                   pl_hz=w7.PL_HZ, timer_hz=net.GT_HZ, runs=runs)
    link = net.Link()
    try:
        loaded = args.load and w7.activate(link, WIDTH)
        if not w7.serving(link, WIDTH) or not w7.idle(link):
            raise net.NetError("Expected the idle W7 array server v8. Use --load to switch once.")
        print("10G", link.info())
        if loaded or args.check_server:
            results["server_checks"] = check_server(link)
        for repeat in range(args.repeats):
            for groups in ((1, 2, 4) if repeat % 2 == 0 else (4, 2, 1)):
                row = batch(link, lane, args.seed, refs, groups)
                runs.append(row)
                print(groups, f'lanes: {row["run_events_s"]/1e6:.3f} M/s, '
                      f'{row["wall_events_s"]/1e6:.3f} M/s over 10G, retries {row["retries"]}')
        if not w7.idle(link):
            raise net.NetError("array still busy")
    finally:
        link.close()
    results["means"] = summary(runs)
    if loaded:
        folder = w7.image(WIDTH)
        results["sha256"] = {f: hashlib.sha256((folder/f).read_bytes()).hexdigest() for f in images.FILES}
        if args.archive and folder.parent != images.store():
            images.archive(images.W7_ARRAY, images.server(folder), results["server"])
            images.verify(images.store()/images.W7_ARRAY)
            print("Saved", images.store()/images.W7_ARRAY)
    elif args.archive:
        print("Existing server reused, no local build archived.")
    if args.output:
        args.output.write_text(json.dumps(results, indent=2)+"\n")
    print(json.dumps(results["means"], indent=2))


if __name__ == "__main__":
    main()
