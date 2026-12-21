"""Benchmark W7 tree repair over 10G. Use --load only to change the resident image."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from statistics import mean
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ssafpga import Model, images, net, w7
from ssa_model.lane_b import LaneB
from study.run_netstat import resolve


def check(row, counts, ref):
    if "repair_origins" not in ref:
        raise RuntimeError("Rebuild the C reference with python -m ssafpga build-c --lane-b")
    scans = sum(n for _, _, n in ref["repair_origins"])
    if row["species_scans"] != scans:
        raise RuntimeError(f"species scans: board {row['species_scans']}, reference {scans}")
    for metric, field in (("cycles", "pl_cycles"), ("candidates", "candidates"),
                          ("events", "events"), ("barriers", "update_barriers"),
                          ("recomputed", "updates")):
        if row[metric] != ref[field]:
            raise RuntimeError(f"{metric}: board {row[metric]}, reference {ref[field]}")
    expected = [v for group in ref["final"] for v in group]
    if counts != expected:
        raise RuntimeError(f"final count mismatch in {sum(x != y for x, y in zip(counts, expected))} cells")
    row["final_counts_checked"] = len(expected)


def summary(rows, compare):
    out = {}
    for policy in ("arm", "fpga"):
        group = [r for r in rows if r[compare] == policy]
        out[policy] = {key: mean(r[key] for r in group) for key in
                       ("load_s", "run_s", "scan_s", "repair_s", "flush_s", "service_s",
                        "run_events_s", "job_events_s", "wall_events_s", "wall_s")}
        pauses = sum(r["barriers"] for r in group)
        out[policy]["mean_pause_us"] = (1e6*sum(r["service_s"] for r in group)/pauses
                                        if pauses else None)
    if out["arm"]["service_s"]:
        out["service_reduction_pct"] = 100*(1-out["fpga"]["service_s"]/out["arm"]["service_s"])
    if out["arm"]["run_events_s"]:
        for metric in ("run_events_s", "job_events_s", "wall_events_s"):
            out[metric + "_gain_pct"] = 100*(out["fpga"][metric]/out["arm"][metric]-1)
    return out


def check_server(link):
    """Exercise both ends of the mailbox and reuse after a refused job."""
    from bngnet import Network, Reaction
    checks = []

    def validate(name, lane, ref, mode):
        row, counts = w7.run(link, lane, 29, fpga=mode != 0, repair=mode == 2)
        check(row, counts, ref)
        checks.append(dict(case=name, mode=mode, cycles=row["cycles"], events=row["events"],
                           recomputed=row["recomputed"], final_counts_checked=len(counts)))
        return row

    zero = Reaction({}, {0: 1}, 0., 0., "0")
    high = Reaction({0: 2, 511: 2}, {2: 1, 510: 1}, .125, .125, ".125")
    wide = Network("wide", list(map(str, range(512))), [4]*512, [zero]*4095+[high], {})
    tiny = Network("absorbed", ["x"], [3], [zero], {})
    large, small = (LaneB.compile(nw, 1.) for nw in (wide, tiny))
    large_ref = large.run(seed=29, deferred=True)
    row = validate("wide", large, large_ref, 2)
    if not row["species_scans"]:
        raise RuntimeError("wide test never crossed a bound")
    # Four rows of 4096 unique leaves exercise the exclusive end pointer
    # 16384 and back-to-back changes to shared ancestors.
    dense = Reaction({i: 1 for i in range(4)}, {}, .00025, .00025, ".00025")
    full = LaneB.compile(Network("dense", list("abcd"), [2]*4, [dense]*4096, {}), 1.)
    full_ref = full.run(seed=29, deferred=True)
    # Exercise both mass write sources on the same physical memories.
    # Alternating models also replaces nonzero rates with zeroes and back.
    for mode in (2, 1, 0, 2):
        row = validate("dense", full, full_ref, mode)
        if row["edges"] != 16384 or row["recomputed"] < 16384:
            raise RuntimeError("incomplete dependency coverage")
        validate("wide", large, large_ref, mode)
    # Both rates fit individually. When the first birth sets high[x]=2,
    # their sum overflows. Require the hardware to report the fault.
    source = Reaction({}, {0: 1}, 2.**23, 2.**23, "birth")
    sink = Reaction({0: 1}, {}, 3.*2**21, 3.*2**21, "death")
    overflow = LaneB.compile(Network("overflow", ["x"], [0], [source, sink], {}), 1e-6)
    bad = net.run_job(link, w7.encode(overflow, 29), timeout=2)
    if bad.status != net.ST_ERROR or bad.err != (13, 0) or bad.out:
        raise RuntimeError(f"expected a repair overflow, got {bad.status} {bad.err}")
    # Ask for a truncated model. This must fail without wedging the server
    # or leaving the last job's output visible to the client.
    bad = net.run_job(link, w7.encode(small, 29)[:-1], timeout=2)
    if bad.status != net.ST_ERROR or bad.err[0] != 1 or bad.out:
        raise RuntimeError("bad length was not rejected cleanly")
    validate("recovery", small, small.run(seed=29, deferred=True), 2)
    print("PASS 4096 x 512, 16384 edges, overflow, short job and 1 x 1 recovery")
    return dict(matched=checks, rejected=["total overflow", "truncated program"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default="egfr_net")
    ap.add_argument("--T", type=float, default=10.)
    ap.add_argument("--seed", type=int, default=73)
    ap.add_argument("--repeats", type=int, default=4)
    ap.add_argument("--compare", choices=("repair", "reduction"), default="repair",
                    help="hold FPGA scanning fixed for repair, or hold ARM repair fixed for reduction")
    ap.add_argument("--load", action="store_true", help="activate W7 once if another SSA image is serving")
    ap.add_argument("--check-server", action="store_true", help="test capacity and recovery before timing")
    ap.add_argument("--archive", action="store_true", help="save this tested 10G build after loading it")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.repeats < 1:
        ap.error("need at least one repeat")
    lane = LaneB.compile(Model.load(resolve(args.model)).network, args.T)
    w7.encode(lane, args.seed)
    ref = lane.run(seed=args.seed, deferred=True)
    print("C reference", ref["events"], ref["candidates"], ref["update_barriers"])
    link = net.Link()
    try:
        loaded = args.load and w7.activate(link)
        if not w7.serving(link):
            raise net.NetError("W7 is not serving. Use --load for one-time image activation.")
        print("10G", link.info(), "version", link.words(net.A_VERSION, 1))
        checks = check_server(link) if loaded or args.check_server else None
        results = dict(image_id=f"{w7.IMAGE_ID:08X}", model=args.model, T=args.T, seed=args.seed,
                       slots=w7.SLOTS, species=len(lane.initial), reactions=len(lane.channels),
                       transport="10G UDP", compare=args.compare, server=images.W7_VERSION, pl_hz=w7.PL_HZ,
                       timer_hz=net.GT_HZ, server_checks=checks, runs=[])
        for repeat in range(args.repeats):
            for fpga in (False, True) if repeat % 2 == 0 else (True, False):
                row, counts = w7.run(link, lane, args.seed,
                                     fpga=fpga if args.compare == "reduction" else True,
                                     repair=fpga if args.compare == "repair" else False)
                check(row, counts, ref)
                print(args.compare, row[args.compare], f'{row["run_events_s"]/1e6:.3f} M/s, '
                      f'{row["wall_s"]:.5f} s wall, {row["service_s"]:.5f} s servicing', row["udp"])
                results["runs"].append(row)
        if not w7.idle(link):
            raise net.NetError("server is not idle after the last job")
    finally:
        link.close()
    results["means"] = summary(results["runs"], args.compare)
    print(json.dumps(results["means"], indent=2))
    if loaded:
        folder = w7.image()
        results["sha256"] = {f: hashlib.sha256((folder / f).read_bytes()).hexdigest() for f in images.FILES}
        if args.archive and folder.parent != images.store():
            images.archive(images.W7, images.server(folder), images.W7_VERSION)
            images.verify(images.store() / images.W7)
            print("Saved", images.store() / images.W7)
    elif args.archive:
        print("Resident image reused. No unverified build will be archived.")
    if args.output:
        args.output.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
