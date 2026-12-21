"""Compare identical W7 streams on ARM-only, PL-root and MFK-resident selectors."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from statistics import mean
import sys
import time
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ssafpga import ddr, images, net, w7, Model
from study.run_netstat import resolve


def validate(row, final, ref, sizes):
    checks = dict(events=ref["events"], candidates=ref["candidates"], barriers=ref["update_barriers"],
                  updates=ref["updates"], scans=sum(v for _, _, v in ref["repair_origins"]))
    for key, expected in checks.items():
        if row[key] != expected:
            raise RuntimeError(f"{key}: selector {row[key]}, C reference {expected}")
    pos = 0
    for i, size in enumerate(sizes):
        if row["selections"][i] != sum(ref["selected"][pos:pos+size]):
            raise RuntimeError(f"block {i} selection mismatch")
        pos += size
    expected = [v for slot in ref["final"] for v in slot]
    if final != expected:
        raise RuntimeError("DDR final population mismatch")
    row["checked"] = len(final)


def check_server(link, *_):
    from bngnet import Network, Reaction
    ddr.require_idle(link)
    # Disconnected, interleaved, empty and changing subtrees.
    model = SimpleNamespace(network=Network("three", ["x","y"], [5,7], [
        Reaction(a,b,c,c,str(c)) for a,b,c in [
            ({0:1},{1:1},3.), ({1:1},{0:1},2.), ({},{},0.), ({0:2},{},.01),
            ({},{0:1},1.), ({1:1},{},.5)]], {}))
    p = ddr.compile_model(model, 4., 2)
    ddr.upload(link, p)
    ref = p.lane.run(5, 29, deferred=True)
    checks = {}
    for mode in [ddr.SOFTWARE, ddr.NO_PIN, *range(len(p.sizes))]:
        row, final = ddr.run(link, p, 29, 5, mode)
        validate(row, final, ref, p.sizes)
        checks[str(mode)] = row["hits"]
    bad = p.command(29, 5)
    bad[1] ^= 1
    for words, code in ((bad, 43), ([ddr.STAGE, p.ticket, 2, 0], 42)):
        r = net.run_job(link, words, cb=24, batches=1, timeout=3)
        if r.status != net.ST_ERROR or r.err[0] != code or r.out:
            raise RuntimeError("invalid DDR transfer accepted")
    print("PASS every resident choice, ARM-only, root-only, stale and out-of-order rejection", checks)
    return checks


def check_capacity(link):
    """All descriptor, edge, root, slot and species addresses in one upload."""
    from bngnet import Network, Reaction
    lhs = {0: 1, 1: 1, 2046: 1, 2047: 1}
    off = Reaction(lhs, lhs, 0., 0., "0")
    last = Reaction(lhs, {}, .5, .5, ".5")
    network = Network("limit", list(map(str, range(2048))), [4]*2048, [off]*32767+[last], {})
    program = ddr.compile_model(SimpleNamespace(network=network), .25, 256)
    if program.sizes != [256]*128 or program.order[-1] != 32767:
        raise RuntimeError("capacity test requires 128 full blocks in input order")
    upload = ddr.upload(link, program)
    ref = program.lane.run(16, 73, deferred=True)
    rows = []
    for mode in [ddr.SOFTWARE, 0, 127]:
        row, final = ddr.run(link, program, 73, 16, mode)
        validate(row, final, ref, program.sizes)
        if row["updates"] < 131072 or not row["events"] or row["selections"][127] != row["candidates"]:
            raise RuntimeError("capacity test did not traverse every dependency row")
        rows.append(row)
    print("PASS 128 blocks, 32768 channels, 2048 species, 16 slots and 131072 edges")
    return dict(upload=upload, runs=rows)


def benchmark(link, model, horizon, slots, seed, repeats, capacity):
    t0 = time.perf_counter()
    p = ddr.compile_model(Model.load(resolve(model)), horizon, capacity)
    compile_s = time.perf_counter()-t0
    ref = p.lane.run(slots, seed, deferred=True)
    print(model, len(p.sizes), "blocks, predicted hot", p.hot, "C events", ref["events"], flush=True)
    upload = ddr.upload(link, p)
    modes = [("arm", ddr.SOFTWARE), ("root", ddr.NO_PIN), ("resident", p.hot)]
    if len(p.sizes)>1:
        modes.insert(2, ("cold_pin", min((b for b in range(len(p.sizes)) if b!=p.hot),
                                         key=lambda b:p.plan["residency"]["weights"][b])))
    runs = []
    for i in range(repeats):
        for label, mode in (modes if i%2==0 else reversed(modes)):
            row, final = ddr.run(link, p, seed, slots, mode)
            validate(row, final, ref, p.sizes)
            row["selector"] = label
            row["with_upload_events_s"] = row["events"]/(row["wall_s"]+upload["wall_s"])
            runs.append(row)
            print(label, round(row["run_events_s"]), round(row["wall_events_s"]),
                  "events/s, hits", row["hits"], "misses", row["misses"], flush=True)
    means = {k: {metric: mean(r[metric] for r in runs if r["selector"]==k)
                 for metric in ("run_events_s","wall_events_s","with_upload_events_s","load_s","run_s","wall_s")}
             for k, _ in modes}
    return dict(model=model, T=horizon, slots=slots, seed=seed, compile_s=compile_s,
                species=len(p.lane.initial), reactions=len(p.order), block_sizes=p.sizes,
                plan=p.plan, ticket=p.ticket, upload=upload, runs=runs, means=means)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default="BCR")
    ap.add_argument("--T", type=float, default=.1)
    ap.add_argument("--slots", type=int, default=8)
    ap.add_argument("--seed", type=int, default=73)
    ap.add_argument("--capacity", type=int, default=4096)
    ap.add_argument("--repeats", type=int, default=2)
    ap.add_argument("--load", action="store_true")
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--check-capacity", action="store_true")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if not 1 <= args.slots <= 16 or args.repeats<1 or (args.archive and not args.load):
        ap.error("expected 1..16 slots, positive repeats and --load with --archive")
    name = images.W7_DDR
    results = dict(transport="10G UDP", image_id=f"{images.RELEASES[name]:08X}",
                   server=images.W7_SERVERS[name], pl_hz=w7.PL_HZ)
    link = net.Link()
    def startup(*a):
        results["server_checks"] = check_server(*a)
    try:
        loaded = args.load and w7.activate(link, variant=name, validate=startup)
        if not loaded:
            startup(link)
        print("10G", link.info())
        if args.check_capacity:
            results["capacity_checks"] = check_capacity(link)
        results.update(benchmark(link, args.model, args.T, args.slots, args.seed, args.repeats, args.capacity))
        ddr.require_idle(link)
    finally:
        link.close()
    if loaded:
        folder = w7.image(variant=name)
        results["sha256"] = {f: hashlib.sha256((folder/f).read_bytes()).hexdigest() for f in images.FILES}
        if args.archive and folder.parent != images.store():
            images.archive(name, images.server(folder), results["server"])
            images.verify(images.store()/name)
            print("Saved", images.store()/name)
    if args.output:
        args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    print(json.dumps(results["means"], indent=2))


if __name__ == "__main__":
    main()
