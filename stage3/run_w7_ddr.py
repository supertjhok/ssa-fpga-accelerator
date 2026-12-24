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


def release_flags(parser, default):
    """Use the same image names for board checks and timed benchmarks."""
    parser.set_defaults(variant=default)
    group = parser.add_mutually_exclusive_group()
    for option, variant, desc in (
        ("--rapid", images.W7_DDR_RAPID, "v40 proposal and repair overlap"),
        ("--restore", images.W7_DDR_RESTORE, "v39 incremental selector and population restore"),
        ("--offset", images.W7_DDR_OFFSET, "v38 addressed PL DDR descriptor writes"),
        ("--resident", images.W7_DDR_RESIDENT, "v37 PS DDR model pool and rate patches"),
        ("--compiled", images.W7_DDR_COMPILED, "v36 compiled model and descriptor cache"),
        ("--groups", images.W7_DDR_GROUPS, "v35 ARM-managed trajectory groups"),
        ("--envelope", images.W7_DDR_ENVELOPE, "v34 adaptive candidate-time envelopes"),
        ("--thin", images.W7_DDR_THIN, "v33 time-dependent acceptance"),
        ("--incremental", images.W7_DDR_INCREMENTAL, "v32 incremental volume repair"),
        ("--volume", images.W7_DDR_VOLUME, "v31 volume schedule server on v30 PL"),
        ("--parallel", images.W7_DDR_PARALLEL, "v30 parallel repair and exact zero bypass"),
        ("--overlap", images.W7_DDR_OVERLAP, "v29 overlapped repair and per-block counters"),
        ("--sparse", images.W7_DDR_SPARSE, "v28 programmable low-count bound repair"),
        ("--ext", images.W7_DDR_EXT, "4096 species and batched ARM results"),
        ("--guard", images.W7_DDR_GUARD, "first-fault recording, gated memory and early group selection"),
        ("--compact", images.W7_DDR_COMPACT, "compact records and 16-group selection"),
        ("--window", images.W7_DDR_WINDOW, "32-token repair prefetch and seven shared reads"),
        ("--ii2", images.W7_DDR_II2, "two-clock repair and memory stall counters"),
        ("--burst", images.W7_DDR_BURST, "eight-way cold search and pipelined repair"),
        ("--quad", images.W7_DDR_QUAD, "four-way cold search"),
        ("--pair", images.W7_DDR_PAIR, "paired cold search"),
        ("--prefetch", images.W7_DDR_PREFETCH, "concurrent repair prefetch"),
        ("--wide", images.W7_DDR_WIDE, "extended DDR and concurrent cold search"),
        ("--flow", images.W7_DDR_FLOW, "continuous issue"),
        ("--pipe", images.W7_DDR_PIPE, "pipelined PL DDR3"),
        ("--mig", images.W7_DDR_MIG, "PL DDR3"),
        ("--hp", images.W7_DDR_HP, "direct DDR over HP0"),
        ("--auto", images.W7_DDR_AUTO, "autonomous DDR repair"),
    ):
        group.add_argument(option, dest="variant", action="store_const", const=variant,
                           help=f"v{images.W7_SERVERS[variant]} {desc}")
    group.add_argument("--proposals", "--v12", dest="variant", action="store_const",
                       const=images.W7_DDR_PL, help="v12 PL proposal and replay engine")


def validate(row, final, ref, sizes):
    checks = dict(events=ref["events"], candidates=ref["candidates"], barriers=ref["update_barriers"],
                  updates=ref["updates"], scans=sum(v for _, _, v in ref["repair_origins"]))
    for key, expected in checks.items():
        if row[key] != expected:
            raise RuntimeError(f"{key}: selector {row[key]}, C reference {expected}")
    for field in ("zero_products", "zero_patches"):
        if "parallel_repair" in row and row["parallel_repair"][field] != ref[field]:
            raise RuntimeError(f"parallel repair {field} mismatch")
    pos = 0
    for i, size in enumerate(sizes):
        if row["selections"][i] != sum(ref["selected"][pos:pos+size]):
            raise RuntimeError(f"block {i} selection mismatch")
        if "block_updates" in row:
            for field, key in (("block_updates", "evaluated"), ("block_patches", "patched")):
                if row[field][i] != sum(ref[key][pos:pos+size]):
                    raise RuntimeError(f"block {i} {field} mismatch")
        pos += size
    expected = [v for slot in ref["final"] for v in slot]
    if final != expected:
        raise RuntimeError("DDR final population mismatch")
    row["checked"] = len(final)


def check_server(link, *_, variant=images.W7_DDR):
    from bngnet import Network, Reaction
    ddr.require_idle(link, variant)
    # Disconnected, interleaved, empty and changing subtrees.
    model = SimpleNamespace(network=Network("three", ["x","y"], [5,7], [
        Reaction(a,b,c,c,str(c)) for a,b,c in [
            ({0:1},{1:1},3.), ({1:1},{0:1},2.), ({},{},0.), ({0:2},{},.01),
            ({},{0:1},1.), ({1:1},{},.5)]], {}))
    p = ddr.compile_model(model, 4., 2, variant)
    ddr.upload(link, p)
    ref = p.lane.run(5, 29, deferred=True, repair_profile=variant in images.PROFILE_IMAGES)
    checks = {}
    accelerated = variant in w7.PROPOSAL_IMAGES
    modes = [ddr.SOFTWARE, ddr.NO_PIN, *range(len(p.sizes))]
    if accelerated:
        modes = [ddr.SOFTWARE, [], *([b] for b in range(len(p.sizes))), p.pins, p.pins[::-1]]
    for mode in modes:
        row, final = ddr.run(link, p, 29, 5, mode)
        validate(row, final, ref, p.sizes)
        checks[str(mode)] = row["hits"]
    bad = p.command(29, 5)
    bad[1] ^= 1
    rejected = [(bad, 43), ([ddr.STAGE, p.ticket, 2, 0], 42)]
    if variant in images.AUTO_DDR_IMAGES:
        bad_tag = p.command(29, 5)
        bad_tag[8] ^= 1
        rejected.append((bad_tag, 43))
    if accelerated:
        cmd = p.command(29, 5)
        words = (p.pin_limit+3)//4
        rejected.extend([([*cmd[:-words], pin, *([0]*(words-1))], 45) for pin in (0x8080, 0xff, 1)])
        if words==2:
            rejected.extend([([*cmd[:-2], 128, pin], 45) for pin in (128, 256)])
    for words, code in rejected:
        r = net.run_job(link, words, cb=24, batches=1, timeout=3)
        if r.status != net.ST_ERROR or r.err[0] != code or r.out:
            raise RuntimeError("invalid DDR transfer accepted")
    print("PASS every resident choice, ARM-only, root-only, stale and out-of-order rejection", checks)
    return checks


def check_recalibration(link, variant=images.W7_DDR_MIG):
    """Reset only MIG and prove the next job restores PL data from the same PS ticket."""
    p = ddr.compile_model(Model.load(resolve("multisite2")), 1., 64, variant)
    ddr.upload(link, p)
    ref = p.lane.run(8, 73, deferred=True, repair_profile=variant in images.PROFILE_IMAGES)
    runs = []
    for step in range(3):
        if step == 2:
            reset = ddr.temperature(link, recalibrate=True)
        row, final = ddr.run(link, p, 73, 8, [])
        validate(row, final, ref, p.sizes)
        if not row["edge_reads"] or row["descriptor_reads"] != row["candidates"]:
            raise RuntimeError("expected both PL memory streams")
        if step == 2 and (row["warm_tables"] or not row["written_lines"]):
            raise RuntimeError("failed to restore PL tables after recalibration")
        runs.append(row)
    print("PASS PL DDR recalibration and restore over 10G", reset, flush=True)
    return dict(ticket=p.ticket, reset=reset, runs=runs)


def check_capacity(link, variant=images.W7_DDR):
    """All descriptor, edge, root, slot and species addresses in one upload."""
    from bngnet import Network, Reaction
    n = w7.species_limit(variant)
    lhs = {0: 1, 1: 1, n-2: 1, n-1: 1}
    off = Reaction(lhs, lhs, 0., 0., "0")
    last = Reaction(lhs, {}, .5, .5, ".5")
    limit = w7.ddr_limit(variant)
    size = limit//128
    network = Network("limit", list(map(str, range(n))), [4]*n, [off]*(limit-1)+[last], {})
    program = ddr.compile_model(SimpleNamespace(network=network), .25, size, variant)
    if program.sizes != [size]*128 or program.order[-1] != limit-1:
        raise RuntimeError("capacity test requires 128 full blocks in input order")
    upload = ddr.upload(link, program)
    ref = program.lane.run(16, 73, deferred=True, repair_profile=variant in images.PROFILE_IMAGES)
    rows = []
    modes = [ddr.SOFTWARE, [0], [0, 1, 2, 127]] if variant in w7.PROPOSAL_IMAGES else [ddr.SOFTWARE, 0, 127]
    if variant in images.PIPE_IMAGES:
        modes.append([0, 1, 2, 3, 127])
    for mode in modes:
        row, final = ddr.run(link, program, 73, 16, mode)
        validate(row, final, ref, program.sizes)
        if row["updates"] < limit*4 or not row["events"] or row["selections"][127] != row["candidates"]:
            raise RuntimeError("capacity test did not traverse every dependency row")
        rows.append(row)
    if variant in images.PIPE_IMAGES:
        wide = variant in images.WIDE_IMAGES
        if wide and not all(row["metadata_reads"] for row in rows[1:]):
            raise RuntimeError("capacity test missed external repair records")
        if variant in images.PREFETCH_IMAGES:
            for row in rows[1:]:
                # This contiguous CSR walk pairs successive IDs. Eight
                # tokens cover four complete pairs, 32 cover sixteen.
                # Edge and metadata reads still share the bridge budget.
                peak = row["peak_metadata_reads"]
                mixed = row["mixed_reads"]
                print(f"Capacity peak {row['peak_reads']} total, {peak} metadata, {mixed} mixed reads", flush=True)
                if not 4 <= peak <= row["peak_reads"] <= (7 if variant in images.BURST_IMAGES else 4) or not mixed:
                    raise RuntimeError(f"repair prefetch failed to overlap reads ({peak=}, {mixed=})")
                if row["metadata_reads"] != (row["updates"]//limit)*((limit-24576)//2):
                    raise RuntimeError("full dependency rows did not reuse paired repair records")
        if rows[1]["written_lines"]!=(64512 if wide else 30720) or rows[1]["peak_reads"]<2 or rows[-1]["misses"]:
            raise RuntimeError("maximum table, prefetch or fifth bank was not exercised")
    print(f"PASS 128 blocks, {limit} channels, {n} species, 16 slots and {limit*4} edges")
    return dict(upload=upload, runs=rows)


def benchmark(link, model, horizon, slots, seed, repeats, capacity, variant=images.W7_DDR, audit_seeds=(), bounds="auto"):
    t0 = time.perf_counter()
    p = ddr.compile_model(Model.load(resolve(model)), horizon, capacity, variant, bounds=bounds)
    compile_s = time.perf_counter()-t0
    ref = p.lane.run(slots, seed, deferred=True, repair_profile=variant in images.PROFILE_IMAGES)
    print(model, len(p.sizes), "blocks, predicted hot", p.hot, "C events", ref["events"], flush=True)
    upload = ddr.upload(link, p)
    modes = [("arm", ddr.SOFTWARE), ("root", ddr.NO_PIN), ("resident", p.hot)]
    if variant in w7.PROPOSAL_IMAGES:
        modes = [("arm", ddr.SOFTWARE), ("one", [p.hot])]
        if len(p.pins) > 2:
            modes.append(("two", p.pins[:2]))
        if len(p.pins) > 1:
            modes.append(("resident", p.pins))
    elif len(p.sizes)>1:
        modes.insert(2, ("cold_pin", min((b for b in range(len(p.sizes)) if b!=p.hot),
                                         key=lambda b:p.plan["residency"]["weights"][b])))
    runs = []
    for i in range(repeats):
        for label, mode in (modes if i%2==0 else reversed(modes)):
            row, final = ddr.run(link, p, seed, slots, mode)
            validate(row, final, ref, p.sizes)
            row["selector"] = label
            row["predicted_share"] = (sum(p.plan["residency"]["weights"][b] for b in row["pins"]) /
                                      (sum(p.plan["residency"]["weights"]) or 1))
            row["with_upload_events_s"] = row["events"]/(row["wall_s"]+upload["wall_s"])
            runs.append(row)
            print(label, round(row["run_events_s"]), round(row["wall_events_s"]),
                  "events/s, hits", row["hits"], "misses", row["misses"], flush=True)
    means = {k: {metric: mean(r[metric] for r in runs if r["selector"]==k)
                 for metric in ("run_events_s","wall_events_s","with_upload_events_s","load_s","run_s","wall_s")}
             for k, _ in modes}
    audit = []
    for s in audit_seeds:
        # Keep the channel order frozen. Exercise normal adaptive residency
        # on v13 and record its pins separately from same-work timings.
        oracle = p.lane.run(slots, s, deferred=True, repair_profile=variant in images.PROFILE_IMAGES)
        row, final = ddr.run(link, p, s, slots)
        validate(row, final, oracle, p.sizes)
        audit.append(dict(seed=s, **row))
        print("PASS independent seed", s, row["checked"], "populations,", row["misses"], "misses")
    return dict(model=model, T=horizon, slots=slots, seed=seed, compile_s=compile_s, audit=audit,
                species=len(p.lane.initial), reactions=len(p.order), block_sizes=p.sizes,
                plan=p.plan, ticket=p.ticket, upload=upload, runs=runs, means=means)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bounds", choices=("auto", "legacy", "sparse"), default="auto")
    ap.add_argument("--model", default="BCR")
    ap.add_argument("--T", type=float, default=.1)
    ap.add_argument("--slots", type=int, default=8)
    ap.add_argument("--seed", type=int, default=73)
    ap.add_argument("--audit-seeds", type=int, nargs="+", default=[], help="additional C checks on the frozen layout")
    ap.add_argument("--capacity", type=int, default=4096)
    ap.add_argument("--repeats", type=int, default=2)
    ap.add_argument("--load", action="store_true")
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--check-capacity", action="store_true")
    release_flags(ap, images.W7_DDR)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if not 1 <= args.slots <= 16 or args.repeats<1 or (args.archive and not args.load):
        ap.error("expected 1..16 slots, positive repeats and --load with --archive")
    name = args.variant
    if args.bounds == "sparse" and name not in images.SPARSE_IMAGES:
        ap.error("--bounds sparse requires v28 or later")
    results = dict(transport="10G UDP", image_id=f"{images.RELEASES[name]:08X}",
                   server=images.W7_SERVERS[name], pl_hz=w7.pl_hz(name))
    link = net.Link()
    def startup(*a):
        results["bringup_s"] = time.perf_counter()-before if args.load else 0.
        check_start = time.perf_counter()
        results["server_checks"] = check_server(*a, variant=name)
        if name in images.MIG_IMAGES and args.check_capacity:
            results["calibration_checks"] = check_recalibration(link, name)
        if args.check_capacity:
            results["capacity_checks"] = check_capacity(link, name)
        if name in (images.W7_DDR_GUARD, *images.EXTENDED_IMAGES):
            results["first_fault"] = ddr.first_fault(link, name)
            if results["first_fault"] is not None:
                raise RuntimeError(f"unexpected PL fault: {results['first_fault']}")
        results["startup_checks_s"] = time.perf_counter()-check_start
    try:
        before = time.perf_counter()
        loaded = args.load and w7.activate(link, variant=name, validate=startup)
        if not loaded:
            startup(link)
            results["bringup_s"] = 0.
        results["loaded"] = bool(loaded)
        print("10G", link.info())
        results.update(benchmark(link, args.model, args.T, args.slots, args.seed, args.repeats, args.capacity,
                                 name, args.audit_seeds, args.bounds))
        ddr.require_idle(link, name)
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
