"""Matched adaptive W7 runs. Only --run touches hardware, on the specified idle image."""
import argparse
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssafpga import images, w7, net
from study.w7_activity_board import ALL, RELEASES, S, live, measure
from study.w7_layout_board import GROUPS
from study.w7_refine_board import SEEDS, metrics

NEW = images.W7_DDR_OVERLAP
PROFILED = {29: NEW, 30: images.W7_DDR_PARALLEL}
CASES = {**GROUPS, **dict.fromkeys(PROFILED, GROUPS[28]+GROUPS[27])}


def run(root, directory, release, names):
    group = CASES[release]
    if any(n not in group for n in names) or len(set(names)) != len(names):
        raise ValueError("invalid or repeated case")
    # Warm imports before starting either arm. Keep each model cache independent.
    from study import w7_partition  # noqa: F401
    from scipy.integrate import RK45  # noqa: F401
    overlap = release == 29
    target = PROFILED[release] if release in PROFILED else RELEASES[release][0]
    os.environ["SSA_W7_PARALLEL"] = str(int(release == 30))
    os.environ["SSA_W7_OVERLAP"] = str(int(overlap))
    if live() != target:
        raise ValueError(f"expected idle {target}")
    folder = root/str(release)
    folder.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder) as tmp:
        S.LOG = Path(tmp)/"run.jsonl"
        for name in names or group:
            path = folder/(name+".json")
            if path.exists():
                raise ValueError(f"already recorded {path}")
            os.environ["SSA_MODEL_CACHE"] = str(Path(tmp).resolve()/name)
            row = measure(name, directory, capture_layout=True, seeds=SEEDS, series=len(SEEDS),
                          overlap=overlap, parallel=release == 30)
            validate(name, row, release)
            path.write_text(json.dumps(row, indent=2, allow_nan=False)+"\n")
            print("saved", release, name, flush=True)
    link = net.Link()
    try:
        from ssafpga import ddr
        ddr.require_idle(link, target)
        if ddr.first_fault(link, target) is not None:
            raise RuntimeError("unexpected latched PL fault")
    finally:
        link.close()


def validate(name, row, release):
    baseline = next(v for v in GROUPS if name in GROUPS[v])
    old, policy = RELEASES[baseline]
    variant = PROFILED.get(release, old)
    calls = row["calls"]
    if (name not in CASES[release] or name != row["model"] or row["T"] != ALL[name][0]
            or row["selected"] != variant or row["initial"] != variant
            or row["board_runs"] != len(SEEDS) or [c["seed"] for c in calls] != list(SEEDS)
            or calls[0]["cache"] != "miss" or not 0 < row["layout_pilot_s"] <= calls[0]["seconds"]):
        raise ValueError(f"schedule mismatch for {name}")
    for c in calls:
        cycles = c["repair_cycles"]
        if (c["image_id"] != f"{images.RELEASES[variant]:08X}" or c["bounds"] != policy
                or c["programmed"] or c["checked_moments"] != 2*row["species"]
                or not 0 < c["device_s"] <= c["seconds"] or not 0 <= c["events"] <= c["candidates"]
                or cycles["issue"] != c["updates"] or c["patches"] > c["updates"]
                or abs(c["repair_s"]*w7.pl_hz(variant)-sum(cycles[k] for k in ("launch","drain","other"))) > .5):
            raise ValueError(f"invalid measurement for {name}")
        if release == 30:
            counters = c["parallel_repair"]
            z, p = counters["zero_products"], counters["zero_patches"]
            if (cycles["gap"] or not 0 <= p <= min(z, c["patches"])
                    or z-p > c["updates"]-c["patches"] or counters["multiplies"]+z != c["updates"]
                    or not 0 <= counters["adjacent_issues"] <= c["updates"]-cycles["two_clock_issues"]):
                raise ValueError(f"invalid parallel counters for {name}")
        if release not in PROFILED:
            continue
        b = c["block_profile"]
        if (sum(b["sizes"]) != row["reactions"] or not 1 <= min(b["sizes"]) <= max(b["sizes"]) <= 4096
                or not 1 <= c["checked_blocks"] == len(b["sizes"]) <= 128
                or c["refinement"] and c["refinement"]["sizes"] != b["sizes"]
                or sum(b["selections"][i] for i in c["pins"]) != c["candidates"]-c["misses"]):
            raise ValueError(f"bad page geometry for {name}")
        for field, key in (("selections","candidates"), ("block_updates","updates"), ("block_patches","patches")):
            if len(b[field]) != len(b["sizes"]) or sum(b[field]) != c[key]:
                raise ValueError(f"bad {field} for {name}")


def summarize(row):
    calls = row["calls"]
    repair = sum(c["repair_s"] for c in calls)
    device = sum(c["device_s"] for c in calls)
    events = sum(c["events"] for c in calls)
    return dict(**metrics(row), events=events, device_s=device, device_rate=events/device,
                repair_s=repair, repair_fraction=repair/device,
                drain_cycles=sum(c["repair_cycles"]["drain"] for c in calls),
                updates=sum(c["updates"] for c in calls), patches=sum(c["patches"] for c in calls))


def compare(name, before, after, *, candidate=29):
    release = 29 if candidate == 30 else next(v for v in GROUPS if name in GROUPS[v])
    validate(name, before, release)
    validate(name, after, candidate)
    if before["layout"]["ticket"] != after["layout"]["ticket"]:
        raise ValueError(f"starting layout mismatch for {name}")
    for a, b in zip(before["calls"], after["calls"], strict=True):
        if any(a[k] != b[k] for k in ("events","candidates","updates","barriers","scans","patches")):
            raise ValueError(f"workload changed for {name}")
    a, b = summarize(before), summarize(after)
    return dict(model=name, previous=release, speedup=a["total_s"]/b["total_s"],
                device_gain=a["device_s"]/b["device_s"], old=a, new=b, before=before, after=after)


DIAGNOSTICS = {"ligand10", "fceri_trimer"}


def aggregate(records, field):
    # Sum wall time and work across the panel. A mean of individual rates
    # would weight cases with very different event counts equally.
    rows = [r[field] for r in records if r["model"] not in DIAGNOSTICS]
    data = {k: sum(r[k] for r in rows) for k in
            ("events", "total_s", "device_s", "repair_s", "drain_cycles", "updates", "patches")}
    return dict(data, cases=len(rows), events_s=data["events"]/data["total_s"],
                device_rate=data["events"]/data["device_s"])


def report(root, output, settled=None, reverse=None):
    def load(v, name, folder=root):
        return json.loads((folder/str(v)/(name+".json")).read_text())
    records, initial = [], []
    for v, group in GROUPS.items():
        for name in group:
            before = load(v, name)
            if settled and v == 27:
                validate(name, before, v)
                initial.append(before)
                before = load(v, name, settled)
            records.append(compare(name, before, load(29, name)))
    if sorted(r["model"] for r in records) != sorted(ALL):
        raise ValueError("incomplete benchmark")
    repeats = []
    if reverse:
        names = [name for name in GROUPS[28] if name not in DIAGNOSTICS and ALL[name][0] < 100]
        repeats = [compare(n, load(28, n, reverse), load(29, n, reverse)) for n in names]
    data = dict(path="10G", trajectories_per_call=16, seeds=SEEDS, reverse=repeats,
                diagnostics=sorted(DIAGNOSTICS), initial_v27=initial,
                primary={k: aggregate(records, k) for k in ("old", "new")}, records=records)
    output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    for r in records:
        print(r["model"], r["old"]["total_s"], r["new"]["total_s"], r["speedup"], r["device_gain"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path("stage3/build/overlap"))
    ap.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    ap.add_argument("--output", type=Path, default=Path("study/results/w7_overlap_board.json"))
    ap.add_argument("--reverse", type=Path, help="v29-first repeats of the short sparse cases")
    ap.add_argument("--settled", type=Path, help="separate v27 repeat after post-load calibration")
    ap.add_argument("--run", type=int, choices=CASES)
    ap.add_argument("names", nargs="*")
    args = ap.parse_args()
    if args.run:
        run(args.root, args.directory, args.run, args.names)
    else:
        report(args.root, args.output, args.settled, args.reverse)
