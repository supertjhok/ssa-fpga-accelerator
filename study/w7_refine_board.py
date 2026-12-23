"""Compare six consecutive W7 Session calls on the same idle 10G release."""
import argparse
import json
import os
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_activity_board import ALL, RELEASES, S, live, measure
from study.w7_layout_board import GROUPS
from ssafpga import images, net, w7

SEEDS = (8011, 8101, 8123, 9011, 9012, 9013)


def run(root, directory, release, names):
    group = GROUPS[release]
    if any(n not in group for n in names) or len(set(names)) != len(names):
        raise ValueError("invalid or repeated case")
    target = RELEASES[release][0]
    # Exclude lazy import costs from both arms.
    from study import w7_partition  # noqa: F401
    from scipy.integrate import RK45  # noqa: F401
    if live() != target:
        link = net.Link()
        try:
            w7.activate(link, variant=target)
        finally:
            link.close()
    with TemporaryDirectory() as tmp:
        S.LOG = Path(tmp)/"run.jsonl"
        for mode, reuse in (("base", 1), ("adaptive", len(SEEDS))):
            folder = root/mode
            folder.mkdir(parents=True, exist_ok=True)
            os.environ["SSA_MODEL_CACHE"] = str(folder.resolve()/"cache")
            for name in names or group:
                path = folder/(name+".json")
                if path.exists():
                    raise ValueError(f"already recorded {path}")
                r = measure(name, directory, capture_layout=True, seeds=SEEDS, series=reuse)
                if r["initial"] != target or r["selected"] != target:
                    raise ValueError("wrong image")
                path.write_text(json.dumps(r, indent=2, allow_nan=False)+"\n")
                print("saved", mode, name, flush=True)


def metrics(row):
    calls = row["calls"]
    warm = calls[2:]
    wall = row["snapshot_s"] + sum(c["seconds"] for c in calls)
    return dict(total_s=wall, events_s=sum(c["events"] for c in calls)/wall,
                first_s=row["snapshot_s"]+calls[0]["seconds"], second_s=calls[1]["seconds"],
                warm_s=median(c["seconds"] for c in warm),
                warm_events_s=median(c["events"]/c["seconds"] for c in warm),
                device_events_s=median(c["events"]/c["device_s"] for c in warm),
                warm_misses=sum(c["misses"] for c in warm),
                recalibrations=sum(c["recalibrations"] for c in calls))


def compare(name, base, adaptive):
    release = next(v for v in GROUPS if name in GROUPS[v])
    variant, bounds = RELEASES[release]
    for row, reuse in ((base, 1), (adaptive, len(SEEDS))):
        calls = row["calls"]
        if (row["model"] != name or row["T"] != ALL[name][0] or row["board_runs"] != reuse
                or row["selected"] != variant or row["initial"] != variant
                or [c["seed"] for c in calls] != list(SEEDS) or calls[0]["cache"] != "miss"
                or row["layout_pilot_s"] != row["layout"]["pilot"]["wall_s"]
                or not 0 < row["layout_pilot_s"] <= calls[0]["seconds"]):
            raise ValueError(f"unmatched schedule for {name}")
        for i, c in enumerate(calls):
            if (c["image_id"] != f"{images.RELEASES[variant]:08X}" or c["programmed"]
                    or c["bounds"] != bounds or c["checked_moments"] != 2*row["species"]
                    or not 0 < c["device_s"] <= c["seconds"] or not 0 <= c["events"] <= c["candidates"]):
                raise ValueError(f"invalid execution on {name}")
            note = c["refinement"]
            if reuse == 1 or len(row["layout"]["sizes"]) == 1:
                if note is not None:
                    raise ValueError("unexpected refinement")
            elif (not note or len(note["selections"]) != len(note["sizes"])
                  or sum(note["selections"]) != c["candidates"] or note["updates"] != c["updates"]
                  or sum(note["sizes"]) != row["reactions"] or max(note["sizes"]) > 4096
                  or c["candidates"]-sum(note["selections"][j] for j in c["pins"]) != c["misses"]
                  or (i == 0 and note["action"] != "survey")
                  or (i == 1 and note["action"] not in ("keep", "pin", "repartition"))
                  or (i >= 2 and note["action"] != "reuse")):
                raise ValueError(f"inconsistent refinement on {name}")
    if base["layout"]["ticket"] != adaptive["layout"]["ticket"]:
        raise ValueError(f"different starting layouts for {name}")
    for a, b in zip(base["calls"], adaptive["calls"], strict=True):
        if any(a[k] != b[k] for k in ("events", "candidates", "updates")):
            raise ValueError(f"production counters changed for {name}")
    a, b = metrics(base), metrics(adaptive)
    decision = adaptive["calls"][1]["refinement"]
    return dict(model=name, action=decision["action"] if decision else "single",
                speedup=a["total_s"]/b["total_s"], warm_gain=b["warm_events_s"]/a["warm_events_s"],
                base_metrics=a, adaptive_metrics=b, base=base, adaptive=adaptive)


def report(root, output, repeats):
    def load(folder, name):
        return compare(name, *(json.loads((folder/mode/(name+".json")).read_text())
                               for mode in ("base", "adaptive")))

    pairs = {name: load(root, name) for name in ALL}
    data = dict(path="10G", trajectories=16, baseline="1033314")
    if repeats:
        names = [p.stem for p in sorted((repeats/"base").glob("*.json"))]
        data["preliminary"] = [pairs[name] for name in names]
        pairs.update({name: load(repeats, name) for name in names})
    data["records"] = list(pairs.values())
    output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path("stage3/build/refine"))
    ap.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    ap.add_argument("--output", type=Path, default=Path("study/results/w7_refine_board.json"))
    ap.add_argument("--repeats", type=Path)
    ap.add_argument("release", type=int, choices=GROUPS, nargs="?")
    ap.add_argument("names", nargs="*")
    args = ap.parse_args()
    if args.release is None:
        report(args.root, args.output, args.repeats)
    else:
        run(args.root, args.directory, args.release, args.names)
