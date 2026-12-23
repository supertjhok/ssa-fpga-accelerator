"""Compare programmable v29 and v30 with two opposite-order 10G passes.

Without --run this only validates and combines saved per-case records.
"""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_overlap_board import ALL, CASES, DIAGNOSTICS, SEEDS, aggregate, compare, run

PASSES = ("forward", "reverse")


def check_pair(name, old, new):
    pair = compare(name, old, new, candidate=30)
    for a, b in zip(old["calls"], new["calls"], strict=True):
        if (a["block_profile"]["sizes"] == b["block_profile"]["sizes"]
                and a["block_profile"] != b["block_profile"]):
            raise ValueError(f"same layout with different block counts on {name}")
    return pair


def totals(records):
    primary = [r for r in records if r["model"] not in DIAGNOSTICS]
    old, new = (aggregate(primary, k) for k in ("old", "new"))
    profile = {k: sum(c["parallel_repair"][k] for r in primary for c in r["after"]["calls"])
               for k in ("zero_products", "zero_patches", "multiplies", "adjacent_issues")}
    return dict(old=old, new=new, parallel=profile,
                speedup=old["total_s"]/new["total_s"], device_gain=old["device_s"]/new["device_s"])


def report(root, output):
    runs = {}
    for order in PASSES:
        def load(version, name):
            return json.loads((root/order/str(version)/(name+".json")).read_text())
        records = [check_pair(n, load(29, n), load(30, n)) for n in CASES[30]]
        if sorted(r["model"] for r in records) != sorted(ALL):
            raise ValueError("incomplete benchmark")
        runs[order] = dict(primary=totals(records), records=records)
        print(order, runs[order]["primary"])
    for a, b in zip(*(runs[order]["records"] for order in PASSES), strict=True):
        for arm in ("before", "after"):
            for x, y in zip(a[arm]["calls"], b[arm]["calls"], strict=True):
                if any(x[k] != y[k] for k in ("events","candidates","updates","patches")):
                    raise ValueError(f"counter mismatch between passes for {a['model']}")
    data = dict(path="10G", trajectories_per_call=16, seeds=SEEDS,
                diagnostics=sorted(DIAGNOSTICS), passes=runs)
    output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path("stage3/build/parallel"))
    ap.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    ap.add_argument("--output", type=Path, default=Path("study/results/w7_parallel_board.json"))
    ap.add_argument("--run", type=int, choices=(29, 30))
    ap.add_argument("--order", choices=PASSES, default="forward")
    ap.add_argument("names", nargs="*")
    args = ap.parse_args()
    if args.run:
        run(args.root/args.order, args.directory, args.run, args.names)
    else:
        report(args.root, args.output)
