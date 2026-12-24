"""Matched v31/v32 windows and v33 candidate-time thinning over 10G."""
import argparse
import json
from math import sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssafpga import images, net, ddr
from study.w7_volume_board import CASES, NETWORKS, configurations, measure, check

VERSIONS = {31: images.W7_DDR_VOLUME, 32: images.W7_DDR_INCREMENTAL, 33: images.W7_DDR_THIN}
BASE = Path(__file__).with_name("results")/"w7_volume_board.json"


def compare_window(row, ref):
    check(row)
    for k in ("model","T","windows","ticket","first_sha256","events","mean","sd","bounds",
              "reactions","species","laws","trajectories"):
        if row[k] != ref[k]:
            raise ValueError(f"{row['model']} differs from v31 on {k}")
    for a,b in zip(row["calls"],ref["calls"],strict=True):
        if any(a[k] != b[k] for k in ("seed","events","candidates","updates")):
            raise ValueError("stream workload changed")
    for a,b in zip(row.get("audit_windows",[]),ref.get("audit_windows",[]),strict=True):
        if any(a[k] != b[k] for k in ("events","candidates","updates","checksum")):
            raise ValueError("different trajectory at a boundary")


def resolutions(name, release):
    return (None, 0, 16) if release == 33 else configurations(name)


def series(names, reverse, release):
    for name in names:
        windows = resolutions(name, release)
        for w in (reversed(windows) if reverse else windows):
            yield name,w


def summarize(pair, refs):
    """Pool equal-work passes for timing only. Both use the same seeds."""
    a,b = pair
    if any(a[k] != b[k] for k in ("model","T","trajectories","windows","ticket","mean","sd",
                                   "first_sha256","final_sha256","events","laws","reactions","species")):
        raise ValueError("repeat mismatch")
    for x,y in zip(a["calls"],b["calls"],strict=True):
        if any(x[k] != y[k] for k in ("seed","events","candidates","updates")):
            raise ValueError("repeat workload changed")
    mean = {k:(a[k]+b[k])/2 for k in ("total_s","device_s","load_s","compile_s")}
    name = a["model"]
    result = dict(model=name, windows=a["windows"], events=a["events"], **mean,
                  events_s=a["events"]/mean["total_s"], device_events_s=a["events"]/mean["device_s"])
    if a["windows"] is None:
        baseline = refs[name,16]
        if any(a[k] != baseline[k] for k in ("laws","trajectories","T","reactions","species")):
            raise ValueError("different thinning experiment")
        if name in NETWORKS:
            cpu = baseline["thinning"]
            result["z"] = [(x-y)/sqrt(s*s/a["trajectories"]+t*t/cpu["trajectories"])
                           for x,y,s,t in zip(a["mean"],cpu["mean"],a["sd"],cpu["sd"],strict=True)]
        else:
            result["z"] = [a["z"]]
    return result


def run(args, refs):
    variant = VERSIONS[args.run]
    folder = args.root/str(args.run)/args.order
    folder.mkdir(parents=True, exist_ok=True)
    link = net.Link()
    try:
        ddr.require_idle(link,variant)
        reverse = args.order=="reverse"
        cases = list(reversed(CASES)) if reverse else CASES
        for name,w in series(cases,reverse,args.run):
            path = folder/f"{name}_{w}.json"
            if path.exists():
                raise FileExistsError(path)
            print("running",args.run,name,w,flush=True)
            if w is None:
                row = measure(link,name,args.directory,None,variant)
                check(row)
            else:
                row = measure(link,name,args.directory,w,variant)
                compare_window(row, refs[name,w])
            path.write_text(json.dumps(row,allow_nan=False))
            print("verified",name,w,row["events"],round(row["total_s"],4),
                  round(row["load_s"],4),round(row["device_s"],4),flush=True)
        ddr.require_idle(link,variant)
        if ddr.first_fault(link, variant) is not None:
            raise ValueError("latched FPGA fault")
    finally:
        link.close()


def combine(args, refs):
    records, summary = {}, {}
    digests = {}
    for release in VERSIONS:
        records[release] = {}
        for order in ("forward","reverse"):
            folder = args.root/str(release)/order
            rows = []
            for name in CASES:
                for w in resolutions(name, release):
                    row = json.loads((folder/f"{name}_{w}.json").read_text())
                    if row["model"] != name or row["windows"] != w:
                        raise ValueError("unexpected case")
                    if w is None:
                        check(row)
                        if row["laws"] != refs[name,16]["laws"]:
                            raise ValueError("different thinning laws")
                    else:
                        compare_window(row, refs[name,w])
                        digest = digests.setdefault((name,w), row["final_sha256"])
                        if row["final_sha256"] != digest:
                            raise ValueError("final populations differ across releases")
                    rows.append(row)
            records[release][order] = rows
        summary[release] = [summarize(pair,refs) for pair in zip(*records[release].values(), strict=True)]
        for r in summary[release]:
            if r["windows"] in (16,None):
                print(release, r["model"], *(round(r[k],5) for k in ("total_s","device_s","load_s","compile_s")),
                      round(r["events_s"]/1e6,5), round(r["device_events_s"]/1e6,5),r.get("z",""))
    ids = {v:f"{images.RELEASES[k]:08X}" for v,k in VERSIONS.items()}
    args.output.write_text(json.dumps(dict(path="10G",images=ids,summary=summary,records=records),
                                      allow_nan=False,indent=2)+"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", type=int, choices=VERSIONS)
    ap.add_argument("--order", choices=("forward","reverse"), default="forward")
    ap.add_argument("--root",type=Path,default=Path("stage3/build/boundary"))
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path,default=BASE.with_name("w7_boundary.json"))
    args = ap.parse_args()
    refs = {(r["model"],r["windows"]):r for r in json.loads(BASE.read_text())["records"]}
    (run if args.run else combine)(args,refs)
