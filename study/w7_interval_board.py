"""Matched first-use and repeat-use interval selection on the v34 ZC706."""
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, images, net, w7_envelope, w7_intervals
from study.w7_volume_board import case, CASES, measure, check
from study.w7_boundary import BASE, summarize

IMAGE = images.W7_DDR_ENVELOPE
MODES = ("v34","cold","repeat")
ORDERS = ("forward","reverse")
TRAIN = (36071,36073,36083)


def prepare(link,name,folder,directory,variant=IMAGE):
    """Three disjoint 16-slot jobs. Never reuse evaluation counters as training."""
    model,T,laws,_ = case(name,directory)
    t0 = perf_counter()
    plan = w7_envelope.compile_model(model,T,laws,history=folder,variant=variant,cache=False)
    ddr.upload(link,plan.program)
    rows = [plan.run(link,seed) for seed in TRAIN]
    elapsed = perf_counter()-t0
    for row,x in rows:
        plan.verify(row,x)
    samples = w7_intervals.read(w7_intervals.path_for(plan.base,16,folder))
    if not samples or rows[0][0]["selection"] != "initial":
        raise ValueError("expected fresh, writable interval history")
    return dict(seeds=TRAIN,seconds=elapsed,samples=samples,steps=plan.steps,
                events=sum(r["events"] for r,x in rows),
                intervals=[r["intervals"] for r,x in rows])


def run(args):
    root = args.root
    root.mkdir(exist_ok=True,parents=True)
    link = net.Link()
    try:
        ddr.require_idle(link,IMAGE)
        if args.run=="sweep":
            for n in (16,32):
                path = root/f"ST_{n}.json"
                if path.exists():
                    raise FileExistsError(path)
                r = measure(link,"ST",args.directory,None,IMAGE,steps=n)
                check(r)
                path.write_text(json.dumps(r,allow_nan=False))
            return
        reverse = args.run=="reverse"
        out = root/args.run
        out.mkdir(exist_ok=False)
        for name in CASES[::-1] if reverse else CASES:
            folder = out/"training"/name
            training = prepare(link,name,folder,args.directory)
            (out/f"training_{name}.json").write_text(json.dumps(training,allow_nan=False))
            print("history",name,training,flush=True)
            for mode in MODES[::-1] if reverse else MODES:
                history = folder if mode=="repeat" else out/"cold"/name
                print("running",name,mode,flush=True)
                row = measure(link,name,args.directory,None,IMAGE,history=history,
                              selector="v34" if mode=="v34" else "auto")
                check(row)
                (out/f"{mode}_{name}.json").write_text(json.dumps(row,allow_nan=False))
                print("verified",name,mode,[c["intervals"] for c in row["calls"][:6]],
                      round(row["total_s"],5),round(row["device_s"],5),flush=True)
        ddr.require_idle(link,IMAGE)
    finally:
        link.close()


def audit(records,training):
    refs = {(r["model"],r["windows"]):r for r in json.loads(BASE.read_text())["records"]}
    summary = {}
    for name in CASES:
        summary[name] = {}
        for mode in MODES:
            pair = [records[o][mode][name] for o in ORDERS]
            for order,row in zip(ORDERS,pair,strict=True):
                check(row)
                train = training[order][name]
                calls = row["calls"]
                control = records[order]["v34"][name]
                if (row["model"]!=name or row["windows"] is not None
                        or train["seeds"]!=list(TRAIN) or set(train["seeds"]) & {c["seed"] for c in calls}
                        or row["ticket"]!=control["ticket"] or row["bounds"]!=control["bounds"]
                        or row["interval_checks"]!=sum(c["intervals"] for c in calls)
                        or calls[0]["selection"]!={"v34":"v34","cold":"initial","repeat":"history"}[mode]
                        or calls[0]["intervals"]!=(train["steps"] if mode=="repeat" else 1)
                        or any(a["next_intervals"]!=b["intervals"] for a,b in zip(calls,calls[1:]))):
                    raise ValueError("inconsistent interval experiment")
                if mode=="cold" and row["first_sha256"]!=control["first_sha256"]:
                    raise ValueError("first-group mismatch")
                if ([c["intervals"] for c in calls]==[c["intervals"] for c in control["calls"]]
                        and row["final_sha256"]!=control["final_sha256"]):
                    raise ValueError("identical schedules changed populations")
            result = summarize(pair,refs)
            a,b = pair
            seq = [c["intervals"] for c in a["calls"]]
            if seq!=[c["intervals"] for c in b["calls"]]:
                raise ValueError("selection differs on repeat")
            result.update(candidates=sum(c["candidates"] for c in a["calls"]),
                          first=seq[0],last=seq[-1],interval_checks=sum(seq))
            summary[name][mode] = result
    return summary


def collect(args):
    def read(path):
        return json.loads((args.root/path).read_text())
    records = {o:{m:{n:read(f"{o}/{m}_{n}.json") for n in CASES} for m in MODES} for o in ORDERS}
    training = {o:{n:read(f"{o}/training_{n}.json") for n in CASES} for o in ORDERS}
    summary = audit(records,training)
    sweep = [read(f"ST_{n}.json") for n in (16,32)]
    for row in sweep:
        check(row)
    for name,rows in summary.items():
        for mode,r in rows.items():
            print(name,mode,r["first"],r["last"],r["candidates"],r["events"],
                  *(round(r[k],5) for k in ("total_s","compile_s","load_s","device_s")),
                  round(r["events_s"]/1e6,5),[round(z,3) for z in r["z"]])
    data = dict(path="10G",image=IMAGE,summary=summary,training=training,sweep=sweep,records=records)
    args.output.write_text(json.dumps(data,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run",choices=(*ORDERS,"sweep"))
    ap.add_argument("--root",type=Path,default=Path("stage3/build/intervals"))
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path,default=BASE.with_name("w7_interval_board.json"))
    args = ap.parse_args()
    (run if args.run else collect)(args)
