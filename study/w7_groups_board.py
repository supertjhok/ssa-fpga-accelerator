"""Paired W7 v34 serial and v35 ARM group benchmarks over 10G."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, images, net
from study.w7_volume_board import CASES, measure, check
from study.w7_interval_board import prepare, ORDERS, TRAIN
from study.w7_boundary import BASE, summarize

MODES = ("cold","repeat")


def run(args):
    v = args.run
    variant = images.W7_DDR_ENVELOPE if v==34 else images.W7_DDR_GROUPS
    out = args.root/str(v)/args.order
    out.mkdir(parents=True,exist_ok=False)
    reverse = args.order=="reverse"
    link = net.Link()
    try:
        ddr.require_idle(link,variant)
        for name in CASES[::-1] if reverse else CASES:
            warm = out/"training"/name
            training = prepare(link,name,warm,args.directory,variant=variant)
            (out/f"training_{name}.json").write_text(json.dumps(training,allow_nan=False))
            for mode in MODES[::-1] if reverse else MODES:
                history = warm if mode=="repeat" else out/"cold"/name
                print("running",v,name,mode,flush=True)
                r = measure(link,name,args.directory,None,variant,selector="auto",history=history)
                check(r)
                r["server"] = v
                r["submissions"] = sum(c.get("submission",1) for c in r["calls"])
                (out/f"{name}_{mode}.json").write_text(json.dumps(r,allow_nan=False))
                print("verified",v,name,mode,r["submissions"],r["events"],
                      *(round(r[k],5) for k in ("compile_s","load_s","device_s","total_s")),flush=True)
        ddr.require_idle(link,variant)
    finally:
        link.close()


def matched(row,baseline):
    for key in ("model","T","trajectories","species","reactions","laws","bounds","ticket",
                "events","checked_slots","interval_checks","chosen","first_sha256","final_sha256","mean","sd"):
        if row[key]!=baseline[key]:
            raise ValueError(f"{row['model']} changed {key}")
    for a,b in zip(row["calls"],baseline["calls"],strict=True):
        for key in ("seed","events","candidates","updates","misses","intervals","next_intervals","selection"):
            if a[key]!=b[key]:
                raise ValueError(f"{row['model']} group {a['seed']} changed {key}")


def validate(row,v,name,mode,train):
    check(row)
    calls = row["calls"]
    if (row["model"]!=name or row["windows"] is not None or row["server"]!=v
            or train["seeds"]!=list(TRAIN) or set(TRAIN) & {c["seed"] for c in calls}
            or calls[0]["selection"]!=("initial" if mode=="cold" else "history")
            or calls[0]["intervals"]!=(1 if mode=="cold" else train["steps"])
            or row["interval_checks"]!=sum(c["intervals"] for c in calls)
            or any(a["next_intervals"]!=b["intervals"] for a,b in zip(calls,calls[1:]))):
        raise ValueError("incorrect workload or selector history")
    pos = submissions = 0
    while pos<len(calls):
        count = calls[pos]["batch_groups"] if v>=35 else 1
        if not 1<=count<=min(256,len(calls)-pos):
            raise ValueError("invalid group count")
        for i,c in enumerate(calls[pos:pos+count]):
            if v>=35 and (c["batch_groups"]!=count or c["batch_index"]!=i or c["submission"]!=int(i==0)
                          or c["intervals"]!=calls[pos]["intervals"]):
                raise ValueError("invalid group sequence")
        pos += count
        submissions += 1
    if submissions!=row["submissions"]:
        raise ValueError("wrong number of submissions")


def audit(records,training,control):
    refs = {(r["model"],r["windows"]):r for r in json.loads(BASE.read_text())["records"]}
    summary = {}
    for name in CASES:
        summary[name] = {}
        for mode in MODES:
            result = {}
            for v in ("34","35"):
                pair = [records[v][o][mode][name] for o in ORDERS]
                for o,row in zip(ORDERS,pair,strict=True):
                    train = training[v][o][name]
                    validate(row,int(v),name,mode,train)
                    if any(train[k]!=training["34"]["forward"][name][k]
                           for k in ("samples","steps","events","intervals")):
                        raise ValueError("training workload changed")
                    matched(row,records["34"]["forward"][mode][name])
                stats = summarize(pair,refs)
                if pair[0]["submissions"]!=pair[1]["submissions"]:
                    raise ValueError("different number of submissions on repeat")
                stats.update(submissions=pair[0]["submissions"],
                             replays=sum(c["replay"] for r in pair for c in r["calls"]))
                result[v] = stats
            result["speedup"] = result["34"]["total_s"]/result["35"]["total_s"]
            summary[name][mode] = result
    name = "fceri_gamma2"
    for size,row in zip((1,256,256,1),control["rows"],strict=True):
        validate(row,35,name,"repeat",control["training"])
        matched(row,records["34"]["forward"]["repeat"][name])
        if row["batch_size"]!=size or row["submissions"]!=(len(row["calls"]) if size==1 else 1):
            raise ValueError("incorrect serial control")
    return summary


def collect(args):
    def read(path):
        return json.loads((args.root/path).read_text())
    records = {}
    training = {}
    for v in ("34","35"):
        records[v] = {o:{m:{n:read(f"{v}/{o}/{n}_{m}.json") for n in CASES} for m in MODES}
                      for o in ORDERS}
        training[v] = {o:{n:read(f"{v}/{o}/training_{n}.json") for n in CASES} for o in ORDERS}
    extra = read("control/control.json")
    summary = audit(records,training,extra)
    for name,modes in summary.items():
        for mode,result in modes.items():
            print(name,mode,*(f"{result[v]['total_s']:.4f} / {result[v]['events_s']/1e6:.4f}"
                              for v in ("34","35")),round(result["speedup"],4))
    data = dict(path="10G",summary=summary,training=training,control=extra,records=records)
    args.output.write_text(json.dumps(data,allow_nan=False,indent=2)+"\n")


def control(args):
    """Hold the firmware constant and alternate serial and grouped execution."""
    name = "fceri_gamma2"
    variant = images.W7_DDR_GROUPS
    folder = args.root/"control"
    folder.mkdir(parents=True,exist_ok=False)
    link = net.Link()
    rows = []
    try:
        ddr.require_idle(link,variant)
        training = prepare(link,name,folder,args.directory,variant=variant)
        for size in (1,256,256,1):
            row = measure(link,name,args.directory,None,variant,selector="auto",
                          history=folder,batch_size=size)
            check(row)
            row.update(server=35,batch_size=size,submissions=sum(c["submission"] for c in row["calls"]))
            rows.append(row)
            print(size,row["submissions"],row["total_s"],flush=True)
        ddr.require_idle(link,variant)
    finally:
        link.close()
    (folder/"control.json").write_text(json.dumps(dict(training=training,rows=rows),allow_nan=False))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    action = ap.add_mutually_exclusive_group()
    action.add_argument("--control",action="store_true")
    action.add_argument("--run",type=int,choices=(34,35))
    ap.add_argument("--order",choices=ORDERS,default="forward")
    ap.add_argument("--root",type=Path,default=Path("stage3/build/groups"))
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path,default=BASE.with_name("w7_groups_board.json"))
    args = ap.parse_args()
    if args.run:
        run(args)
    elif args.control:
        control(args)
    else:
        collect(args)
