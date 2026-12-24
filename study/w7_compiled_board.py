"""Paired v35/v36 envelope timing with cold, resident and displaced models."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, images, net, w7_envelope
from study.w7_volume_board import CASES, case, measure, check
from study.w7_interval_board import prepare, ORDERS
from study.w7_boundary import BASE, summarize
from study.w7_groups_board import matched, validate


def run(args):
    v = args.run
    variant = images.W7_DDR_GROUPS if v==35 else images.W7_DDR_COMPILED
    root = args.root/str(v)/args.order
    out = root/("restart" if args.restart else "paired")
    out.mkdir(parents=True,exist_ok=False)
    link = net.Link()
    try:
        ddr.require_idle(link,variant)
        for name in CASES[::-1] if args.order=="reverse" else CASES:
            warm = root/"training"/name
            cache = root/"cache" if v==36 else None
            if v==36:
                # Force a different ticket before each cold or displaced trial.
                other = "Lu" if name!="Lu" else "Jia"
                model,T,laws,_ = case(other,args.directory)
                dummy = w7_envelope.compile_model(model,T,laws,variant=variant,cache=False)
                ddr.upload(link,dummy.program)
            for mode in (("restart",) if args.restart else ("cold","repeat")):
                if mode=="repeat":
                    train = prepare(link,name,warm,args.directory,variant=variant)
                    (out/f"training_{name}.json").write_text(json.dumps(train,allow_nan=False))
                print("running",v,name,mode,flush=True)
                row = measure(link,name,args.directory,None,variant,selector="auto",
                              history=root/"cold"/name if mode=="cold" else warm,cache=cache)
                check(row)
                row.update(server=v,submissions=sum(c["submission"] for c in row["calls"]))
                (out/f"{name}_{mode}.json").write_text(json.dumps(row,allow_nan=False))
                print("verified",v,name,mode,row["cache_status"],row["uploaded"]["chunks"],
                      *(round(row[k],5) for k in ("compile_s","load_s","device_s","total_s")),flush=True)
        ddr.require_idle(link,variant)
    finally:
        link.close()


def control(args):
    """Isolate first-use cache cost from the observed DRAM recalibration."""
    out = args.root/"control"
    out.mkdir(parents=True,exist_ok=False)
    variant = images.W7_DDR_COMPILED
    rows = []
    link = net.Link()
    try:
        for i,enabled in enumerate((False,True,True,False,False,True,True,False)):
            folder = out/str(i)
            row = measure(link,"Jia",args.directory,None,variant,selector="auto",
                          history=folder,cache=folder if enabled else False)
            check(row)
            row.update(server=36,submissions=sum(c["submission"] for c in row["calls"]))
            rows.append(row)
            print(row["cache_status"],row["total_s"],flush=True)
    finally:
        link.close()
    (out/"jia.json").write_text(json.dumps(rows,allow_nan=False))


def audit(records,training,control_rows):
    refs = {(r["model"],r["windows"]):r for r in json.loads(BASE.read_text())["records"]}
    summary = {}
    for name in CASES:
        summary[name] = {}
        for version,modes in (("35",("cold","repeat")),("36",("cold","repeat","restart"))):
            for mode in modes:
                policy = "cold" if mode=="cold" else "repeat"
                pair = [records[version][o][mode][name] for o in ORDERS]
                for order,row in zip(ORDERS,pair,strict=True):
                    train = training[version][order][name]
                    validate(row,int(version),name,policy,train)
                    matched(row,records["35"]["forward"][policy][name])
                    if any(train[k]!=training["35"]["forward"][name][k]
                           for k in ("samples","steps","events","intervals")):
                        raise ValueError("different counter histories")
                    expected = "disabled" if version=="35" else ("miss" if mode=="cold" else "hit")
                    resident = version=="36" and mode=="repeat"
                    upload = row["uploaded"]
                    if (row["cache_status"]!=expected or (upload["chunks"]==0)!=resident
                            or (upload["words"]==0)!=resident or upload["wall_s"]<=0):
                        raise ValueError("unexpected cache or upload state")
                s = summarize(pair,refs)
                s.update(upload_s=sum(r["uploaded"]["wall_s"] for r in pair)/2,
                         recalibrations=sum(c["recalibrations"] for r in pair for c in r["calls"]),
                         replays=sum(c["replay"] for r in pair for c in r["calls"]))
                summary[name][version+"_"+mode] = s
    for row,expected in zip(control_rows,("disabled","miss","miss","disabled")*2,strict=True):
        validate(row,36,"Jia","cold",training["36"]["forward"]["Jia"])
        matched(row,records["35"]["forward"]["cold"]["Jia"])
        if row["cache_status"]!=expected or not row["uploaded"]["chunks"]:
            raise ValueError("incorrect first-use control")
    return summary


def collect(args):
    def read(path):
        return json.loads((args.root/path).read_text())
    records,training = {},{}
    for v in ("35","36"):
        records[v],training[v] = {},{}
        for o in ORDERS:
            folder = f"{v}/{o}/paired"
            training[v][o] = {n:read(f"{folder}/training_{n}.json") for n in CASES}
            rows = {m:{n:read(f"{folder}/{n}_{m}.json") for n in CASES} for m in ("cold","repeat")}
            if v=="36":
                rows["restart"] = {n:read(f"{v}/{o}/restart/{n}_restart.json") for n in CASES}
            records[v][o] = rows
    controls = read("control/jia.json")
    summary = audit(records,training,controls)
    for name,modes in summary.items():
        for mode,r in modes.items():
            print(name,mode,*(round(r[k],5) for k in ("compile_s","upload_s","load_s","device_s","total_s")),
                  round(r["events_s"]/1e6,5),r["recalibrations"],r["replays"])
    data = dict(path="10G",summary=summary,training=training,control=controls,records=records)
    args.output.write_text(json.dumps(data,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    action = ap.add_mutually_exclusive_group()
    action.add_argument("--control",action="store_true")
    action.add_argument("--run",type=int,choices=(35,36))
    ap.add_argument("--restart",action="store_true")
    ap.add_argument("--order",choices=ORDERS,default="forward")
    ap.add_argument("--root",type=Path,default=Path("stage3/build/compiled"))
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path,default=BASE.with_name("w7_compiled_board.json"))
    args = ap.parse_args()
    if args.restart and args.run!=36:
        ap.error("--restart requires --run 36")
    if args.run:
        run(args)
    elif args.control:
        control(args)
    else:
        collect(args)
