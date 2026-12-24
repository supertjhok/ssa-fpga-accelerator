"""Paired v38/v39 or v39/v40 prepared ensembles on the ZC706 over 10G."""
import argparse
import json
from pathlib import Path
from statistics import median
import sys
from time import perf_counter

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, images, net
from study.w7_offset_board import check_pair
from study.w7_resident_board import CASES, RESULTS, panel, measure

VERSIONS = {38:images.W7_DDR_OFFSET,39:images.W7_DDR_RESTORE,40:images.W7_DDR_RAPID}
MODES = {"switch":"switched","repeat":"active","rates":"patched"}
ORDERS = ("forward","reverse","reverse","forward")
OUTPUT = RESULTS/"w7_restore_board.json"


def run(args):
    v = args.run
    variant = VERSIONS[v]
    orders = ORDERS if v==args.baseline else tuple("reverse" if o=="forward" else "forward" for o in ORDERS)
    link = net.Link()
    try:
        ddr.require_idle(link,variant)
        for i,order in enumerate(orders):
            folder = args.root/str(v)/str(i)
            if (folder/"done").exists():
                continue
            folder.mkdir(parents=True,exist_ok=True)
            t0 = perf_counter()
            items = dict(panel(args.directory,variant,order))
            compile_s = perf_counter()-t0
            # Evict all previous trial vectors before staging the five originals.
            for j in range(16):
                filler = items["Lu"][0].with_rates({0:11+j})
                ddr.upload(link,filler.program,force=True)
            start = perf_counter()
            uploads = [ddr.upload(link,p.program,force=True) for p,*_ in items.values()]
            initial = dict(order=order,compile_s=compile_s,stage_s=perf_counter()-start,uploads=uploads)
            (folder/"initial.json").write_text(json.dumps(initial,allow_nan=False))
            for name,item in items.items():
                for mode,expected in MODES.items():
                    row = measure(link,item,mode,False,restore=True,profile=args.baseline==39)
                    row.update(server=v,model=name)
                    if row["upload"]["residency"]!=expected:
                        raise ValueError(f"{name} {mode} {row['upload']}")
                    (folder/f"{name}_{mode}.json").write_text(json.dumps(row,allow_nan=False))
                    calls = row["calls"]
                    print(v,i,order,name,mode,round(row["total_s"],5),round(row["load_s"],5),
                          sum(c["restored"] for c in calls),sum(c["population_writes"] for c in calls),
                          sum(c["replay"]+c["recalibrations"] for c in calls),flush=True)
            ddr.require_idle(link,variant)
            if ddr.first_fault(link,variant) is not None:
                raise ValueError("latched PL fault")
            (folder/"done").write_text("verified\n")
    finally:
        link.close()


def audit(records,baseline=38):
    prior = json.loads((RESULTS/"w7_offset_board.json").read_text())["records"]["38"]
    versions = (str(baseline),str(baseline+1))
    if set(records)!=set(versions):
        raise ValueError("incorrect image pair")
    for v in versions:
        orders = [p["initial"]["order"] for p in records[v]]
        expected = list(ORDERS) if v==versions[0] else ["reverse","forward","forward","reverse"]
        if orders!=expected:
            raise ValueError("missing or reordered passes")
        for trial,order in zip(records[v],orders,strict=True):
            for name in CASES:
                previous = None
                for mode,action in MODES.items():
                    r = trial["models"][name][mode]
                    ref = prior[order][name]["switch" if mode=="repeat" else mode]
                    check_pair(r,dict(ref,mode=mode))
                    if (r["server"]!=int(v) or r["upload"]["residency"]!=action
                            or not 0<r["device_s"]<=r["total_s"]
                            or r["events_s"]!=r["events"]/r["total_s"]
                            or sum(c["load_s"] for c in r["calls"])!=r["load_s"]):
                        raise ValueError("invalid board measurement")
                    full = 16*r["species"]
                    for c in r["calls"]:
                        if c["cold"] or v=="38":
                            writes = full*max(1,c["cold"])
                        else:
                            writes = previous
                        if c["population_writes"]!=writes or not 0<=c["changed_counts"]<=full:
                            raise ValueError(f"{name} {mode} incorrect population restoration")
                        if not c["cold"]*r["reactions"]<=c["restored"]<=r["steps"]*r["reactions"]:
                            raise ValueError("invalid selector restore count")
                        previous = c["changed_counts"]
    summary = {}
    for name in CASES:
        summary[name] = {}
        for mode in MODES:
            pair = {}
            for v,passes in records.items():
                rows = [t["models"][name][mode] for t in passes]
                calls = [c for r in rows for c in r["calls"]]
                total = sum(r["total_s"] for r in rows)
                keys = ["restored","population_writes","bound_writes","setup_bytes","written_lines"]
                if int(v)>=39:
                    keys.extend(["selector_writes","hot_writes"])
                pair[v] = dict(total_s=total/len(rows),median_s=median(r["total_s"] for r in rows),
                               events_s=sum(r["events"] for r in rows)/total,
                               load_s=sum(r["load_s"] for r in rows)/len(rows),
                               device_s=sum(r["device_s"] for r in rows)/len(rows),
                               replays=sum(c["replay"] for c in calls),
                               recalibrations=sum(c["recalibrations"] for c in calls),
                               **{k:sum(c[k] for c in calls)/len(rows) for k in keys})
                if baseline==39:
                    pair[v]["device_events_s"] = sum(r["events"] for r in rows)/sum(r["device_s"] for r in rows)
                    if rows[0]["steps"]==1:
                        for row in rows:
                            updates = sum(c["updates"] for c in row["calls"])
                            limit = ddr.edge_read_limit(VERSIONS[int(v)], row["work"]["scans"], updates)
                            if (not 0<=row["work"]["edge_reads"]<=limit
                                    or row["repair_cycles"]["issue"]!=updates
                                    or row["work"]["hits"]+row["work"]["misses"]!=
                                    sum(c["candidates"] for c in row["calls"])):
                                raise ValueError("inconsistent hardware counters")
                        for field in ("scheduler_cycles","repair_cycles","work"):
                            pair[v][field] = {k:sum(r[field][k] for r in rows)/len(rows) for k in rows[0][field]}
            if baseline==39:
                # Each successive pair of passes swaps the model order.
                for i,a in enumerate(records["39"]):
                    b = records["40"][i^1]
                    if a["initial"]["order"]!=b["initial"]["order"]:
                        raise ValueError("unmatched order")
                    x,y = (trial["models"][name][mode] for trial in (a,b))
                    if x["steps"]==1 and any(x["work"][k]!=y["work"][k] for k in
                                             ("barriers","scans","patches","hits","misses")):
                        raise ValueError("different proposal or repair work")
            summary[name][mode] = pair
    return summary


def collect(args):
    records = {}
    for v in (args.baseline,args.baseline+1):
        passes = []
        for i in range(len(ORDERS)):
            folder = args.root/str(v)/str(i)
            if not (folder/"done").exists():
                raise ValueError(f"incomplete run {folder}")
            def read(file):
                return json.loads((folder/file).read_text())
            passes.append(dict(initial=read("initial.json"),models={
                n:{m:read(f"{n}_{m}.json") for m in MODES} for n in CASES}))
        records[str(v)] = passes
    summary = audit(records,args.baseline)
    for name,modes in summary.items():
        for mode,pair in modes.items():
            print(name,mode,*(f"{r['total_s']:.5f}s {r['events_s']/1e6:.4f}M/s "
                              f"{r['load_s']*1e3:.3f}ms {r['replays']}R {r['recalibrations']}C"
                              for r in pair.values()))
    args.output.write_text(json.dumps(dict(transport="10G UDP",summary=summary,records=records),
                                      allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run",type=int,choices=VERSIONS)
    ap.add_argument("--rapid",action="store_true",help="compare v39 and v40")
    ap.add_argument("--root",type=Path)
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path)
    args = ap.parse_args()
    args.baseline = 39 if args.rapid else 38
    if args.run and args.run not in (args.baseline,args.baseline+1):
        ap.error("select --rapid for v39/v40, omit it for v38/v39")
    args.root = args.root or Path("stage3/build/rapid" if args.rapid else "stage3/build/restore")
    args.output = args.output or (RESULTS/"w7_rapid_board.json" if args.rapid else OUTPUT)
    (run if args.run else collect)(args)
