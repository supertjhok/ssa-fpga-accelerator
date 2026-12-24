"""Paired v37 prefix and v38 addressed descriptor measurements over 10G."""
import argparse
import hashlib
import json
from pathlib import Path
from statistics import median
import sys
from time import perf_counter

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, images, net, w7_envelope
from study.w7_resident_board import CASES, MODES, ORDERS, RESULTS, case, measure, panel, run

VERSIONS = {37:images.W7_DDR_RESIDENT,38:images.W7_DDR_OFFSET}
LOCAL = 24576
CONTROLS = ("egfr_net","fceri_gamma2")


def control(args):
    """Repeat the two models affected by thermal recovery in the main panel."""
    variant = VERSIONS[args.run]
    path = args.root/str(args.run)/"control.json"
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(exist_ok=True,parents=True)
    plans = {order:dict(panel(args.directory,variant,order)) for order in ORDERS}
    # Force 16 distinct unrelated entries so each timed edit is a new patch,
    # even if its exact target vector was used in an earlier measurement.
    base = plans["forward"]["Lu"][0]
    fillers = [base.with_rates({0:11+i}).program for i in range(16)]
    link = net.Link()
    rows = []
    try:
        for order in (*ORDERS,*reversed(ORDERS)):
            for p in fillers:
                ddr.upload(link,p,force=True)
            items = plans[order]
            names = [n for n in items if n in CONTROLS]
            for n in names:
                ddr.upload(link,items[n][0].program,force=True)
            pair = {}
            for n in names:
                pair[n] = {m:measure(link,items[n],m,False) for m in MODES}
                for m,r in pair[n].items():
                    r.update(model=n,server=args.run)
                    print(args.run,order,n,m,r["upload"]["residency"],round(r["total_s"],5),
                          sum(c["replay"]+c["recalibrations"] for c in r["calls"]),flush=True)
            rows.append(dict(order=order,models=pair))
        ddr.require_idle(link,variant)
        if ddr.first_fault(link,variant) is not None:
            raise ValueError("latched PL fault")
        path.write_text(json.dumps(rows,allow_nan=False))
    finally:
        link.close()


def expected_lines(indices,version):
    """One packed pair per line and a second copy for overflow metadata."""
    if not indices:
        return 0
    if version==37:
        end = max(indices)+1
        return (end+1)//2 + max(0,end-LOCAL+1)//2
    pairs = {j//2 for j in indices}
    return len(pairs)+sum(j>=LOCAL//2 for j in pairs)


def patterns(program):
    """Exercise neighboring, straddling and widely separated live rates."""
    live = [i for i,r in enumerate(program.lane.channels) if r.mantissa]
    return dict(early=[live[0]],late=[live[-1]],split=[live[0],live[-1]],
                adjacent=[30,31,32,33],spill_boundary=list(range(LOCAL-2,LOCAL+4)),
                scattered=[live[k*(len(live)-1)//63] for k in range(64)])


def sweep(args):
    """Measure a chain of unique updates without changing the active network."""
    version = args.run
    variant = VERSIONS[version]
    path = args.root/str(version)/"sweep.json"
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(exist_ok=True,parents=True)
    model,T,laws,_ = case("fceri_gamma2",args.directory)
    plan = w7_envelope.compile_model(model,T,laws,variant=variant,cache=False,history=False,steps=1)
    order = plan.program.order
    groups = list(patterns(plan.program).items())
    link = net.Link()
    trials = []
    try:
        ddr.upload(link,plan.program,force=True)
        plan.verify(*plan.run(link,63000))
        for repeat in range(4):
            for name,positions in groups[::(-1 if repeat%2 else 1)]:
                seq = len(trials)+1
                changes = {order[j]:model.network.reactions[order[j]].c*(1+seq/1000) for j in positions}
                seed = 63000+seq
                start = perf_counter()
                plan = plan.with_rates(changes)
                updated = perf_counter()
                upload = ddr.upload(link,plan.program)
                staged = perf_counter()
                row,x = plan.run(link,seed)
                final = np.asarray(x,dtype="<u4").reshape(16,-1)
                total = perf_counter()-start
                plan.verify(row,x)
                if upload["residency"]!="patched" or upload["rates"]!=len(positions):
                    raise ValueError("missed rate patch")
                trial = dict(pattern=name,positions=positions,seed=seed,ticket=plan.program.ticket,
                             tag=plan.program.identity,total_s=total,update_s=updated-start,stage_s=staged-updated,
                             upload=upload,sha256=hashlib.sha256(final.tobytes()).hexdigest(),
                             retries=row["udp"]["retries"],
                             **{k:row[k] for k in ("events","candidates","updates","device_s","load_s",
                                                    "written_lines","setup_bytes","warm_tables",
                                                    "thermal_replay","recalibrated")})
                trials.append(trial)
                print(version,name,trial["written_lines"],round(trial["load_s"]*1000,2),flush=True)
        ddr.require_idle(link,variant)
        if ddr.first_fault(link,variant) is not None:
            raise ValueError("latched PL fault")
        path.write_text(json.dumps(trials,allow_nan=False))
    finally:
        link.close()


def check_pair(a,b):
    for key in ("tag","ticket","events","mean","sd","final_sha256","indices","edits","steps",
                "species","reactions","trajectories","mode","model","policy"):
        if a[key]!=b[key]:
            raise ValueError(f"mismatched {key}")
    for x,y in zip(a["calls"],b["calls"],strict=True):
        if any(x[k]!=y[k] for k in ("seed","events","candidates","updates")):
            raise ValueError("workload mismatch")


def check_run(r,v,reference):
    check_pair(r,reference)
    mode = r["mode"]
    if (r["server"]!=int(v) or not 0<r["device_s"]<=r["total_s"]
            or r["events_s"]!=r["events"]/r["total_s"]
            or r["upload"]["residency"]!=("patched" if mode=="rates" else "switched")):
        raise ValueError("incorrect measurement")
    if mode=="rates" and r["warm"]:
        if r["calls"][0]["written_lines"]!=expected_lines(r["indices"],int(v)):
            raise ValueError("incorrect line count")


def audit(records,sweeps,controls):
    prior = json.loads((RESULTS/"w7_resident_board.json").read_text())["records"]["37"]
    summary = {}
    for name in CASES:
        summary[name] = {}
        for mode in MODES:
            result = {}
            for v in ("37","38"):
                rows = [records[v][o][name][mode] for o in ORDERS]
                for order,r in zip(ORDERS,rows,strict=True):
                    check_run(r,v,prior[order][name][mode])
                calls = [c for r in rows for c in r["calls"]]
                times = {k:sum(r[k] for r in rows)/2 for k in
                         ("total_s","device_s","stage_s","load_s","update_s")}
                result[v] = dict(**times,events_s=sum(r["events"] for r in rows)/(2*times["total_s"]),
                                 lines=sum(c["written_lines"] for c in calls)/2,
                                 setup_bytes=sum(c["setup_bytes"] for c in calls)/2,
                                 replays=sum(c["replay"] for c in calls),
                                 recalibrations=sum(c["recalibrations"] for c in calls))
            summary[name][mode] = result
    for a,b in zip(sweeps["37"],sweeps["38"],strict=True):
        for key in ("pattern","positions","seed","ticket","tag","events","candidates","updates","sha256"):
            if a[key]!=b[key]:
                raise ValueError(f"unmatched sweep {key}")
        for v,row in [(37,a),(38,b)]:
            if row["warm_tables"] and row["written_lines"]!=expected_lines(row["positions"],v):
                raise ValueError("incorrect sweep lines")
            if row["upload"]["residency"]!="patched" or row["upload"]["rates"]!=len(row["positions"]):
                raise ValueError("unexpected sweep upload")
    patterns_summary = {}
    for key in ("early","late","split","adjacent","spill_boundary","scattered"):
        patterns_summary[key] = {}
        for v,rows in sweeps.items():
            trials = [r for r in rows if r["pattern"]==key]
            if len(trials)!=4:
                raise ValueError("incomplete patch sweep")
            patterns_summary[key][v] = {k:median(r[k] for r in trials)
                                        for k in ("load_s","written_lines","total_s","setup_bytes")}
    repeated = {}
    for name in CONTROLS:
        repeated[name] = {}
        for mode in MODES:
            repeated[name][mode] = {}
            for v in ("37","38"):
                rows = []
                for order,trial in zip((*ORDERS,*reversed(ORDERS)),controls[v],strict=True):
                    if trial["order"]!=order:
                        raise ValueError("incorrect control order")
                    r = trial["models"][name][mode]
                    check_run(r,v,prior[order][name][mode])
                    rows.append(r)
                elapsed = sum(r["total_s"] for r in rows)
                repeated[name][mode][v] = dict(
                    total_s=elapsed/len(rows),events_s=sum(r["events"] for r in rows)/elapsed,
                    first_load_s=sum(r["calls"][0]["load_s"] for r in rows)/len(rows),
                    recoveries=sum(c["recalibrations"]+c["replay"] for r in rows for c in r["calls"]))
    return dict(models=summary,sweep=patterns_summary,controls=repeated)


def collect(args):
    def read(path):
        return json.loads((args.root/path).read_text())
    records,initial,sweeps = {},{},{}
    for v in ("37","38"):
        records[v],initial[v] = {},{}
        sweeps[v] = read(f"{v}/sweep.json")
        for order in ORDERS:
            folder = f"{v}/{order}"
            initial[v][order] = read(f"{folder}/initial.json")
            records[v][order] = {n:{m:read(f"{folder}/{n}_{m}.json") for m in MODES} for n in CASES}
    controls = {v:read(f"{v}/control.json") for v in records}
    summary = audit(records,sweeps,controls)
    for name,modes in summary["models"].items():
        for mode,series in modes.items():
            for v,r in series.items():
                print(name,mode,v,r["lines"],round(r["load_s"]*1000,3),round(r["total_s"],5),
                      round(r["events_s"]/1e6,5),r["replays"],r["recalibrations"])
    for pattern,pair in summary["sweep"].items():
        print(pattern,*(f"{r['written_lines']} lines {r['load_s']*1000:.3f} ms" for r in pair.values()))
    args.output.write_text(json.dumps(dict(path="10G",summary=summary,initial=initial,
                                         sweeps=sweeps,controls=controls,records=records),
                                     allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run",type=int,choices=VERSIONS)
    ap.add_argument("--order",choices=ORDERS,default="forward")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--sweep",action="store_true")
    mode.add_argument("--control",action="store_true")
    ap.add_argument("--root",type=Path,default=Path("stage3/build/offset"))
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path,default=RESULTS/"w7_offset_board.json")
    args = ap.parse_args()
    if (args.sweep or args.control) and not args.run:
        ap.error("--sweep and --control require --run")
    if args.run:
        (sweep if args.sweep else control if args.control else run)(args)
    else:
        collect(args)
