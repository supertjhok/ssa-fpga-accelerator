"""Alternating prepared W7 plans and fixed-layout parameter trials over 10G."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ssafpga import ddr, images, net, w7_envelope
from study.w7_volume_board import case, CASES, NETWORKS, SEEDS
from study.w7_interval_board import ORDERS

RESULTS = Path(__file__).parent/"results"
MODES = ("switch","rates")


def panel(folder,variant,order):
    # Hold the published repeat-use schedules fixed between parameter trials.
    prior = json.loads((RESULTS/"w7_compiled_board.json").read_text())
    baseline = prior["records"]["36"]["forward"]["repeat"]
    for name in CASES if order=="forward" else CASES[::-1]:
        model,T,laws,weights = case(name,folder)
        plan = w7_envelope.compile_model(model,T,laws,variant=variant,history=False,
                                         cache=False,steps=baseline[name]["chosen"])
        p = plan.program
        def activity(i):
            return p.lane.channels[p.positions[i]].propensity(p.lane.initial)
        eligible = [i for i in laws if model.network.reactions[i].c>0]
        first = max(eligible,key=activity)
        last = next(i for i in reversed(p.order) if i!=first and model.network.reactions[i].c>0)
        factor = 1.025 if order=="forward" else .975
        edits = {i:model.network.reactions[i].c*factor for i in (first,last)}
        seeds = SEEDS if name in NETWORKS else range(18001,18257)
        yield name,(plan,edits,weights,seeds)


def measure(link,item,mode,force,*,restore=False,profile=False):
    plan,edits,weights,seeds = item
    t0 = perf_counter()
    target = plan.with_rates(edits) if mode=="rates" else plan
    ready = perf_counter()
    upload = ddr.upload(link,target.program,force=force)
    submitted = perf_counter()
    rows = target.run_groups(link,seeds)
    values = [np.asarray(x,dtype=np.int64).reshape(16,-1) @ weights.T for row,x in rows]
    data = np.concatenate(values)
    mean,sd = data.mean(axis=0).tolist(),data.std(axis=0,ddof=1).tolist()
    total = perf_counter()-t0
    digest = hashlib.sha256()
    calls = []
    for r,x in rows:
        target.verify(r,x)
        digest.update(np.asarray(x,dtype="<u4").tobytes())
        windows = r.get("windows",[r])
        calls.append(dict(seed=r["seed"],events=r["events"],device_s=r["device_s"],
                          candidates=sum(w["candidates"] for w in windows),
                          updates=sum(w["updates"] for w in windows),
                          load_s=sum(w["load_s"] for w in windows),
                          written_lines=sum(w["written_lines"] for w in windows),
                          setup_bytes=sum(w["setup_bytes"] if "setup_bytes" in w else 8*w["setup_beats"]
                                          for w in windows),
                          recalibrations=sum(int(w["recalibrated"]) for w in windows),
                          replay=r["thermal_replay"],retries=r["udp"]["retries"]))
        if restore:
            initial = np.asarray(target.program.lane.initial)
            end = np.asarray(x).reshape(16,-1)
            cold = sum(not w.get("warm_tables",w.get("incremental")) for w in windows)
            calls[-1].update(cold=cold,restored=sum(w["restored"] for w in windows),
                             changed_counts=int(np.count_nonzero(end!=initial)),
                             reused_list=bool(r.get("reused_list")))
            if target.program.variant in images.RESTORE_IMAGES:
                for key in ("population_writes","bound_writes","selector_writes","hot_writes"):
                    calls[-1][key] = sum(w[key] for w in windows)
            else:
                # v38 broadcasts x0 to every slot on independent launches.
                # Warm continuation intervals already retain PL populations.
                calls[-1].update(population_writes=16*len(initial)*max(1,cold),
                                 bound_writes=len(initial)*len(windows))
    events = sum(c["events"] for c in calls)
    # Segmented replies only include detailed hardware cycles for the final
    # interval. Never extrapolate those counters to the entire schedule.
    diagnostics = {}
    if profile and target.steps==1:
        for field in ("scheduler_cycles","repair_cycles"):
            diagnostics[field] = {key:sum(r[field][key] for r,x in rows) for key in rows[0][0][field]}
        diagnostics["work"] = {key:sum(r[key] for r,x in rows) for key in
                               ("barriers","scans","patches","hits","misses","edge_reads")}
    p = target.program
    return dict(**diagnostics,mode=mode,steps=target.steps,ticket=p.ticket,tag=p.identity,policy=p.policy,
                edits=edits if mode=="rates" else {},indices=[p.positions[i] for i in edits],
                species=len(p.lane.initial),reactions=len(p.order),trajectories=len(data),
                calls=calls,events=events,events_s=events/total,total_s=total,
                update_s=ready-t0,stage_s=submitted-ready,upload=upload,
                device_s=sum(c["device_s"] for c in calls),load_s=sum(c["load_s"] for c in calls),
                warm=rows[0][0].get("warm_tables"),mean=mean,sd=sd,final_sha256=digest.hexdigest())


def run(args):
    v = args.run
    variant = {36:images.W7_DDR_COMPILED,37:images.W7_DDR_RESIDENT,38:images.W7_DDR_OFFSET}[v]
    out = args.root/str(v)/args.order
    out.mkdir(parents=True,exist_ok=False)
    link = net.Link()
    try:
        ddr.require_idle(link,variant)
        start = perf_counter()
        items = dict(panel(args.directory,variant,args.order))
        compiled = perf_counter()
        initial = [ddr.upload(link,p.program,force=True) for p,*_ in items.values()]
        priming = dict(compile_s=compiled-start,stage_s=perf_counter()-compiled,uploads=initial)
        (out/"initial.json").write_text(json.dumps(priming,allow_nan=False))
        for name,item in items.items():
            for mode in MODES:
                print("running",v,name,mode,flush=True)
                row = measure(link,item,mode,v==36)
                row.update(model=name,server=v)
                (out/f"{name}_{mode}.json").write_text(json.dumps(row,allow_nan=False))
                print("verified",v,name,mode,row["upload"]["residency"],row["upload"]["words"],
                      row["events"],round(row["total_s"],5),row["warm"],flush=True)
        ddr.require_idle(link,variant)
        if ddr.first_fault(link,variant) is not None:
            raise ValueError("latched PL fault")
    finally:
        link.close()


def check_pool(args):
    """Force eviction, edit parked and active sources, then revisit both."""
    variant = images.W7_DDR_RESIDENT
    base = w7_envelope.compile_model(*case("Lu",None)[:3],variant=variant,
                                     cache=False,history=False,steps=1)
    link = net.Link()
    proof = []

    def activate(plan,expected,force=False):
        info = ddr.upload(link,plan.program,force=force)
        if info["residency"]!=expected:
            raise ValueError(f"expected {expected}, got {info}")
        proof.append(dict(ticket=plan.program.ticket,upload=info))

    def check(plan,seed):
        row,x = plan.run(link,seed,3,17)
        plan.verify(row,x)
        proof[-1].update(verified_seed=seed,events=row["events"],warm=row["warm_tables"])

    try:
        versions = [base.with_rates({0:11+i}) for i in range(17)]
        for plan in versions[:16]:
            activate(plan,"uploaded",True)
        activate(versions[0],"switched")
        activate(versions[16],"uploaded",True)
        activate(versions[0],"switched")
        check(versions[0],71)
        # The parent was never staged. The evicted child needs a full upload.
        activate(versions[1],"uploaded")
        check(versions[1],72)
        activate(versions[16],"switched")
        activate(versions[16],"active")
        q = versions[0].with_rates({3:8.5})
        activate(q,"patched")
        check(q,73)
        t = q.with_rates({0:14.,2:525.})
        activate(t,"patched")
        check(t,74)
        activate(q,"switched")
        check(q,73)
        activate(versions[0],"switched")
        check(versions[0],71)
        p = versions[0].program
        for i in range(1,7):
            words = [ddr.ACTIVATE,p.ticket,len(p.words),*p.identity]
            words[i] ^= 1
            if ddr.submit(link,words).records:
                raise ValueError("mismatched model selected")
        if ddr.first_fault(link,variant) is not None:
            raise ValueError("latched PL fault")
        result = dict(activations=proof,mismatched_fields=6)
        (RESULTS/"w7_resident_checks.json").write_text(json.dumps(result,indent=2)+"\n")
    finally:
        link.close()


def control(args):
    """Alternate forced uploads and bank activation on identical firmware."""
    folder = args.root/"control"
    folder.mkdir(parents=True,exist_ok=False)
    link = net.Link()
    v = images.W7_DDR_RESIDENT
    try:
        items = dict(panel(args.directory,v,"forward"))
        for name in ("egfr_net","fceri_gamma2"):
            item = items[name]
            rows = []
            ddr.upload(link,item[0].program,force=True)
            for force in (True,False,False,True):
                ddr.upload(link,items["Lu"][0].program)
                row = measure(link,item,"switch",force)
                print(name,row["upload"]["residency"],row["total_s"],flush=True)
                rows.append(row)
            (folder/f"{name}.json").write_text(json.dumps(rows,allow_nan=False))
        # Two new Lu targets. Patch first, then force the identical full
        # transfer. Restore and exercise the parent before each measurement.
        parent,edits,weights,seeds = items["Lu"]
        rows = []
        for factor in (1.01,1.02):
            item = (parent,{i:c*factor for i,c in edits.items()},weights,seeds)
            for force in (False,True):
                ddr.upload(link,parent.program,force=True)
                parent.verify(*parent.run(link,40501))
                row = measure(link,item,"rates",force)
                print("Lu",row["upload"]["residency"],row["total_s"],flush=True)
                rows.append(row)
        (folder/"Lu.json").write_text(json.dumps(rows,allow_nan=False))
        ddr.require_idle(link,v)
        if ddr.first_fault(link,v) is not None:
            raise ValueError("latched PL fault")
    finally:
        link.close()


def verify_control(records,controls):
    rows = controls["Lu"]
    if len(rows)!=4:
        raise ValueError("missing Lu control")
    for a,b in zip(rows[::2],rows[1::2],strict=True):
        if (a["upload"]["residency"]!="patched" or b["upload"]["residency"]!="uploaded"
                or any(a[k]!=b[k] for k in ("edits","events","tag","final_sha256","mean","sd"))):
            raise ValueError("unmatched rate control")
    for name in ("egfr_net","fceri_gamma2"):
        base = records["36"]["forward"][name]["switch"]
        actions = ("uploaded","switched","switched","uploaded")
        for action,row in zip(actions,controls[name],strict=True):
            if (row["upload"]["residency"]!=action or row["total_s"]<=0
                    or any(row[k]!=base[k] for k in ("events","tag","final_sha256","mean","sd"))):
                raise ValueError("unmatched resident control")


def audit(records,initial):
    prior = json.loads((RESULTS/"w7_compiled_board.json").read_text())
    baseline = prior["records"]["36"]["forward"]["repeat"]
    summary = {}
    for name in CASES:
        summary[name] = {}
        expected = baseline[name]
        for mode in MODES:
            result = {}
            for version in ("36","37"):
                pair = [records[version][o][name][mode] for o in ORDERS]
                for order,row in zip(ORDERS,pair,strict=True):
                    control = records["36"][order][name][mode]
                    calls = row["calls"]
                    boot = initial[version][order]
                    if (len(boot["uploads"])!=len(CASES) or any(not u["chunks"] for u in boot["uploads"])
                            or row["model"]!=name or row["mode"]!=mode or row["server"]!=int(version)
                            or row["steps"]!=expected["chosen"] or row["trajectories"]!=expected["trajectories"]
                            or [c["seed"] for c in calls]!=[c["seed"] for c in expected["calls"]]
                            or row["events"]!=sum(c["events"] for c in calls)
                            or not 0<row["device_s"]<=row["total_s"]
                            or row["events_s"]!=row["events"]/row["total_s"]):
                        raise ValueError("invalid workload")
                    if (mode=="switch" and (row["edits"] or row["final_sha256"]!=expected["final_sha256"]
                                             or row["events"]!=expected["events"])):
                        raise ValueError("original workload changed")
                    if mode=="rates" and (len(row["edits"])!=2 or row["tag"]==records[version][order][name]["switch"]["tag"]):
                        raise ValueError("empty rate experiment")
                    for key in ("steps","ticket","tag","policy","edits","indices","species","reactions",
                                "events","mean","sd","final_sha256"):
                        if row[key]!=control[key]:
                            raise ValueError(f"{name} {mode} changed {key}")
                    for a,b in zip(calls,control["calls"],strict=True):
                        if any(a[k]!=b[k] for k in ("events","candidates","updates")):
                            raise ValueError("different work on the FPGA")
                    u = row["upload"]
                    action = "uploaded" if version=="36" else ("patched" if mode=="rates" else "switched")
                    if (u["residency"]!=action or (action=="switched" and (u["words"] or u["chunks"]))
                            or (action=="patched" and (u["rates"]!=2 or u["words"]!=16))
                            or (action=="uploaded" and u["words"]!=prior["records"]["36"]["forward"]["cold"][name]["uploaded"]["words"])):
                        raise ValueError("unexpected staging path")
                times = {k:sum(row[k] for row in pair)/2 for k in
                         ("total_s","update_s","stage_s","device_s","load_s")}
                result[version] = dict(**times,events_s=sum(row["events"] for row in pair)/(2*times["total_s"]),
                                       recalibrations=sum(c["recalibrations"] for row in pair for c in row["calls"]),
                                       replays=sum(c["replay"] for row in pair for c in row["calls"]))
            result["speedup"] = result["36"]["total_s"]/result["37"]["total_s"]
            summary[name][mode] = result
    return summary


def collect(args):
    def read(path):
        return json.loads((args.root/path).read_text())
    records,initial = {},{}
    for v in ("36","37"):
        records[v],initial[v] = {},{}
        for order in ORDERS:
            folder = f"{v}/{order}"
            initial[v][order] = read(f"{folder}/initial.json")
            records[v][order] = {n:{m:read(f"{folder}/{n}_{m}.json") for m in MODES} for n in CASES}
    controls = {n:read(f"control/{n}.json") for n in ("egfr_net","fceri_gamma2","Lu")}
    verify_control(records,controls)
    summary = audit(records,initial)
    for name,modes in summary.items():
        for mode,series in modes.items():
            for v in ("36","37"):
                s = series[v]
                print(name,mode,v,*(round(s[k],5) for k in ("update_s","stage_s","load_s","total_s")),
                      round(s["events_s"]/1e6,5),s["recalibrations"],s["replays"])
    args.output.write_text(json.dumps(dict(path="10G",summary=summary,initial=initial,controls=controls,records=records),
                                      allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    action = ap.add_mutually_exclusive_group()
    action.add_argument("--check-pool",action="store_true")
    action.add_argument("--control",action="store_true")
    action.add_argument("--run",type=int,choices=(36,37))
    ap.add_argument("--order",choices=ORDERS,default="forward")
    ap.add_argument("--root",type=Path,default=Path("stage3/build/resident"))
    ap.add_argument("--directory",type=Path,default=Path("stage3/build/mixed"))
    ap.add_argument("--output",type=Path,default=RESULTS/"w7_resident_board.json")
    args = ap.parse_args()
    if args.run:
        run(args)
    elif args.check_pool:
        check_pool(args)
    elif args.control:
        control(args)
    else:
        collect(args)
