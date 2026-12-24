"""W7 volume-window experiment. Hardware is used only with --run."""
import argparse
from collections import Counter
import hashlib
import json
from math import log, sqrt
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ssafpga import Model, ddr, images, net
from ssafpga.w7_volume import Volume, schedule
from bngnet import Network, Reaction
from study.w7_ext import source
from study.w7_compartments import load
from study.w7_refine_board import SEEDS

VARIANT = images.W7_DDR_VOLUME
NETWORKS = ("egfr_net", "fceri_gamma2", "ST")
# T, activation, inactivation, basal synthesis, active synthesis, decay,
# volume exponent of activation and volume exponent of active synthesis.
# Lu et al. Fig 3f, Jia and Grima Fig 2 (before replication).
GROWTH = {"Lu": (1., 10., 10., 100., 500., 10., -1, 0),
          "Jia": (0.4*log(2), 3., 1.5, 0., 120., 5., 0, 1)}
CASES = (*NETWORKS, *GROWTH)


def case(name, directory):
    if name in GROWTH:
        T, on, off, low, high, decay, p, q = GROWTH[name]
        rx = [({0: 1}, {1: 1}, on), ({1: 1}, {0: 1}, off),
              ({1: 1}, {1: 1, 2: 1}, high), ({2: 1}, {}, decay)]
        if low:
            rx.append(({0: 1}, {0: 1, 2: 1}, low))
        nw = Network(name, ["off", "on", "product"], [1, 0, 0],
                     [Reaction(a, b, c, c, str(c)) for a, b, c in rx], {})
        v = Volume(2. if name == "Lu" else 2.**0.4)
        return Model(nw, Path(name)), T, {j: (v, r) for j, r in [(0,p), (2,q)] if r}, np.eye(3, dtype=int)[1:]
    if name == "ST":
        model, weights = load(directory, name)
        # The pinned expansion explicitly divides these rates by vol_CP or vol_NU.
        cp, nu = Volume(2.), Volume(1.5, "linear")
        laws = {}
        for j, r in enumerate(model.network.reactions):
            key = r.rate_expr.split("*")[-1]
            if key.startswith("_rateLaw"):
                i = int(key[8:])
                if 11 <= i <= 22:
                    laws[j] = (cp if i in (11,12,13,16,18,20) else nu, -1)
        return model, 200., laws, weights[:2]
    model = Model.load(source(name))
    nw = model.network
    expected, rate, T = {"egfr_net": ("egf(r)", "kp1", 1.),
                         "fceri_gamma2": ("Lig(l,l)", "2*kp1", 10.)}[name]
    laws = {j: (Volume(2., "linear"), -1) for j,r in enumerate(nw.reactions) if 0 in r.reactants}
    if nw.species[0] != expected or any(nw.reactions[j].rate_expr != rate for j in laws):
        raise ValueError("unexpected free ligand chemistry")
    weights = np.zeros((1,len(nw.species)), dtype=np.int64)
    weights[0,0] = 1
    return model, T, laws, weights


def continuous_model(name, directory, observables=False):
    """Express the same experiment in the solver IR for CPU thinning."""
    import ir
    model, T, laws, weights = case(name, directory)
    m = ir.from_network(model.network)
    ids = {}
    for j, (volume, power) in laws.items():
        if volume not in ids:
            cid = ids[volume] = f"v{len(ids)}"
            rate = log(volume.fold) if volume.kind == "exponential" else volume.fold-1
            m.compartments.append(ir.Compartment(cid, 1., ir.VolumeLaw(volume.kind, rate/T)))
        m.reactions[j].prop.scales["V:"+ids[volume]] = power
    if observables:
        for i, row in enumerate(weights):
            code = []
            for j in np.flatnonzero(row):
                code += [["n", int(j)], ["c", int(row[j])], ["*"]] + ([["+"]] if code else [])
            m.observables.append(ir.Observable(f"obs{i}", code))
    return Model(None, model.path, m), T


def reference(name, directory):
    from ssafpga.engines import RssaCpu, Problem
    model, T = continuous_model(name, directory, True)
    size = len(model.ir.observables)
    result = RssaCpu().run(Problem(model,T), 384, 71397, threads=8, timeout=300)
    mom = result.mom
    return dict(model=name, trajectories=result.n, seed=result.seed, events=int(result.work),
                mean=mom.mean.ravel()[-size:].tolist(), sd=np.sqrt(mom.var.ravel()[-size:]).tolist())


def moments(name, windows=None):
    """Closed first and second moments of the switching birth-death process."""
    T, on, off, low, high, decay, p, q = GROWTH[name]
    g = log(2) if name == "Lu" else 1.
    state = np.zeros(4)  # E[S], E[X], E[S X], E[X^2] for binary S
    n = windows or 1
    for i in range(n):
        a, b = T*i/n, T*(i+1)/n

        def scale(power, t):
            r = g*power
            if windows == 0 or not r:
                return 1.
            if windows is None:
                return np.exp(r*t)
            return (np.exp(r*b)-np.exp(r*a))/(r*(b-a))

        def rhs(t, state):
            s, x, sx, xx = state
            k, h = on*scale(p,t), high*scale(q,t)
            birth = low+(h-low)*s
            return [k*(1-s)-off*s, birth-decay*x, k*(x-sx)-(off+decay)*sx+h*s,
                    2*(low*x+(h-low)*sx)+birth+decay*(x-2*xx)]

        result = solve_ivp(rhs, (a,b), state, method="DOP853", rtol=1e-11, atol=1e-13)
        if not result.success:
            raise RuntimeError(result.message)
        state = result.y[:,-1]
    s, x, _, xx = state
    return dict(on=s, mean=x, sd=sqrt(xx-x*x))


def configurations(name):
    return (0, 1, 4, 16) if name in NETWORKS else (0, 1, 4, 16, 64)


def measure(link, name, directory, windows, variant=VARIANT, *, steps=None, selector="v34", history=False, batch_size=256, cache=None):
    model, horizon, laws, weights = case(name, directory)
    repetitions = len(SEEDS) if name in NETWORKS else 256
    ddr.require_idle(link, variant)
    thin = windows is None
    adaptive = thin and variant in images.ENVELOPE_IMAGES
    if thin:
        from ssafpga import w7_thinning, w7_envelope
        if not adaptive and variant != images.W7_DDR_THIN:
            raise ValueError("thinning requires a v33 or later image")
    start = perf_counter()
    if adaptive:
        options = {} if cache is None else dict(cache=cache)
        plan = w7_envelope.compile_model(model,horizon,laws,steps=steps,selector=selector,history=history,variant=variant,**options)
        p = plan.program
    elif thin:
        plan = w7_thinning.compile_model(model,horizon,laws)
        p = plan.program
    else:
        p = ddr.compile_model(model, horizon, variant=variant, cache=False)
        plan = schedule(p, laws, windows) if windows else None
    compiled = perf_counter()
    upload = ddr.upload(link,p)
    saved, values = [], []
    seeds = SEEDS if name in NETWORKS else range(18001,18001+repetitions)
    grouped = (plan.run_groups(link,seeds,batch_size=batch_size)
               if adaptive and variant in images.GROUP_IMAGES else None)
    for i,seed in enumerate(seeds):
        if grouped is not None:
            row,final = grouped[i]
        elif plan:
            row, final = plan.run(link, seed)
        else:
            row, final = ddr.run(link,p,seed,16,p.pins)
            row.update(seed=seed, device_s=row["run_s"])
        counts = np.array(final, dtype=np.int64).reshape(16,-1)
        if name in GROWTH and not (counts[:,0]+counts[:,1] == 1).all():
            raise ValueError("promoter conservation")
        values.append(counts @ weights.T)
        saved.append((row,final))
    data = np.concatenate(values)
    mean, sd = data.mean(axis=0).tolist(), data.std(axis=0,ddof=1).tolist()
    elapsed = perf_counter()-start
    # Replay every thinning group, plus one complete 16-slot group at
    # each window resolution. Hash all final counts outside the timer.
    row, final = saved[0]
    if adaptive:
        for r,x in saved:
            plan.verify(r,x)
    elif windows:
        plan.verify(row, final)
    else:
        from stage3.run_w7_ddr import validate
        for r, x in (saved if thin else saved[:1]):
            ref = plan.reference(r["seed"]) if thin else p.lane.run(16,r["seed"],deferred=True,repair_profile=True)
            validate(r,x,ref,p.sizes)
    digest = hashlib.sha256()
    calls = []
    for r, x in saved:
        digest.update(np.asarray(x,dtype="<u4").tobytes())
        intervals = r.get("windows",[r])
        calls.append(dict(seed=r["seed"], events=r["events"], device_s=r["device_s"],
                          load_s=sum(w["load_s"] for w in intervals),
                          candidates=sum(w["candidates"] for w in intervals),
                          updates=sum(w["updates"] for w in intervals),
                          recalibrations=sum(int(w["recalibrated"]) for w in intervals),
                          replay=r.get("thermal_replay",False), retries=r["udp"]["retries"]))
        if thin:
            calls[-1].update(intervals=len(intervals), misses=r.get("misses"))
        if adaptive:
            calls[-1].update(selection=r["selection"], next_intervals=r["next_intervals"])
            if grouped is not None:
                calls[-1].update(submission=r["submission"],batch_index=r["batch_index"],
                                 batch_groups=r["batch_groups"])
        if windows and variant != VARIANT:
            calls[-1].update({k: sum(w[k] for w in intervals) for k in
                              ("incremental","evaluated","restored","written_lines","setup_beats")})
    events = sum(c["events"] for c in calls)
    device = sum(c["device_s"] for c in calls)
    summary = dict(model=name, T=horizon, windows=windows, trajectories=len(data), species=len(p.lane.initial),
                   reactions=len(p.order), bounds=p.policy, ticket=p.ticket, uploaded=upload,
                   laws=[dict(kind=v.kind, fold=v.fold, power=power, reactions=count)
                         for (v,power),count in Counter(laws.values()).items()] if plan else [],
                   checked_slots=len(data) if thin else 16, checked_boundaries=windows or 1,
                   final_sha256=digest.hexdigest(),
                   first_sha256=hashlib.sha256(np.asarray(final,dtype="<u4").tobytes()).hexdigest(),
                   mean=mean, sd=sd, events=events, compile_s=compiled-start, total_s=elapsed,
                   device_s=device, events_s=events/elapsed, device_events_s=events/device,
                   load_s=sum(c["load_s"] for c in calls), calls=calls)
    if adaptive:
        summary.update(cache_status=p.cache_status, descriptor_warm=row.get("warm_tables"),
                       descriptor_list=row.get("reused_list"))
        summary.update(chosen=plan.steps, layout=p.plan, requested=steps,
                       checked_boundaries=calls[0]["intervals"],
                       interval_checks=sum(c["intervals"] for c in calls))
        if "windows" in saved[-1][0]:
            summary["audit_envelope"]=saved[-1][0]["windows"]
    if windows:
        summary["audit_windows"]=row["windows"]
    if name in GROWTH:
        summary["continuous"]=moments(name)
        if not thin:
            summary["piecewise"]=moments(name,windows)
        reference = summary["continuous" if thin else "piecewise"]
        summary["z"]=(mean[1]-reference["mean"])*sqrt(len(data))/reference["sd"]
    ddr.require_idle(link, variant)
    if ddr.first_fault(link, variant) is not None:
        raise ValueError("latched PL fault")
    return summary


def check(row):
    name, windows = row["model"], row["windows"]
    seeds = SEEDS if name in NETWORKS else range(18001,18257)
    if ((windows is not None and windows not in configurations(name)) or [c["seed"] for c in row["calls"]] != list(seeds)
            or row["trajectories"] != 16*len(seeds)
            or row["checked_slots"] != (row["trajectories"] if windows is None else 16)
            or row["checked_boundaries"] != (row["calls"][0].get("intervals",1) if windows is None else windows or 1)
            or len(row.get("audit_windows",[])) != (windows or 0)
            or sum(c["events"] for c in row["calls"]) != row["events"]
            or sum(c["device_s"] for c in row["calls"]) != row["device_s"]
            or not 0 < row["device_s"] <= row["total_s"]
            or row["events"]/row["device_s"] != row["device_events_s"]
            or row["events"]/row["total_s"] != row["events_s"]):
        raise ValueError("invalid measurement")
    if name in GROWTH and abs(row["z"]) > 5:
        raise ValueError("mean outside five reference standard errors")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", choices=CASES, nargs="+")
    ap.add_argument("--reference", action="store_true", help="run continuous-time CPU thinning")
    ap.add_argument("--reverse", action="store_true", help="repeat the transport networks in reverse order")
    ap.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    ap.add_argument("--root", type=Path, default=Path("stage3/build/volume"))
    ap.add_argument("--output", type=Path, default=Path("study/results/w7_volume_board.json"))
    args = ap.parse_args()
    if args.reference:
        args.root.mkdir(parents=True,exist_ok=True)
        for name in NETWORKS:
            result = reference(name,args.directory)
            print(result, flush=True)
            (args.root/f"cpu_{name}.json").write_text(json.dumps(result,allow_nan=False))
    elif args.run:
        args.root.mkdir(parents=True,exist_ok=True)
        link = net.Link()
        try:
            for name in args.run:
                order = configurations(name)
                if args.reverse and name not in NETWORKS:
                    raise ValueError("reverse runs are for the transport experiments")
                for windows in (reversed(order) if args.reverse else order):
                    prefix = "reverse_" if args.reverse else ""
                    path = args.root/f"{prefix}{name}_{windows}.json"
                    if path.exists():
                        continue
                    print("running", name, windows, flush=True)
                    row = measure(link,name,args.directory,windows)
                    check(row)
                    path.write_text(json.dumps(row,allow_nan=False))
                    print("verified",name,windows,row["events"],row["total_s"],row["mean"],row.get("z"),flush=True)
        finally:
            link.close()
    else:
        rows = []
        for name in CASES:
            for windows in configurations(name):
                row = json.loads((args.root/f"{name}_{windows}.json").read_text())
                if (row["model"],row["windows"]) != (name,windows):
                    raise ValueError("wrong measurement")
                check(row)
                if name in NETWORKS:
                    other = json.loads((args.root/f"reverse_{name}_{windows}.json").read_text())
                    check(other)
                    for k in ("model","windows","mean","sd","events","ticket","first_sha256","laws"):
                        if row[k] != other[k]:
                            raise ValueError(f"reverse mismatch {name} {k}")
                    row["reverse"] = other
                    row["thinning"] = json.loads((args.root/f"cpu_{name}.json").read_text())
                    if row["thinning"]["model"] != name:
                        raise ValueError("unexpected CPU reference")
                rows.append(row)
        args.output.write_text(json.dumps(dict(path="10G", image_id=f"{images.RELEASES[VARIANT]:08X}",
                                               server=images.W7_SERVERS[VARIANT], records=rows),
                                          allow_nan=False, indent=2)+"\n")
