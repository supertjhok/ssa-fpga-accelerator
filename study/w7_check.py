"""Compare Design B count banking on the same candidate stream."""
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.run_netstat import resolve
from ssafpga import Model, engines as E
from ssa_model.lane_b import LaneB


def profile(model, horizon, slots, seed, frac, banks, reference=False):
    source = Model.load(resolve(model))
    nw = source.network
    lane = LaneB.compile(nw, horizon, frac)
    result = dict(model=nw.name, species=len(nw.species), reactions=len(nw.reactions),
                  horizon=horizon, slots=slots, seed=seed, rate_fraction=frac, schedules=[])
    first = None
    for b in banks:
        t = time.monotonic()
        run = lane.run(slots, seed, b)
        elapsed = time.monotonic()-t
        cycles = run.pop("issue_cycles")
        # Separate the port ceiling from a conservative drain-and-update
        # schedule. ARM time includes all updates caused by one firing.
        def throughput(service_us):
            cost = run["update_barriers"] * (run["latency"] + 200*service_us)
            return 200e6*run["events"]/(cycles + cost)
        result["schedules"].append(dict(banks=b, issue_cycles=cycles, bank_stalls=run.pop("bank_stalls"),
                                        ideal_events_s_at_200MHz=200e6*run["events"]/cycles, host_s=elapsed,
                                        events_s_by_service_us={str(u): throughput(u) for u in (1, 5, 10)}))
        if first is not None and run != first:
            raise RuntimeError("banking changed the trajectory results")
        first = run
    totals = [x*slots for x in nw.x0]
    for reaction, count in zip(nw.reactions, first["firings"]):
        for i, change in reaction.net().items():
            totals[i] += count*change
    final = np.asarray(first["final"])
    if sum(first["firings"]) != first["events"] or not np.array_equal(final.sum(axis=0), totals):
        raise RuntimeError("firing counts do not reconstruct the final populations")
    if reference:
        if slots < 2:
            raise ValueError("comparison needs at least two slots")
        p = E.Problem(source, horizon)
        engine = E.RssaCpu()
        reason = engine.capable(p) or engine.eligible(p)
        if reason:
            raise RuntimeError(reason)
        other = engine.run(p, slots, seed+1, threads=8).mom
        gap = np.abs(final.mean(axis=0)-other.mean)
        se = np.sqrt((final.var(axis=0, ddof=1)+other.var)/slots)
        if not np.all(np.isfinite(gap+se)) or np.any((se == 0) & (gap != 0)):
            raise RuntimeError("invalid moments or unequal deterministic counts")
        z = gap[se > 0]/se[se > 0]
        result["rssa_cpu"] = dict(seed=seed+1, paths=int(other.n), varying_species=len(z),
                                  max_mean_gap_se=float(z.max(initial=0)),
                                  rms_mean_gap_se=float(np.sqrt(np.mean(z*z))) if len(z) else 0.)
    result.update({k:v for k,v in first.items() if not isinstance(v, list)})
    result.update(acceptance=first["events"]/max(1, first["candidates"]),
                  updates_per_event=first["updates"]/max(1, first["events"]),
                  exits_per_event=first["exits"]/max(1, first["events"]))
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("model", nargs="?", default="egfr_net")
    ap.add_argument("--T", type=float, default=10.)
    ap.add_argument("--slots", type=int, default=64)
    ap.add_argument("--seed", type=int, default=73)
    ap.add_argument("--frac", type=int, default=40)
    ap.add_argument("--banks", nargs="+", type=int, default=[1,2,4])
    ap.add_argument("--out", type=Path)
    ap.add_argument("--reference", action="store_true", help="also compare final means with independent CPU RSSA")
    args = ap.parse_args()
    data = profile(args.model, args.T, args.slots, args.seed, args.frac, args.banks, args.reference)
    text = json.dumps(data, indent=2)
    print(text)
    if args.out:
        args.out.write_text(text+"\n")
