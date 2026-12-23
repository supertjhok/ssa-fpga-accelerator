"""Plan bounded reaction blocks with MFK, then audit repair traffic on independent C streams.

The DDR selector consumes this mapping. The BRAM images service a complete network per lane.
Counts below model a partitioned implementation with multicast. Use repairs
for a common count store or populations for replicated reactant counts.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.run_netstat import Model, resolve
from study.mfk import MFK
from ssa_model.lane_b import LaneB


# Layout hints must be deterministic across hosts. Cap retries as well as
# accepted steps. The stochastic solver always runs to its original horizon.
PILOT_STEPS = 64
PILOT_EVALUATIONS = 512


class _EvaluationLimit(Exception):
    pass


def incidence(network):
    consumers = [[] for _ in network.species]
    sources = []
    for j, rx in enumerate(network.reactions):
        for i in rx.reactants:
            consumers[i].append(j)
        for i, delta in rx.net().items():
            if delta:
                sources.append((j, i, delta))
    return consumers, sources


def predict(model, horizon, sources, *, budget=None):
    """Estimate activity and exits from a bounded diagonal MFK prefix."""
    from scipy.integrate import RK45

    if budget is None:
        budget = {}
    budget.update(limit=min(PILOT_STEPS, budget.get("limit", PILOT_STEPS)),
                  evaluation_limit=min(PILOT_EVALUATIONS, budget.get("evaluation_limit", PILOT_EVALUATIONS)),
                  evaluations=0, steps=0, through=0., horizon=horizon)
    mfk = MFK(model)
    rhs = mfk.rhs("diag")

    def bounded_rhs(t, y):
        if budget["evaluations"] >= budget["evaluation_limit"]:
            raise _EvaluationLimit
        budget["evaluations"] += 1
        return rhs(t, y)

    y0 = np.r_[mfk.x0, np.zeros(mfk.N)]
    times, states = [0.], [y0]
    try:
        ode = RK45(bounded_rhs, 0., y0, horizon, rtol=1e-5, atol=1e-6)
        for _ in range(budget["limit"]):
            message = ode.step()
            if ode.status == "failed":
                raise ValueError(message)
            times.append(ode.t)
            states.append(ode.y)
            budget.update(steps=len(times)-1, through=ode.t)
            if ode.status == "finished":
                break
        budget["stop"] = "horizon" if ode.status == "finished" else "steps"
    except _EvaluationLimit:
        # RK45 can reject many trials within one step. Discard only the
        # incomplete step, keeping the last accepted state for integration.
        budget["stop"] = "evaluations"
    if times[-1] <= 0:
        raise ValueError("no accepted MFK step within layout budget")
    j, i, delta = np.array(sources, dtype=int).reshape(-1, 3).T
    activity = np.zeros(mfk.M)
    exits = np.zeros(len(sources))
    # Trapezoid weights on adaptive steps. Width approximates excursions
    # among slots plus the W7 10% margin. It is a ranking heuristic only.
    dt = np.diff(times)*.5
    for y, t in zip(states, np.r_[dt, 0.] + np.r_[0., dt]):
        mu, var = y[:mfk.N], y[mfk.N:]
        firings = t*np.maximum(mfk.prop(mu, var), 0.)
        activity += firings
        width = 1 + .1*np.maximum(mu, 0.) + 2*np.sqrt(np.maximum(var, 0.))
        exits += firings[j]*np.minimum(1., (delta/width[i])**2)
    if times[-1] < horizon:
        activity *= horizon/times[-1]
        exits *= horizon/times[-1]
    if not (np.isfinite(exits).all() and np.isfinite(activity).all()):
        raise ValueError("nonfinite MFK pilot")
    return activity, exits


def pack(m, capacity, consumers, sources, weights, *, density):
    """Keep users of a high-weight species together and include its major writers."""
    total = np.zeros(len(consumers))
    senders = [Counter() for _ in consumers]
    for (j, i, _), w in zip(sources, weights):
        total[i] += w
        senders[i][j] += w
    # No padding. All but the last block are full, so sorting by block
    # gives a dense permutation of the original descriptor addresses.
    remaining = [min(capacity, m-k) for k in range(0, m, capacity)]
    block = [-1]*m
    def priority(i):
        return -total[i]/(max(1, len(consumers[i])) if density else 1)

    for i in sorted(range(len(consumers)), key=priority):
        if not consumers[i] or not total[i]:
            continue
        members = set(consumers[i])
        existing = Counter(block[j] for j in members if block[j] >= 0)
        readers = sorted((j for j in members if block[j] < 0), key=lambda j: (-senders[i][j], j))
        writers = [j for j, _ in senders[i].most_common() if j not in members and block[j] < 0]
        while readers or writers:
            available = [b for b, room in enumerate(remaining) if room]
            if not readers:
                # A writer alone on another page cannot make a repair local.
                available = [b for b in available if existing[b]]
                if not available:
                    break
            b = max(available, key=lambda p: (existing[p] > 0, remaining[p] >= len(readers),
                                               existing[p], remaining[p], -p))
            take = min(len(readers), remaining[b])
            for j in readers[:take]:
                block[j] = b
            del readers[:take]
            existing[b] += take
            remaining[b] -= take
            take = min(len(writers), remaining[b])
            for j in writers[:take]:
                block[j] = b
            del writers[:take]
            remaining[b] -= take
    space = (b for b, free in enumerate(remaining) for _ in range(free))
    for j, b in enumerate(block):
        if b < 0:
            block[j] = next(space)
    return block


def traffic(block, consumers, origins):
    """One notification per remote block with at least one dependent reaction."""
    readers = [Counter(block[j] for j in row) for row in consumers]
    fanout = [sum(row.values()) for row in readers]
    messages = remote = updates = 0
    for j, i, count in origins:
        b = block[j]
        messages += count*(len(readers[i]) - int(b in readers[i]))
        remote += count*(fanout[i] - readers[i][b])
        updates += count*fanout[i]
    return dict(messages=messages, remote_updates=remote, updates=updates)


def split(block, addresses, limit, priority=None):
    """Split oversized blocks at local count capacity, keeping hot reactions together."""
    pages = [[] for _ in range(max(block)+1)]
    for j, b in enumerate(block):
        pages[b].append(j)
    result = [-1]*len(block)
    sizes = []
    for page in pages:
        if priority is not None:
            page.sort(key=lambda j: -priority[j])
        bins = []
        for j in page:
            if len(addresses[j]) > limit:
                raise ValueError("species limit too small for one reaction")
            # Input order is the sequential baseline. Clustered candidates
            # can reuse local species even after the first page fills.
            b = len(bins)
            if priority is not None:
                for k, seen in enumerate(bins):
                    if len(seen) + len(addresses[j] - seen) <= limit:
                        b = k
                        break
            elif bins and len(bins[-1]) + len(addresses[j] - bins[-1]) <= limit:
                b -= 1
            if b == len(bins):
                bins.append(set())
            bins[b].update(addresses[j])
            result[j] = len(sizes)+b
        sizes.extend(map(len, bins))
    return result, sizes


def plan(model, horizon, capacity, objective="repairs", species_limit=512, *, extended_ddr=False):
    """Choose an order using only the model, horizon and block capacity."""
    if extended_ddr:
        # All selector pages address the same global population memory.
        species_limit = 4096
    if not 0 < capacity <= 4096 or not 0 < species_limit <= (4096 if extended_ddr else 512):
        raise ValueError("expected 1..4096 reactions and 1..512 species per block")
    if not 0 < horizon < math.inf or not model.network.reactions:
        raise ValueError("positive finite horizon and at least one reaction required")
    if objective not in ("repairs", "populations"):
        raise ValueError("unknown traffic objective")
    t0 = time.perf_counter()
    nw = model.network
    m = len(nw.reactions)
    consumers, sources = incidence(nw)
    unit = np.ones(len(sources))
    weights = {"topology": unit}
    budget = {}
    try:
        activity, exits = predict(model, horizon, sources, budget=budget)
        weights.update(mfk_activity=[activity[j] for j, _, _ in sources], mfk_excursions=exits)
        pilot = dict(mode="diag", expected_events=float(activity.sum()))
    except (ValueError, FloatingPointError, OverflowError) as exc:
        activity = np.ones(m)
        pilot = dict(mode="topology", reason=str(exc))
        budget.setdefault("stop", "fallback")
    pilot["prefix"] = budget
    pilot["wall_s"] = time.perf_counter()-t0
    addresses = [set(rx.reactants) | set(rx.net()) for rx in nw.reactions]
    layouts, sizes = {}, {}
    original = [j//capacity for j in range(m)]
    layouts["input"], sizes["input"] = split(original, addresses, species_limit)
    if len(sizes["input"]) > math.ceil(m/capacity):
        # Control for the benefit of reusing partially filled pages alone.
        layouts["first_fit"], sizes["first_fit"] = split(original, addresses, species_limit, np.zeros(m))
    for label, values in weights.items():
        priority = np.zeros(m)
        for (j, _, _), v in zip(sources, values):
            priority[j] += v
        for density in (False, True):
            key = label+("_density" if density else "")
            block = pack(m, capacity, consumers, sources, values, density=density)
            layouts[key], sizes[key] = split(block, addresses, species_limit, priority)
    scores, choices = {}, {}
    for metric, weight in (("repairs", "mfk_excursions"), ("populations", "mfk_activity")):
        origins = [(j, i, float(v)) for (j, i, _), v in zip(sources, weights.get(weight, unit))]
        costs = {key: traffic(b, consumers, origins)["messages"] for key, b in layouts.items()}
        scores[metric] = costs
        choices[metric] = min(costs, key=costs.get)
    best = choices[objective]
    # Residency is per reaction, not per outgoing edge. A channel with
    # multiple changed species contributes its activity exactly once.
    mass = np.bincount(layouts[best], weights=activity)
    hot = int(np.argmax(mass))
    residency = dict(block=hot, weight="expected_firings" if pilot["mode"] == "diag" else "size",
                     share=float(mass[hot]/mass.sum()) if mass.sum() else 0., weights=mass.tolist())
    return dict(pilot=pilot, capacity=capacity, blocks=len(sizes[best]), objective=objective,
                residency=residency,
                species_limit=species_limit, max_species=max(sizes[best]),
                block_counts={k: len(v) for k, v in sizes.items()},
                predicted_cost=scores, choices=choices, chosen=best, plan_s=time.perf_counter()-t0), layouts


def audit(model, horizon, capacity, seeds, frac=40, objective="repairs", species_limit=512):
    report, layouts = plan(model, horizon, capacity, objective, species_limit)
    print("Plan before C replay", report, flush=True)
    lane = LaneB.compile(model.network, horizon, frac)
    readers, sources = incidence(model.network)
    runs = []
    with ThreadPoolExecutor(min(len(seeds), 4)) as pool:
        for seed, run in zip(seeds, pool.map(lambda s: lane.run(seed=s, deferred=True), seeds)):
            origins = run["repair_origins"]
            measured = {key: traffic(b, readers, origins) for key, b in layouts.items()}
            changes = [(j, i, run["firings"][j]) for j, i, _ in sources if run["firings"][j]]
            for key, b in layouts.items():
                measured[key]["population_messages"] = traffic(b, readers, changes)["messages"]
                load = Counter()
                for page, proposals in zip(b, run["selected"]):
                    load[page] += proposals
                measured[key]["peak_candidates"] = max(load.values())
            if any(t["updates"] != run["updates"] for t in measured.values()):
                raise RuntimeError("independent dependency count disagrees with the C model")
            runs.append(dict(seed=seed, events=run["events"], candidates=run["candidates"],
                             pauses=run["update_barriers"],
                             scans=sum(v for _, _, v in origins), traffic=measured))
    totals = {metric: {k: sum(r["traffic"][k][field] for r in runs) for k in layouts}
              for metric, field in (("repairs", "messages"), ("populations", "population_messages"))}
    sums = totals[objective]
    report.update(T=horizon, reactions=len(lane.channels), species=len(lane.initial), frac=frac,
                  runs=runs, total_messages=totals, baseline_reduction=(
                      1-sums[report["chosen"]]/sums["input"] if sums["input"] else None))
    return report, layouts[report["chosen"]]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("model")
    ap.add_argument("--T", type=float, required=True)
    ap.add_argument("--capacity", type=int, default=256)
    ap.add_argument("--species-limit", type=int, default=512)
    ap.add_argument("--objective", choices=("repairs", "populations"), default="repairs")
    ap.add_argument("--seeds", type=int, nargs="+", default=[73, 79, 89])
    ap.add_argument("--frac", type=int, default=40)
    ap.add_argument("--output", type=Path)
    ap.add_argument("--order", type=Path, help="write original reaction indices grouped by block")
    ap.add_argument("--plan-only", action="store_true", help="skip the stochastic C audit")
    args = ap.parse_args()
    model = Model.load(resolve(args.model))
    if args.plan_only:
        report, layouts = plan(model, args.T, args.capacity, args.objective, args.species_limit)
        blocks = layouts[report["chosen"]]
        report.update(T=args.T, reactions=len(blocks), species=len(model.network.species))
        print("Predicted layout", report)
    else:
        report, blocks = audit(model, args.T, args.capacity, args.seeds, args.frac,
                               args.objective, args.species_limit)
        print(report["total_messages"], report["baseline_reduction"])
    report["model"] = args.model
    if args.order:
        pages = [[] for _ in range(report["blocks"])]
        for j, b in enumerate(blocks):
            pages[b].append(j)
        args.order.write_text(json.dumps(pages)+"\n")
    if args.output:
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
