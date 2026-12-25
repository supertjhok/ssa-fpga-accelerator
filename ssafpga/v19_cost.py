"""Price single-backend exact schedules without launching any pilot trajectories.

The small-model priors come from study/results/v19_ports_{host,board}.json
on the Core Ultra 7 265K, RTX 4060 Ti and W7 v21. They are planning
estimates. A stopping cap is priced at all predeclared looks, even if a
particular run might stop sooner.
"""
from __future__ import annotations

import math
from collections.abc import Mapping
from numbers import Integral


_DEVICES = {"rssa_cpu": "cpu", "ir_ref": "cpu", "dm_gpu": "gpu",
            "board_b": "board", "board": "board"}


def _positive(x):
    return isinstance(x, (int, float)) and 0 < x < math.inf


def _work(p, learned, events):
    if _positive(events):
        return float(events), "hint"
    for name in _DEVICES:
        observed = learned.get(name, {}).get("rate", {}).get("events_per_traj")
        if _positive(observed):
            return float(observed), "logged events"

    # Initial hazards are cheap even for large networks. Correct the
    # integral for first-order depletion when no reaction replenishes
    # that reactant. Coupling and nonlinear channels make this approximate.
    net = p.network
    produced = {i for r in net.reactions for i in r.products}
    linear_loss = {}
    fixed, nonlinear = 0., 0.
    feedback = False
    for r in net.reactions:
        feedback |= any(i in produced for i in r.reactants)
        if r.order() == 1:
            i = next(iter(r.reactants))
            if i not in produced:
                linear_loss[i] = linear_loss.get(i, 0.) + r.c
                continue
        hazard = r.c * math.prod(math.comb(int(net.x0[i]), k) for i, k in r.reactants.items())
        fixed += hazard
        if r.order() > 1:
            nonlinear += hazard
    ev = fixed * p.T + sum(net.x0[i] * -math.expm1(-k * p.T) for i, k in linear_loss.items())
    # Don't recommend CUDA based solely on extrapolating a coupled
    # initial state or substantial nonlinear consumption to the horizon.
    uncertain = feedback or nonlinear * p.T > .1 * ev
    return max(1., ev), "uncertain initial hazards" if uncertain else "initial hazards"


def _history(name, entry, p, board_image_id, threads):
    """Discard incompatible rates and short runs dominated by setup."""
    r = entry.get("rate", {})
    if not _positive(r.get("traj_per_s")) or r.get("wall_s", 0.) < 1.:
        return None
    if name == "board_b" and (board_image_id is None or r.get("image_id") != board_image_id):
        return None
    if name == "board" and r.get("path") != "10G":
        return None
    if name == "dm_gpu" and len(p.times) == 1 and not r.get("exact_ir"):
        # Legacy final-only GPU rates can come from the plain-network kernel.
        return None
    if name in ("rssa_cpu", "ir_ref") and (r.get("scaled_threads") or r.get("threads", 20) != threads):
        return None
    return r


def _estimate(name, p, prefs, batches, events, warm, persistent, lanes, history):
    """Return setup and incremental times. W7 and Design A use only idle live images."""
    setup, fixed, floor = 0., 0., 0.
    threads = max(1, min(20, prefs.threads))
    if name == "rssa_cpu":
        # 12 ms process overhead. The measured single-worker rate is
        # ~22 M events/s, with 300 M/s at 20 threads.
        fixed = .012
        rate = min(22e6 * threads, 300e6) / events
    elif name == "ir_ref":
        setup, fixed, rate = .5, .001, 5e5 * threads / events
    elif name == "dm_gpu":
        # Small IR jobs measured ~138 ms vs a ~13 ms CUDA loop. The
        # high-activity case took ~204 ms in that loop at both 1000
        # and 2048 paths, then ~312 ms at 8192. Conservatively charge
        # additional reaction scans for larger, uncalibrated models.
        # The persistent worker starts in ~150 ms; repeated small
        # requests take ~1.3 ms once the context and model are resident.
        if persistent:
            setup = .15
        fixed = .0013 if persistent else .138
        work = events * max(1., p.M / 2)
        floor = work / 335000.
        rate = 1.7e9 / work
    elif name == "board_b":
        # Each DDR packet carries up to 16 trajectories, including
        # the short final job. The PL DDR model is staged only once.
        small = p.M <= 4096 and p.N <= 512
        setup = .0025 if small else 2.99
        packet = .0021 if small else .013
        rate = (55e6 if small else 5e6) / events
        if history:
            # Measured board throughput already includes packet costs.
            calls = [max(math.ceil(n / 16) * packet, n / history["traj_per_s"]) for n in batches]
        else:
            calls = [math.ceil(n / 16) * packet + n / rate for n in batches]
        return 0. if warm else setup, calls
    else:  # Design A refill and ARM moment drain, measured in engines.Board
        fixed = .05
        from .engines import Board
        rate = min(200e6 * lanes / events, 1. / (Board.record_s(p.N, len(p.times) > 1) * len(p.times)))
    if history:
        rate = history["traj_per_s"]
        if name == "rssa_cpu" and _positive(history.get("fixed_s")):
            fixed = history["fixed_s"]
    tail = 64 * lanes if name == "board" else 0
    calls = [fixed + max(floor, (n + tail) / rate) for n in batches]
    return 0. if warm else setup, calls


def rank(p, prefs, names, batches, *, learned=None, persistent=False, warm=(), events=None,
         extra_s=0., extra_j=0., board_image_id=None, lanes=1, board_choice=None, late=None):
    """Rank the caller's compatible engines for an exact schedule.

    Supply incremental batch counts or a mapping of names to such counts.
    For example, fallback on the reference device may need only the
    remaining paths. Another device must start a fresh exact ensemble.
    An empty schedule for one engine means its exact paths suffice.
    The caller checks capability (including board image, grid, counts and alignment)
    before ranking. No engine is contacted here. Costs returned are for
    the exact work alone. The common costs extra_s/extra_j enter scoring
    and feasibility so that shared hybrid production is counted once.
    late: engine -> why it cannot promise the deadline (Preferences.deadline_p), or an empty string; it
    replaces the comparison of the deadline with the estimated time.
    """
    from .supervise import BOARD_POWER, POWER
    names = tuple(dict.fromkeys(names))
    if not isinstance(batches, Mapping):
        sizes = tuple(batches)
        if not sizes:
            raise ValueError("expected a nonempty schedule")
        batches = dict.fromkeys(names, sizes)
    if not isinstance(lanes, Integral) or lanes < 1:
        raise ValueError("expected a positive lane count")
    learned = learned or {}
    events, source = _work(p, learned, events)
    rows = []
    for name in names:
        device = _DEVICES.get(name)
        if device is None or device not in prefs.devices or name not in batches:
            continue
        sizes = tuple(batches[name])
        if any(isinstance(n, bool) or not isinstance(n, Integral) or n < 1 for n in sizes):
            raise ValueError("expected positive incremental batch counts")
        sizes = list(map(int, sizes))
        entry = learned.get(name, {})
        history = _history(name, entry, p, board_image_id, prefs.threads)
        setup, calls = _estimate(name, p, prefs, sizes, events, name in warm, persistent, lanes, history)
        if device == "board" and board_choice:
            if board_choice["family"] != "ddr":
                from .resident import costs
                history = None  # fresh-stream issue cost includes the partial final lane group
                calls = costs(board_choice["image"], sizes, events)
                setup = 0.
            if name not in warm:
                setup += board_choice["load_s"]
        setup = float(setup) if sizes else 0.
        calls = list(map(float, calls))
        elapsed = setup + sum(calls)
        busy, idle = POWER[device]
        if name == "board_b":
            busy, idle = BOARD_POWER[board_choice["family"] if board_choice else "ddr"]
        if _positive(entry.get("busy_W")):
            busy = entry["busy_W"]
        energy = float(elapsed * (busy + (idle if prefs.energy_basis == "gross" else 0.)))
        reasons = []
        if late is not None:
            if late.get(name):
                reasons.append(late[name])
        elif prefs.deadline_s is not None and elapsed + extra_s > prefs.deadline_s:
            reasons.append("misses the deadline")
        if prefs.energy_j is not None and energy + extra_j > prefs.energy_j:
            reasons.append("over the energy budget")
        defer = bool(sizes and device == "gpu" and not history and source == "uncertain initial hazards")
        rows.append(dict(engine=name, device=device, time_s=elapsed, energy_j=energy, startup_s=setup,
                         calls_s=calls, batches=sizes, events_per_traj=float(events), defer=defer,
                         feasible=not reasons, why=", ".join(reasons),
                         source=("logged rate" if history else "estimate") + " / " + source))
    if not rows:
        return []
    pool = [r for r in rows if r["feasible"]] or rows
    t0, j0 = (min(r[key] for r in pool) for key in ("time_s", "energy_j"))
    weight = min(1., max(0., prefs.weight))
    for row in rows:
        row["score"] = float((1 - weight) * math.log((row["time_s"] + extra_s + 1e-12) / (t0 + extra_s + 1e-12))
                             + weight * math.log((row["energy_j"] + extra_j + 1e-12) / (j0 + extra_j + 1e-12)))
    return sorted(rows, key=lambda r: (not r["feasible"], r["defer"], r["score"]))
