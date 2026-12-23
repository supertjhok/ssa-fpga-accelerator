"""Bounded W7 image selection. A pilot never contributes production samples."""
from __future__ import annotations

from dataclasses import replace
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from . import images, w7
from ssa_model.lane_b import EXE, LaneB, MAX_COUNT


def _pilot(lane):
    """Replay two 16-slot prefixes from the same private seed in input order."""
    stats = {}
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"prefix.txt"
        path.write_text(lane.text())
        for policy, flag, variant in (("legacy", "pilot", images.W7_DDR_EXT),
                                      ("sparse", "pilot_sparse", images.W7_DDR_SPARSE)):
            out = subprocess.check_output(
                [str(EXE), str(path), "16", "90210", "4", "0", "1", flag],
                stderr=subprocess.PIPE, timeout=5)
            row = json.loads(out)
            if row.get("pilot") != 1:
                raise ValueError("lane_b lacks pilot support")
            # Approximate issue, two-clock edge repair, pipeline drain and
            # population scan costs. Normalize partial prefixes independently.
            cycles = (4*row["candidates"] + 2*row["updates"] +
                      80*row["barriers"] + 16*row["scans"])
            stats[policy] = {k: row[k] for k in ("events", "candidates", "updates", "scans", "barriers")}
            stats[policy]["cost_ns"] = cycles*1e9/w7.pl_hz(variant)/max(1, row["events"])
    return stats


def _screen(x, reactions):
    """Evaluate only initially enabled channels and dormant first-order rates."""
    # LaneB accepts integer-valued floats as initial populations.
    if any(not isinstance(v, int) for v in x):
        if any(v != int(v) for v in x):
            raise ValueError("expected integral initial counts")
        x = list(map(int, x))
    high = [min(MAX_COUNT, v+(v+9)//10) for v in x]
    tight = [v if v < 8 else h for v, h in zip(x, high)]
    legacy = sparse = dormant = 0.
    for r in reactions:
        if not r.c:
            continue
        if len(r.reactants) == 1:
            i, k = next(iter(r.reactants.items()))
            if not x[i]:
                if k == 1:
                    dormant += r.c
                continue
        a = b = r.c
        for i, k in r.reactants.items():
            if not x[i]:
                a = b = 0.
                break
            a *= math.comb(high[i], k)
            b *= math.comb(tight[i], k)
        legacy += a
        sparse += b
    return dict(legacy_upper=legacy, sparse_upper=sparse, dormant_rate=dormant)


def classify(network, horizon, *, lane=None):
    """Use a cheap one-sided override of the population rule on large networks."""
    start = perf_counter()
    x, reactions = network.x0, network.reactions
    profile = w7.copy_profile(x, reactions=reactions)
    if len(reactions) < 512:
        return profile
    profile.update(population_sparse=profile["sparse"], reason="population", pilot_s=0.)
    if not profile["sparse"]:
        screen = _screen(x, reactions)
        profile.update(screen)
        legacy = screen["legacy_upper"]
        # Require margin beyond the v28 clock penalty before switching.
        threshold = 1.05*w7.pl_hz(images.W7_DDR_EXT)/w7.pl_hz(images.W7_DDR_SPARSE)
        if legacy > threshold*screen["sparse_upper"]:
            profile.update(sparse=True, reason="initial_padding")
        elif legacy and screen["dormant_rate"] > legacy:
            # One copy per initially empty first-order reactant could
            # outweigh the entire initial envelope. Check actual traffic.
            t0 = perf_counter()
            try:
                stats = _pilot(lane or LaneB.compile(network, horizon))
                profile["pilot"] = stats
                if min(r["events"] for r in stats.values()) < 256:
                    profile["reason"] = "short_prefix"
                else:
                    profile.update(reason="pilot", sparse=(
                        stats["legacy"]["cost_ns"] > 1.05*stats["sparse"]["cost_ns"]))
            except (OSError, subprocess.SubprocessError, ValueError, OverflowError) as exc:
                # A missing/old optional C mirror must not prevent a board job.
                profile.update(reason="pilot_unavailable", pilot_error=type(exc).__name__)
            profile["pilot_s"] = perf_counter()-t0
    profile["classifier_s"] = perf_counter()-start
    return profile


def packed_profile(lane, order):
    """Recover input order from a standalone packed program for automatic bounds."""
    from bngnet import Network, Reaction
    base = w7.copy_profile(lane.initial, channels=lane.channels)
    if len(lane.channels) < 512 or base["sparse"]:
        return base
    channels = [None]*len(order)
    for j, ch in zip(order, lane.channels, strict=True):
        channels[j] = ch
    reactions = []
    for ch in channels:
        reactants = {i: offset+1 for i, offset in ch.factors}
        products = reactants.copy()
        for i, delta in ch.changes:
            products[i] = products.get(i, 0)+delta
            if not products[i]:
                del products[i]
        rate = math.ldexp(ch.mantissa, ch.shift-lane.frac)
        c = rate * math.prod(math.factorial(k) for k in reactants.values())
        reactions.append(Reaction(reactants, products, c, rate, ""))
    nw = Network("", [], lane.initial, reactions, {})
    return classify(nw, lane.end/2**lane.ft, lane=replace(lane, channels=channels))
