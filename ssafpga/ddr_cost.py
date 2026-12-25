"""Run time of a DRAM-backed W7 launch from the work it does, counted by the C reference.

The board's accepted events per second span two orders of magnitude between networks (50 million on BCR,
0.6 million on FceRI gamma 2). Four counters explain them: proposals, proposals from blocks without a resident
sum tree, propensity updates and update barriers. stage1/c/lane_b.c counts them for the same fixed-point job
in about the time the board takes, so a launch is priced without touching the board, whichever image it holds.
"""
from __future__ import annotations

from dataclasses import replace
import subprocess
import time

from . import images

# Microseconds per proposal, non-resident proposal, propensity update and barrier. Non-negative least squares on
# study/results/w7_holdout.json and w7_classifier.json, relative errors, runs under 5 s, without FceRI gamma 2 (kept as a
# check: predicted 1.2 to 1.4 times too long). Every other network left out in turn: 0.82 to 1.24 of its time.
COST_US = {images.W7_DDR_EXT: (.0158, .137, .0117, 1.125),
           images.W7_DDR_SPARSE: (.0181, .2195, .0302, 1.834)}
HOST_S = 5.5e-6         # transfer and unpacking per launch of 16 slots and per species (BCR 6 ms, FceRI 21 ms)
BLOCK = 4096


def _counters(lane, program, seed, timeout):
    r = lane.run(16, seed, deferred=True, timeout=timeout)
    picked = r["selected"]
    if program is not None:
        pins = set(program.residency(16)["pins"])
        misses = at = 0
        for block, size in enumerate(program.sizes):
            if block not in pins:
                misses += sum(picked[at:at+size])
            at += size
    else:
        # The blocks are not planned yet (seconds of work). In input order the five busiest blocks miss 2 to 5
        # times fewer proposals than the planned ones do.
        blocks = sorted((sum(picked[i:i+BLOCK]) for i in range(0, len(picked), BLOCK)), reverse=True)
        misses = min(r["candidates"], 4*sum(blocks[5:]))
    return [r["events"], r["candidates"], misses, r["updates"], r["update_barriers"]]


def launch(lane, program, variant, *, seed=7_000_001, budget=3.0):
    """(seconds per launch of 16 trajectories, events per trajectory), or None if this image has no costs or the
    C reference cannot count the job. A job longer than the budget is counted on two shorter horizons, a factor
    of two apart, and extended by its rate between them."""
    if variant not in COST_US:
        return None
    try:
        work = _counters(lane, program, seed, budget)
    except subprocess.TimeoutExpired:
        work = None
    except (OSError, RuntimeError, ValueError):
        return None
    shift, budget = 0, budget/2
    while work is None:
        shift += 3
        if lane.end >> shift < 1 or shift > 30:
            return None
        early = late = None
        try:
            t0 = time.perf_counter()
            early = _counters(replace(lane, end=lane.end >> shift), program, seed, budget)
            late = early
            # keep doubling the horizon while the next one fits the budget
            while True:
                spent = time.perf_counter() - t0
                if shift <= 1 or (late is not early and 2*spent > budget):
                    break
                t0 = time.perf_counter()
                nxt = _counters(replace(lane, end=lane.end >> (shift-1)), program, seed, budget)
                early, late, shift = late, nxt, shift-1
        except subprocess.TimeoutExpired:
            if late is early:
                continue
        except (OSError, RuntimeError, ValueError):
            return None
        scale = (lane.end - (lane.end >> shift)) / ((lane.end >> shift) - (lane.end >> (shift+1)))
        work = [b + max(0, b-a)*scale for a, b in zip(early, late)]
    events, *counts = work
    run = sum(c*n for c, n in zip(COST_US[variant], counts)) * 1e-6
    return run + HOST_S*len(lane.initial), events/16
