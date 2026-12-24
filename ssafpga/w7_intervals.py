"""Cost and counter history for programmable W7 candidate-time thinning."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import struct

from . import ddr_cache, images

COUNTS = (1, 2, 4, 8, 16, 32)


def observations(row):
    """Collect proposal and setup counters, excluding wall-clock latency."""
    windows = row.get("windows")
    if windows is not None and len(windows) < 2:
        raise ValueError("expected at least two tightening intervals")
    if windows is None:
        return [1, row["candidates"], row["events"], row.get("setup_bytes", 0)//8]
    return [len(windows), sum(w["candidates"] for w in windows), row["events"],
            sum(w["setup_beats"] for w in windows[1:])//(len(windows)-1)]


def estimate(base, samples, allowed):
    """Score equal intervals from the unsegmented sample and optional follow-ups."""
    n0, proposals, events, beats = samples[0]
    if n0 != 1 or not 0 <= events <= proposals:
        raise ValueError("invalid first-group counters")
    if not proposals:
        return 1
    # Each class contributes less rejection work when its envelope is
    # tightened. Use the largest avoidable fraction as a first estimate.
    excess = max(1-v.average(p,0.,1.)/max(1.,v.fold**p) for v,p in base.groups)
    avoidable = min(proposals-events, proposals*excess)
    # Seconds per subsequent boundary: rate-table transfer, tree refresh
    # and population scans. A split call also loses the reusable prefix.
    boundary = (.00004 + .00016*len(base.groups) + .8e-6*len(base.classes)
                + 1.e-6*len(base.program.lane.initial))
    startup = 90.e-9*beats
    if len(samples) > 1:
        # Compare actual work at the tested interval counts. Estimate
        # each on the same accepted work when the samples are large.
        def cost(sample):
            n,p,a,b = sample
            normalized = p*events/a if min(a, events) >= 1000 else p
            return (18.e-9*normalized + (startup if n>1 else 0.)
                    + (n-1)*(.00016*len(base.groups)+85.e-9*b))

        baseline = cost(samples[0])
        first = samples[1][0]
        if first not in allowed or cost(samples[1]) >= .92*baseline:
            return 1
        # One bounded exploration on a fresh group. No duplicate trajectories.
        if len(samples)==2:
            return first*2 if first*2 in allowed else first
        higher = samples[2][0]
        if higher == 2*first and higher in allowed and cost(samples[2]) < .99*cost(samples[1]):
            return higher
        return first

    def gain(n):
        return 18.e-9*avoidable*(1-1/n) - boundary*(n-1) - (startup if n>1 else 0.)

    best = max(allowed,key=gain)
    # A small predicted saving is easily erased by transfer and submission.
    return best if gain(best) > .08*18.e-9*proposals else 1


def path_for(base, slots, history):
    """Scope feedback to the actual compiled job, independent of its seed."""
    if history is False or (history is None and os.getenv("SSA_MODEL_CACHE") == "off"):
        return None
    folder = ddr_cache.directory() if history is None else Path(history)
    p = base.program
    h = hashlib.sha256(b"W7-intervals-v1")
    h.update(p.payload)
    h.update(struct.pack(f"<{len(base.header)}I",*base.header))
    h.update(json.dumps([images.W7_SERVERS[p.variant], slots, p.policy, p.pins,
                         p.lane.end, p.lane.ft, p.lane.frac,
                         [(v.kind,float(v.fold),float(k)) for v,k in base.groups]]).encode())
    return folder/"intervals"/(h.hexdigest()+".json")


def read(path):
    """Discard partial, damaged, mismatched or out-of-range feedback."""
    if path is None:
        return []
    try:
        if path.stat().st_size > 1024:
            return []
        record = json.loads(path.read_bytes())
        samples = record["samples"]
        if (record["key"] != path.stem or not isinstance(samples,list)
                or not 1 <= len(samples) <= 3):
            return []
        for i, sample in enumerate(samples):
            if not isinstance(sample,list) or len(sample)!=4:
                return []
            if not all(type(x) is int and 0<=x<2**40 for x in sample):
                return []
            n,p,a,b = sample
            if (n not in COUNTS or (n==1)!=(i==0) or a>p or p>=n*2**32 or b>=2**32):
                return []
        if len(samples)==3 and samples[2][0]!=2*samples[1][0]:
            return []
        return samples
    except (OSError,ValueError,TypeError,KeyError,RecursionError):
        return []


def save(path,samples):
    if path is not None:
        try:
            data = json.dumps(dict(key=path.stem,samples=samples)).encode()
            ddr_cache.write(path,data)
        except OSError:
            pass  # Feedback must never prevent the solver returning a result.
