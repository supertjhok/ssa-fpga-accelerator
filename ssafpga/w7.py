"""W7 job protocol over the ZC706 10G mailbox. No per-job board resets."""
from __future__ import annotations

import os
from statistics import median
import time

from . import config, images, net
from ssa_model.xoroshiro import stream_states

IMAGE_ID = images.RELEASES[images.W7]
ARRAY_ID = images.RELEASES[images.W7_ARRAY]
ARRAY_HEADER = 24
FETCH = 0x57475047
BUILDS = {1: images.W7, 4: images.W7_ARRAY, 5: images.W7_SHARED}
PROPOSAL_IMAGES = (*images.AUTO_DDR_IMAGES, images.W7_DDR_PL)
DDR_IMAGES = (*PROPOSAL_IMAGES, images.W7_DDR)
SUPPORTED_IDS = {images.RELEASES[name] for name in
                 (*BUILDS.values(), images.W7_FIVE, images.W7_AUTO, *DDR_IMAGES)}
SLOTS = 64
HEADER = 20
PL_HZ = 200e6


def pl_hz(variant):
    # v28-v30 boot with IO PLL / 6. The ARM global timer stays at 400 MHz.
    return 1e9/6 if variant in images.SPARSE_IMAGES else PL_HZ


def copy_profile(initial, *, reactions=(), channels=()):
    """Estimate typical copies per mutable reactant, including empty pools.

    Network and packed-channel inputs describe the same two sets. Ignore
    disabled reactions, count each pool once, and exclude fixed catalysts
    and product-only sinks. No pilot draws or model-specific parameters.
    """
    used, changed = set(), set()
    for r in reactions:
        if r.c:
            used.update(r.reactants)
            for i, count in r.reactants.items():
                if r.products.get(i) != count:
                    changed.add(i)
            changed.update(r.products.keys() - r.reactants.keys())
    for ch in channels:
        if ch.mantissa:
            for i, _ in ch.factors:
                used.add(i)
            for i, _ in ch.changes:
                changed.add(i)
    active = used & changed
    occupied = [initial[i] for i in active if initial[i] > 0]
    typical = median(occupied) if occupied else 0
    mean = sum(initial) / max(1, len(initial))
    score = typical * len(occupied) / len(active) if active else mean
    return dict(mean=mean, dynamic_reactants=len(active), occupied=len(occupied),
                median_positive=typical, score=score, sparse=bool(score <= 8))


def low_copy(initial, *, profile=None):
    """Counts alone retain the original arithmetic-mean fallback."""
    return profile["sparse"] if profile is not None else sum(initial) <= 8*len(initial)


def ddr_candidates(initial, choices=DDR_IMAGES, *, profile=None):
    """Rank the two measured releases first, then retain the older fallback order."""
    preferred = (images.W7_DDR_EXT, images.W7_DDR_SPARSE)
    if low_copy(initial, profile=profile):
        preferred = preferred[::-1]
    if os.environ.get("SSA_W7_OVERLAP") == "1":
        preferred = (images.W7_DDR_OVERLAP, *preferred)
    if os.environ.get("SSA_W7_PARALLEL") == "1":
        preferred = (images.W7_DDR_PARALLEL, *preferred)
    return tuple(v for v in preferred if v in choices) + tuple(v for v in choices if v not in preferred)


def ddr_bounds(initial, variant, *, profile=None):
    """The automatic envelope used at compilation and reported during planning."""
    return "sparse" if variant in images.SPARSE_IMAGES and low_copy(initial, profile=profile) else "legacy"


def species_limit(variant):
    return 4096 if variant in images.EXTENDED_IMAGES else 2048


def ddr_limit(variant):
    if variant in images.WIDE_IMAGES:
        return 61440
    return 40960 if variant in images.PIPE_IMAGES else 32768


def release(width, private=False, variant=None):
    if variant is not None:
        if private or not ((width == 5 and variant == images.W7_AUTO) or
                           (width == 1 and variant in DDR_IMAGES)):
            raise ValueError("incompatible W7 image selection")
        return variant
    if private and width != 5:
        raise ValueError("only the five-lane image has a private-table comparison build")
    return images.W7_FIVE if private else BUILDS[width]


def image(width=1, private=False, variant=None):
    name = release(width, private, variant)
    path = images.installed(config.ROOT / "stage3/build" / name)
    if (any(not (path / f).is_file() for f in images.FILES)
            or int((path / "image_id.txt").read_text(), 16) != images.RELEASES[name]
            or int((path / "ssajob.version").read_text()) != images.W7_SERVERS[name]):
        raise ValueError("missing or incompatible W7 10G bundle")
    return path


def serving(link, width=1, private=False, variant=None):
    name = release(width, private, variant)
    info = link.info()
    geometry = (ddr_limit(name), species_limit(name)) if name in DDR_IMAGES else (4096, 512)
    return (info["image_id"] == images.RELEASES[name] and info["lanes"] == width
            and (info["M"], info["N"]) == geometry and net.serving(link)
            and link.words(net.A_VERSION, 1) == [images.W7_SERVERS[name]])


def idle(link):
    # The state pair holds the completed sequence first, status second.
    done, status = link.words(net.A_STATE, 2)
    return status != net.ST_RUNNING and done == link.words(net.A_CMD, 2)[1]


def activate(link, width=1, private=False, *, validate=None, variant=None):
    """Switch once from an idle release, rolling back if startup or validation fails."""
    from .engines import Board, foreign_board_tools
    if serving(link, width, private, variant):
        if not idle(link):
            raise net.NetError("W7 board is busy")
        return False
    target = image(width, private, variant)
    old = link.info()["image_id"]
    name = next((n for n, ident in images.RELEASES.items() if ident == old), None)
    if not name or name == release(width, private, variant):
        raise net.NetError("expected an active SSA release or a matching W7 server")
    previous = images.store() / name
    images.verify(previous)
    if (foreign_board_tools() or not net.serving(link)
            or link.words(net.A_VERSION, 1) != [int((previous / "ssajob.version").read_text())]
            or not idle(link)):
        raise net.NetError("cannot switch from a busy or mismatched board")
    Board.loaded = None
    try:
        net.bring_up(target, link)
        if not serving(link, width, private, variant) or not idle(link):
            raise net.NetError("W7 10G server did not start")
        if validate is not None:
            validate(link, width, private)
    except Exception:
        net.bring_up(previous, link)
        raise
    return True


def _encode(lane, seed, first, mode, groups):
    if not (1 <= groups <= 5 and 0 <= seed < 2**64 and 0 <= first <= 2**64-SLOTS*groups):
        raise ValueError("W7 needs 1..5 groups and unsigned 64-bit seed and stream indices")

    def words(v):
        return v & 0xffffffff, v >> 32

    rng = [w for state in stream_states(seed, first + groups*SLOTS, first) for v in state for w in words(v)]
    return [len(lane.initial), len(lane.channels), lane.ft+lane.frac, *words(lane.end),
            mode, *rng, *lane.initial, *lane.descriptor_words()]


def encode(lane, seed, first=0, *, fpga=True, repair=None):
    if repair is None:
        repair = fpga
    if repair and not fpga:
        raise ValueError("FPGA tree repair requires FPGA population reduction")
    return _encode(lane, seed, first, 2 if repair else int(fpga), 1)


def run(link, lane, seed, first=0, *, fpga=True, repair=None):
    """Submit one group. Return the per-job counters and slot-major final populations."""
    if not serving(link) or not idle(link):
        raise net.NetError("W7 needs an idle 10G W7 server v7")
    words = encode(lane, seed, first, fpga=fpga, repair=repair)
    result = net.run_job(link, words, cb=24, batches=1, timeout=30, poll=.001)
    if result.status != net.ST_DONE:
        raise net.NetError(f"W7 job failed with error {result.err[0]} at {result.err[1]}")
    out = result.out
    if len(out) != HEADER + SLOTS*len(lane.initial) or result.records != SLOTS or out[2] != result.events:
        raise net.NetError("W7 result size or event count mismatch")
    cycles, proposals, events, pauses, scans, updates, writes, edges = out[:8]
    load, run_s, drain, scan, repair_s, flush = [
        (out[i] | out[i+1] << 32)/net.GT_HZ for i in range(8, HEADER, 2)]
    active = cycles / PL_HZ
    if not active or not run_s or run_s != result.drain_s:
        raise net.NetError("invalid W7 timing counters")
    if words[5] == 2 and (writes or flush):
        raise net.NetError("unexpected ARM tree writes in FPGA repair mode")
    metrics = dict(reduction="fpga" if fpga else "arm", repair="fpga" if words[5] == 2 else "arm",
                   repair_s=repair_s, flush_s=flush, service_s=run_s-active,
                   cycles=cycles, candidates=proposals,
                   events=events, barriers=pauses, species_scans=scans, recomputed=updates,
                   mass_and_node_writes=writes, edges=edges, load_s=load, run_s=run_s,
                   drain_s=drain, pl_s=active, scan_s=scan, job_s=result.job_s,
                   wall_s=result.wall_s, udp=result.udp,
                   mean_scan_us=scan*1e6/scans if scans else None,
                   mean_pause_us=(run_s-active)*1e6/pauses if pauses else None,
                   pl_candidates_s=proposals/active, pl_events_s=events/active,
                   run_events_s=events/run_s, loaded_events_s=events/(load+run_s+drain),
                   job_events_s=events/result.job_s, wall_events_s=events/result.wall_s)
    return metrics, out[HEADER:]


def run_array(link, lane, seed, first=0, groups=None, *, width=4, private=False,
              variant=None, arm_service=False):
    """Launch consecutive groups together. Fetch each completed bank exactly once."""
    if groups is None:
        groups = width
    if width not in (4, 5) or not 1 <= groups <= width:
        raise ValueError("W7 groups exceed the array width")
    if not serving(link, width, private, variant) or not idle(link):
        version = images.W7_SERVERS[release(width, private, variant)]
        raise net.NetError(f"W7 array needs an idle {width}-lane 10G server v{version}")
    autonomous = variant == images.W7_AUTO and not arm_service
    words = _encode(lane, seed, first, groups | (256 if autonomous else 0), groups)
    pages, counts = [], []
    requests = retries = 0
    job_s = 0.
    size = SLOTS*len(lane.initial)
    ticket = None
    start = time.perf_counter()
    for index in range(groups):
        payload = words if index == 0 else [FETCH, ticket, index]
        result = net.run_job(link, payload, cb=24, batches=1, timeout=30, poll=.001)
        if result.status != net.ST_DONE:
            raise net.NetError(f"W7 array page {index} failed: {result.err}")
        out = result.out
        if (len(out) != ARRAY_HEADER+size or result.records != SLOTS or out[2] != result.events
                or out[6] != index or out[21] != groups or (index and out[20] != ticket)):
            raise net.NetError(f"inconsistent W7 array page {index}")
        ticket = out[20]
        requests += result.udp["requests"]
        retries += result.udp["retries"]
        job_s += result.job_s
        load, run_s, drain, scan, repair, elapsed, service = [
            (out[i] | out[i+1] << 32)/net.GT_HZ for i in (8, 10, 12, 14, 16, 18, 22)]
        if autonomous and service:
            raise net.NetError("unexpected ARM pause service")
        if (not out[0] or not 0 < elapsed <= run_s or result.drain_s != run_s
                or (index and run_s != pages[0]["run_s"])):
            raise net.NetError(f"invalid W7 array timing on page {index}")
        pages.append(dict(lane=index, first=first+index*SLOTS, cycles=out[0],
                          candidates=out[1], events=out[2], barriers=out[3], species_scans=out[4],
                          recomputed=out[5], edges=out[7], pl_s=out[0]/PL_HZ, elapsed_s=elapsed,
                          run_s=run_s, scan_s=scan, repair_s=repair, servicing_s=service,
                          service_s=elapsed-out[0]/PL_HZ, drain_s=drain))
        counts.extend(out[ARRAY_HEADER:])
    wall_s = time.perf_counter()-start
    # Count shared initialization and the concurrent run once. Sum the
    # individual paused intervals separately, since they can overlap.
    totals = {key: sum(p[key] for p in pages) for key in
              ("events", "candidates", "barriers", "species_scans", "recomputed",
               "scan_s", "repair_s", "service_s", "servicing_s", "drain_s")}
    events = totals["events"]
    return dict(first=first, groups=groups, pages=pages, load_s=load, run_s=run_s, job_s=job_s,
                wall_s=wall_s, run_events_s=events/run_s, wall_events_s=events/wall_s,
                udp=dict(requests=requests, retries=retries), **totals), counts
