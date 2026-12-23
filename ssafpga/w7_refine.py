"""One online partition decision per reusable W7 DDR session.

Only page boundaries move. The global cumulative reaction order, integer
rates, dependency order and production stream offsets stay unchanged.
"""
from dataclasses import replace
from itertools import accumulate
from time import perf_counter
import zlib

from . import images, w7


def _layout(program, sizes, weights, pins):
    """Make a private launch image. Never put experimental hints in the base cache."""
    if (not 1 <= len(sizes) <= 128 or not 1 <= min(sizes) <= max(sizes) <= 4096
            or sum(sizes) != len(program.order) or len(weights) != len(sizes)
            or not 1 <= len(set(pins)) == len(pins) <= program.pin_limit
            or min(pins) < 0 or max(pins) >= len(sizes)):
        raise ValueError("invalid refined page geometry")
    words = program.words
    if sizes != program.sizes:
        words = [*words[:2], len(sizes), *sizes, *words[3+len(program.sizes):]]
    total = sum(weights)
    hot = max(range(len(weights)), key=weights.__getitem__)
    plan = dict(program.plan, blocks=len(sizes), chosen="online",
                residency=dict(block=hot, weight="proposals", weights=weights,
                               share=weights[hot]/total if total else 0.))
    new = replace(program, sizes=sizes, plan=plan, words=words, cache_key=None,
                  rate_request=(), fixed_pins=tuple(pins), profile={"sparse": program.lane.sparse_bounds})
    if words is not program.words:
        new.ticket = zlib.crc32(new.payload)
    return new


def _survey(program, pins):
    # Existing resident pages stay intact. The first normal launch counts
    # proposals on smaller cold pages, with no extra simulation or replay.
    if len(program.order) <= 4096*program.pin_limit:
        return program
    sizes, weights, remap = [], [], {}
    for i, (size, mass) in enumerate(zip(program.sizes, program.plan["residency"]["weights"], strict=True)):
        remap[i] = len(sizes)
        width = size if i in pins else 1024
        for start in range(0, size, width):
            n = min(width, size-start)
            sizes.append(n)
            weights.append(mass*n/size)
    if len(sizes) > 128 or sizes == program.sizes:
        return program
    return _layout(program, sizes, weights, [remap[p] for p in pins])


def survey_worthwhile(program, n, reuse):
    """A coarse first pass keeps large banks useful even if we never re-upload."""
    pilot = program.plan["pilot"]
    if pilot["mode"] != "diag":
        return False
    # Use the same dense-miss prior as DDR residency. Even if each expected
    # firing saved one miss, would the remaining calls repay one upload?
    expected = pilot.get("expected_events", 0)*n*(reuse-1)
    return expected*0.11e-6 >= 2.5e-6*len(program.order)


def windows(sizes, counts, limit):
    """DP for up to limit disjoint contiguous hot intervals of <=4096 leaves.

    Maximize proposal coverage. Break ties by using fewer pins, then
    retaining more free capacity. Keep the measured tiles intact.
    """
    offsets = list(accumulate(sizes, initial=0))
    mass = list(accumulate(counts, initial=0))
    empty = (0, 0, 0, ())
    prev = [empty]*len(offsets)
    for _ in range(limit):
        best = [empty]
        for end in range(1, len(offsets)):
            choice = best[-1]
            for start in range(end-1, -1, -1):
                width = offsets[end]-offsets[start]
                if width > 4096:
                    break
                value, banks, space, spans = prev[start]
                choice = max(choice, (value+mass[end]-mass[start], banks-1, space-width,
                                      spans+((start, end),)))
            best.append(choice)
        prev = best
    pages, weights, pins = [], [], []

    def append(start, end):
        for j in range(start, end):
            if j == start or pages[-1]+sizes[j] > 4096:
                pages.append(0)
                weights.append(0)
            pages[-1] += sizes[j]
            weights[-1] += counts[j]

    last = 0
    for start, end in prev[-1][-1]:
        append(last, start)
        pins.append(len(pages))
        append(start, end)
        last = end
    append(last, len(sizes))
    return pages, weights, pins


def _choose(program, counts, pins, cold_s, repair_s, upload_s, load_s, remaining):
    """Charge pin changes and full uploads against measured exposed stall time."""
    misses = sum(counts)-sum(counts[i] for i in pins)
    note = dict(misses=misses, cold_s=cold_s, repair_s=repair_s, remaining=remaining)
    if not misses or not cold_s or remaining < 1:
        return program, dict(note, action="keep")
    # A repair-heavy launch has less headroom and more uncertain reuse.
    # Discount projected savings up to 2x. Repair counters are launch-wide.
    discount = 1 + repair_s/(repair_s+cold_s)
    price = cold_s/misses*remaining/discount
    ranked = sorted(range(len(counts)), key=lambda i: -counts[i])
    hot = [i for i in ranked[:program.pin_limit] if counts[i]]
    old = sum(counts)-misses
    change = max(load_s, 1.25e-6*len(program.order))
    transfer = max(upload_s, 2.5e-6*len(program.order))
    best = 0.
    action = "keep"
    saved = (sum(counts[i] for i in hot)-old)*price-change
    if saved > best:
        best, action = saved, "pin"
    sizes, weights, merged = windows(program.sizes, counts, program.pin_limit)
    saved = (sum(weights[i] for i in merged)-old)*price-change-transfer
    if sizes != program.sizes and saved > best:
        best, action = saved, "repartition"
        program = _layout(program, sizes, weights, merged)
    elif action == "pin":
        program = _layout(program, program.sizes, counts, hot)
    return program, dict(note, action=action, predicted_net_s=best,
                         pin_cost_s=change, transfer_cost_s=transfer)


def begin(engine, problem, n, reuse):
    """Called only at dispatch, never during planning or image selection."""
    program = engine.program
    if (reuse < 2 or not hasattr(problem, "_session_cache")
            or program.variant not in images.EXTENDED_IMAGES or len(program.sizes) == 1
            or program.cache_status == "rates"):
        return None
    start = perf_counter()
    state = getattr(engine, "_refinement", None)
    if state is None or state[0] is not program:
        if survey_worthwhile(program, n, reuse):
            pins = program.residency(min(n, 16))["pins"]
            engine.program = _survey(program, pins)
        note = dict(action="survey", original_sizes=program.sizes.copy())
        engine._refinement = (engine.program, None)
    else:
        note = dict(action="reuse")
        if state[1] is not None:
            engine.program, note = _choose(program, *state[1], remaining=reuse-1)
            engine._refinement = (engine.program, None)
    return dict(note, planning_s=perf_counter()-start, ticket=engine.program.ticket,
                sizes=engine.program.sizes.copy())


class Counters:
    """Bound memory even for a long increment in a stopping schedule."""

    def __init__(self):
        self.counts = self.pins = None
        self.mixed = False
        self.cold = self.repair = self.updates = 0
        self.load_s = 0.
        self.blocks = {}
        self.cycles = {}
        self.parallel = {}

    def add(self, row):
        if self.counts is None:
            self.counts = [0]*len(row["selections"])
            self.pins = list(row["pins"])
        self.mixed |= self.pins != row["pins"]
        self.counts = [a+b for a, b in zip(self.counts, row["selections"], strict=True)]
        if "block_updates" in row:
            for key in ("block_updates", "block_patches"):
                before = self.blocks.get(key, [0]*len(self.counts))
                self.blocks[key] = [a+b for a, b in zip(before, row[key], strict=True)]
        for key, value in row.get("parallel_repair", {}).items():
            self.parallel[key] = self.parallel.get(key, 0) + value
        for key, value in row["repair_cycles"].items():
            self.cycles[key] = self.cycles.get(key, 0) + value
        self.cold += row["scheduler_cycles"]["cold"]
        self.repair += row["repair_cycles"]["launch"] + row["repair_cycles"]["drain"]
        self.updates += row["updates"]
        self.load_s = max(self.load_s, row["load_s"])


def finish(engine, note, info, rows):
    if note is None and not isinstance(rows, Counters) and not any("repair_cycles" in r for r in rows):
        return
    if isinstance(rows, Counters):
        data = rows
    else:
        data = Counters()
        for row in rows:
            data.add(row)
    if data.counts is None:
        return
    if data.blocks:
        info["block_profile"] = dict(sizes=engine.program.sizes.copy(), selections=data.counts.copy(),
                                     **data.blocks)
    if data.parallel:
        info["parallel_repair"] = data.parallel
    info["repair_cycles"] = data.cycles
    if note is None:
        return
    hz = w7.pl_hz(engine.program.variant)
    cold, repair = data.cold/hz, data.repair/hz
    info["refinement"] = dict(note, selections=data.counts.copy(), measured_cold_s=cold,
                              measured_repair_s=repair, updates=data.updates)
    if note["action"] == "survey" and not data.mixed:
        engine._refinement = (engine.program, (data.counts, data.pins, cold, repair,
                              info["upload_s"], data.load_s))
