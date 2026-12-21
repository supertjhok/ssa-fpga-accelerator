"""PS DDR-backed W7 block selector and model upload over the 10G mailbox."""
from __future__ import annotations

from dataclasses import dataclass, replace
import struct
import time
import zlib

from . import images, net, w7
from ssa_model.lane_b import LaneB
from ssa_model.xoroshiro import stream_states

STAGE, RUN = 0x57474431, 0x57474432
NO_PIN, SOFTWARE = 128, 129
HEADER = 12


class StaleModel(net.NetError):
    """Firmware rejected the model ticket or length before executing a stream."""


def pair(v):
    return v & 0xffffffff, (v >> 32) & 0xffffffff


@dataclass
class Program:
    lane: LaneB
    plan: dict
    order: list[int]
    sizes: list[int]
    words: list[int]
    ticket: int

    @property
    def hot(self):
        return self.plan["residency"]["block"]

    def chunks(self):
        for i in range(0, len(self.words), net.PROG_MAX_W-3):
            yield [STAGE, self.ticket, i, *self.words[i:i+net.PROG_MAX_W-3]]

    def command(self, seed, slots, mode=None, first=0):
        mode = self.hot if mode is None else mode
        if mode not in (NO_PIN, SOFTWARE) and not 0 <= mode < len(self.sizes):
            raise ValueError("invalid resident block")
        if not (1 <= slots <= 16 and 0 <= first <= 2**64-slots and 0 <= seed < 2**64):
            raise ValueError("expected 1..16 slots, unsigned 64-bit seed and stream indices")
        seeds = [w for state in stream_states(seed, first+slots, first) for x in state for w in pair(x)]
        return [RUN, self.ticket, len(self.words), mode, slots, self.lane.frac+self.lane.ft,
                *pair(self.lane.end), *seeds]


def compile_model(model, horizon, capacity=4096):
    from study.w7_partition import plan
    lane = LaneB.compile(model.network, horizon)
    n, m = len(lane.initial), len(lane.channels)
    if n > 2048 or m > 32768:
        raise ValueError("DDR image supports 2048 species and 32768 reactions")
    report, layouts = plan(model, horizon, capacity)
    layout = layouts[report["chosen"]]
    if report["blocks"] > 128:
        raise ValueError("more than 128 selector blocks")
    order = sorted(range(m), key=layout.__getitem__)
    sizes = [0]*report["blocks"]
    for b in layout:
        sizes[b] += 1
    lane = replace(lane, channels=[lane.channels[j] for j in order])
    words = [n, m, len(sizes), *sizes]
    for p in (lane.cfg.neglog.ln1p, lane.cfg.recip.inv1p):
        if (p.k, p.degree, p.D, p.G) != (8, 2, 24, 4):
            raise ValueError("unsupported time polynomial geometry")
        words.extend(w for row in p.coefs for c in row for w in pair(c))
    words.extend(lane.initial)
    for r in lane.channels:
        words.append(r.mantissa | ((r.shift & 255) << 24))
        for fields in (r.factors, r.changes):
            words.extend(i | ((d & 65535) << 16) for i, d in fields)
            words.extend([0xffffffff]*(4-len(fields)))
    ticket = zlib.crc32(struct.pack(f"<{len(words)}I", *words))
    return Program(lane, report, order, sizes, words, ticket)


def require_idle(link):
    if not w7.serving(link, variant=images.W7_DDR) or not w7.idle(link):
        raise net.NetError("expected idle DDR selector v11")


def submit(link, words):
    result = net.run_job(link, words, cb=24, batches=1, poll=.002, timeout=135)
    if result.status == net.ST_ERROR and result.err[0] == 43 and words[0] == RUN:
        raise StaleModel("DDR model no longer staged")
    if result.status != net.ST_DONE:
        raise net.NetError(f"DDR job failed: {result.err}")
    return result


def upload(link, program):
    require_idle(link)
    start = time.perf_counter()
    chunks = retries = 0
    for part in program.chunks():
        r = submit(link, part)
        if r.records != part[2]+len(part)-3 or r.out:
            raise net.NetError("DDR staging acknowledgment mismatch")
        retries += r.udp["retries"]
        chunks += 1
    return dict(words=len(program.words), chunks=chunks, retries=retries, wall_s=time.perf_counter()-start)


def decode(program, command, out):
    slots, mode = command[4], command[3]
    n, count = len(program.lane.initial), len(program.sizes)
    if (len(out) != HEADER+count+n*slots or out[7] != mode or out[10:12] != [n, count]
            or sum(out[HEADER:HEADER+count]) != out[0] or out[4]+out[5] != out[0]
            or out[4] != (out[HEADER+mode] if mode < count else 0)):
        raise net.NetError("inconsistent DDR selector reply")
    row = dict(candidates=out[0], barriers=out[1], scans=out[2], updates=out[3],
               hits=out[4], misses=out[5], patches=out[6], mode=mode,
               load_s=(out[8] | out[9] << 32)/net.GT_HZ, selections=out[HEADER:HEADER+count])
    return row, out[HEADER+count:]


def run(link, program, seed, slots, mode=None, first=0):
    require_idle(link)
    cmd = program.command(seed, slots, mode, first)
    r = submit(link, cmd)
    row, final = decode(program, cmd, r.out)
    if r.records != slots or r.drain_s <= 0 or r.events > row["candidates"]:
        raise net.NetError("invalid DDR slot count or timing")
    row.update(events=r.events, run_s=r.drain_s, wall_s=r.wall_s, udp=r.udp,
               run_events_s=r.events/r.drain_s, wall_events_s=r.events/r.wall_s)
    return row, final
