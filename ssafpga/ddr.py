"""PS DDR-backed W7 block selector and model upload over the 10G mailbox."""
from __future__ import annotations

from dataclasses import InitVar, dataclass, replace
from functools import cached_property
import hashlib
import struct
import os
import time
import zlib

from . import ddr_cache, images, net, w7
from ssa_model.lane_b import LaneB
from ssa_model.xoroshiro import stream_states

ACTIVATE = 0x5747443c
PROBE = 0x5747443b
GROUPS = 0x5747443a
ENVELOPE = 0x57474439
THIN = 0x57474438
VOLUME = 0x57474437
BATCH = 0x57474436
STAGE, RUN = 0x57474431, 0x57474432
NO_PIN, SOFTWARE, PROPOSALS = 128, 129, 130
HEADER = 12
THERMAL, RATES, FAULT = 0x57474433, 0x57474434, 0x57474435


class StaleModel(net.NetError):
    """Firmware rejected the model ticket or length before executing a stream."""


class ThermalDrift(net.NetError):
    """The firmware discarded this attempt after a post-run temperature check."""

    def __init__(self, result):
        self.sample = _temperature(result.err[1])
        self.wall_s = result.wall_s
        super().__init__(f"PL DDR calibration drifted by {self.sample['drift_c']:.2f} C during execution")


def pair(v):
    return v & 0xffffffff, (v >> 32) & 0xffffffff


def with_bounds(lane, variant, bounds="auto", *, profile=None, order=None):
    """Select the same envelope for overflow checks, reference and device."""
    if bounds not in ("auto", "legacy", "sparse"):
        raise ValueError("bounds must be auto, legacy or sparse")
    if bounds == "sparse" and variant not in images.SPARSE_IMAGES:
        raise ValueError("sparse bounds require the v28 or later image")
    if bounds == "auto" and variant in images.SPARSE_IMAGES:
        if profile is None:
            from .w7_activity import packed_profile
            profile = packed_profile(lane, order if order is not None else range(len(lane.channels)))
        bounds = w7.ddr_bounds(lane.initial, variant, profile=profile)
    enabled = bounds == "sparse"
    return lane if enabled == lane.sparse_bounds else replace(lane, sparse_bounds=enabled)


@dataclass
class Program:
    lane: LaneB
    plan: dict
    order: list[int]
    sizes: list[int]
    words: list[int]
    ticket: int
    variant: str = images.W7_DDR
    cache_key: str | None = None
    cache_status: str = "disabled"
    rate_request: tuple = ()
    bounds: str = "auto"

    profile: InitVar[dict | None] = None
    fixed_pins: tuple[int, ...] = ()

    def __post_init__(self, profile):
        self.lane = with_bounds(self.lane, self.variant, self.bounds, profile=profile, order=self.order)

    @property
    def policy(self):
        return "sparse" if self.lane.sparse_bounds else "legacy"

    @cached_property
    def positions(self):
        return {original: packed for packed, original in enumerate(self.order)}

    @cached_property
    def payload(self):
        return struct.pack(f"<{len(self.words)}I", *self.words)

    def reprice(self, reactions, *, profile=None, coefficients=None):
        """Update indexed stochastic rates in the existing permutation and numeric format."""
        from ssa_model.lane_b import compile_channel, MAX_RATE
        words = self.words.copy()
        channels = self.lane.channels.copy()
        start = len(words)-9*len(channels)
        pairs = []
        for original, reaction in reactions.items():
            j = self.positions[original]
            old = channels[j]
            coefficient = None if coefficients is None else coefficients[original]
            new = compile_channel(reaction, self.lane.frac, coefficient=coefficient)
            if (old.factors, old.changes) != (new.factors, new.changes):
                raise ValueError("rate update changed topology")
            if new != old:
                channels[j] = new
                words[start+9*j] = new.mantissa | ((new.shift & 255) << 24)
                pairs.append((j, words[start+9*j]))
        if not pairs:
            return self
        payload = bytearray(self.payload)
        for j, rate in pairs:
            struct.pack_into("<I", payload, 4*(start+9*j), rate)
        program = replace(self, lane=replace(self.lane, channels=channels), words=words,
                          ticket=zlib.crc32(payload), cache_key=None, cache_status="rates", rate_request=(),
                          profile=profile, fixed_pins=())
        program.positions = self.positions
        program.payload = bytes(payload)
        # Enabling or disabling channels can change the automatic bounds.
        if program.policy == self.policy:
            high = [self.lane.upper(v) for v in self.lane.initial]
            program.upper_total = self.upper_total + sum(
                channels[j].propensity(high) - self.lane.channels[j].propensity(high) for j, _ in pairs)
        if program.upper_total > MAX_RATE:
            raise OverflowError("W7 initial upper rate sum overflows")
        if self.cache_key:
            program.cache_key = "rates-" + hashlib.sha256(payload).hexdigest()
        if self.variant in images.BURST_IMAGES and 12+2*len(pairs) <= net.PROG_MAX_W:
            program.rate_request = (RATES, self.ticket, len(words), *self.identity, program.ticket,
                                    *program.identity, *(x for pair in sorted(pairs) for x in pair))
        return program

    @cached_property
    def upper_total(self):
        high = [self.lane.upper(v) for v in self.lane.initial]
        return sum(r.propensity(high) for r in self.lane.channels)

    def residency(self, slots):
        if self.fixed_pins:
            return dict(pins=list(self.fixed_pins), source="online", savings_us=[])
        return ddr_cache.residency(self, slots)

    @property
    def hot(self):
        return self.plan["residency"]["block"]

    @property
    def pin_limit(self):
        if self.variant in images.PIPE_IMAGES:
            return 5
        return 4 if self.variant in w7.PROPOSAL_IMAGES else 1

    @property
    def pins(self):
        weights = self.plan["residency"]["weights"]
        return sorted(range(len(weights)), key=weights.__getitem__, reverse=True)[:self.pin_limit]

    @cached_property
    def identity(self):
        if self.variant not in images.AUTO_DDR_IMAGES:
            return ()
        return struct.unpack("<4I", hashlib.sha256(self.payload).digest()[:16])

    def chunks(self):
        step = net.PROG_MAX_W-3-len(self.identity)
        for i in range(0, len(self.words), step):
            yield [STAGE, self.ticket, i, *self.identity, *self.words[i:i+step]]

    def command(self, seed, slots, mode=None, first=0):
        extra = []
        if self.variant in w7.PROPOSAL_IMAGES:
            if mode != SOFTWARE:
                if mode is None and self.variant in images.AUTO_DDR_IMAGES:
                    mode = self.residency(slots)["pins"]
                pins = self.pins if mode is None else mode
                if (not isinstance(pins, (list, tuple)) or len(pins) > self.pin_limit or len(set(pins)) != len(pins)
                        or any(not 0 <= b < len(self.sizes) for b in pins)):
                    raise ValueError(f"expected up to {self.pin_limit} distinct resident blocks")
                extra = [0]*((self.pin_limit+3)//4)
                for i, b in enumerate(pins):
                    extra[i//4] |= (128+b) << (8*(i%4))
                mode = PROPOSALS
        elif mode is None:
            mode = self.hot
        elif mode not in (NO_PIN, SOFTWARE) and not 0 <= mode < len(self.sizes):
            raise ValueError("invalid resident block")
        if not (1 <= slots <= 16 and 0 <= first <= 2**64-slots and 0 <= seed < 2**64):
            raise ValueError("expected 1..16 slots, unsigned 64-bit seed and stream indices")
        seeds = [w for state in stream_states(seed, first+slots, first) for x in state for w in pair(x)]
        scale = self.lane.frac+self.lane.ft
        return [RUN, self.ticket, len(self.words), mode, slots, scale | (self.lane.sparse_bounds << 7),
                *pair(self.lane.end), *self.identity, *seeds, *extra]


def compile_model(model, horizon, capacity=4096, variant=images.W7_DDR, *, cache=None, lane=None, bounds="auto", profile=None):
    """Compile a DDR job. v28 supports auto, sparse and legacy envelopes."""
    if variant in images.SPARSE_IMAGES and profile is None:
        if bounds != "auto":
            profile = dict(sparse=bounds == "sparse")
        else:
            from .w7_activity import classify
            profile = getattr(model, "ddr_profile", None) or classify(model.network, horizon, lane=lane)
    program = _cached_model(model, horizon, capacity, variant, cache, lane, profile)
    return program if bounds == "auto" else replace(program, bounds=bounds)


def _cached_model(model, horizon, capacity, variant, cache, lane, profile):
    """Reuse an immutable packed model. Seed, stream offset and pins are job inputs."""
    if variant not in w7.DDR_IMAGES:
        raise ValueError("expected a DDR image")
    if cache is None:
        cache = variant in images.AUTO_DDR_IMAGES
    if not cache or os.environ.get("SSA_MODEL_CACHE") == "off":
        return _compile(model, horizon, capacity, variant, lane, profile)
    key = ddr_cache.key(model.network, horizon, capacity)
    program = ddr_cache.lookup(key, variant, profile=profile)
    if program is None:
        program = _compile(model, horizon, capacity, variant, lane, profile)
        program.cache_key = key
        try:
            ddr_cache.save(program)
            program.cache_status = "miss"
        except OSError:
            program.cache_status = "unavailable"
    return program


def _compile(model, horizon, capacity, variant, lane, profile, *, planner=None):
    from study.w7_partition import plan
    lane = lane or LaneB.compile(model.network, horizon)
    n, m = len(lane.initial), len(lane.channels)
    if n > w7.species_limit(variant) or m > w7.ddr_limit(variant):
        raise ValueError(f"DDR image supports {w7.species_limit(variant)} species and {w7.ddr_limit(variant)} reactions")
    report, layouts = (planner or plan)(model, horizon, capacity, extended_ddr=n > 2048)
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
    return Program(lane, report, order, sizes, words, ticket, variant, profile=profile)


def require_idle(link, variant=images.W7_DDR):
    if not w7.serving(link, variant=variant) or not w7.idle(link):
        raise net.NetError(f"expected idle DDR server v{images.W7_SERVERS[variant]}")


class HardwareFault(net.NetError):
    """Failure of a PL job, optionally including the first-fault registers."""

    def __init__(self, status, context=None):
        self.status = status
        self.context = context
        detail = f" {context}" if context is not None else ""
        super().__init__(f"DDR job failed: (46, {status}){detail}")


def decode_fault(words):
    """Decode registers 160..167. Only a corrupt read identifies a returned line."""
    if len(words) != 8:
        raise net.NetError("invalid W7 fault snapshot length")
    head, lines, slots, candidates, events, thermal, info, repair = words
    if not head:
        return None
    if not head >> 31 or not head & 0xfff:
        raise net.NetError("invalid W7 fault header")
    names = ("dram_integrity", "hp", "cold_selector", "repair", "scan_not_ready",
             "rate_range", "read_not_ready", "zero_mass", "count_overflow",
             "write_not_ready", "candidate_overflow", "unexpected_replay")
    states = ("idle", "issue", "drain", "check", "cold", "service", "wait_hp", "unknown")
    result = dict(causes=[name for bit, name in enumerate(names) if head & (1 << bit)],
                  state=states[(head >> 12) & 7], cursor=(head >> 15) & 15,
                  replay_slot=(head >> 19) & 15, read_slot=(head >> 23) & 15,
                  write_slot=(head >> 27) & 15, missed=slots >> 16, dirty=slots & 65535,
                  candidates=candidates, events=events, pending=(info >> 27) & 7,
                  loading=bool(info >> 31), lookup=info & 65535, species=((info >> 16) & 2047) | ((repair & 128) << 4),
                  scan_slot=repair >> 27, leaf=(repair >> 8) & 0x7ffff, raw=list(words))
    if head & 1 and info & (1 << 30) and not result["loading"]:
        result["return_line"] = lines & 65535
    if thermal & 4095 and thermal & (4095 << 12):
        result["thermal"] = _temperature(thermal)
    return result


def first_fault(link, variant=images.W7_DDR_GUARD):
    """Read the latest guarded job's snapshot before starting another job."""
    require_idle(link, variant)
    return decode_fault(submit(link, [FAULT, 0, 0, 0]).out)


def submit(link, words):
    # Allow for each independent firmware watchdog (v27 up to 360 s).
    groups = words[1] if len(words) >= 2 and words[0] == BATCH and 1 <= words[1] <= 16 else 1
    if len(words)>=2 and words[0]==GROUPS and 1<=words[1]<=256:
        groups = words[1]
    timeout = 375*groups if words[0] in (RUN, BATCH, THIN, ENVELOPE, GROUPS, VOLUME) else 135
    result = net.run_job(link, words, cb=24, batches=1, poll=.002, timeout=timeout)
    if result.status == net.ST_ERROR and result.err[0] == 43 and words[0] in (RUN, BATCH, THIN, ENVELOPE, GROUPS, VOLUME, RATES):
        raise StaleModel("DDR model no longer staged")
    if result.status == net.ST_ERROR and result.err[0] == 46 and words[0] in (RUN, BATCH, THIN, ENVELOPE, GROUPS, VOLUME):
        raise HardwareFault(result.err[1])
    if result.status == net.ST_ERROR and result.err[0] == 51 and words[0] in (RUN, BATCH, THIN, ENVELOPE, GROUPS, VOLUME):
        raise ThermalDrift(result)
    if result.status != net.ST_DONE:
        raise net.NetError(f"DDR job failed: {result.err}")
    return result


def _temperature(word):
    code, cal = word & 4095, (word >> 12) & 4095
    if not code or not cal:
        raise net.NetError("missing MIG temperature sample")
    step = 503.975 / 4096
    return dict(die_c=code*step-273.15, calibrated_c=cal*step-273.15,
                drift_c=(code-cal)*step, recal_count=word >> 24)


def temperature(link, *, recalibrate=False, variant=None):
    """Read MIG telemetry or request an idle reset and invalidate the PL copy."""
    if variant is None:
        image_id = link.info()["image_id"]
        variant = images.live_variant(link, image_id)
    if variant not in images.MIG_IMAGES:
        raise ValueError("expected a PL DRAM image")
    require_idle(link, variant)
    reply = submit(link, [THERMAL, int(recalibrate), 0, 0])
    if len(reply.out)!=2:
        raise net.NetError("invalid MIG temperature reply")
    before, after = map(_temperature, reply.out)
    if recalibrate and (after["recal_count"] != (before["recal_count"]+1)%256 or abs(after["drift_c"])>3):
        raise net.NetError("MIG calibration did not complete")
    return dict(before=before, after=after, wall_s=reply.wall_s)


def upload(link, program, *, force=False):
    """Make a model active, or force full staging for a reference run."""
    require_idle(link, program.variant)
    start = time.perf_counter()
    chunks = retries = 0
    pool = program.variant in images.RESIDENT_IMAGES
    if not force and (pool or (program.variant==images.W7_DDR_COMPILED and program.cache_status=="hit")):
        # Never trust a host-side residency hint across jobs or resets.
        # A match skips staging only. Every launch still checks the full tag.
        probe = [ACTIVATE if pool else PROBE,program.ticket,len(program.words),*program.identity]
        r = submit(link,probe)
        if r.records not in ((0,1,2) if pool else (0,1)) or r.out or r.flagged or r.events:
            raise net.NetError("invalid DDR probe reply")
        retries += r.udp["retries"]
        if r.records:
            return dict(words=0,chunks=0,retries=retries,wall_s=time.perf_counter()-start,
                        residency="active" if r.records==1 else "switched")
    if not force and program.rate_request:
        try:
            r = submit(link, list(program.rate_request))
        except StaleModel:
            pass  # No mutation or stream launch. Restore the complete target below.
        else:
            count = (len(program.rate_request)-12)//2
            if r.records != count or r.out:
                raise net.NetError("DDR rate acknowledgment mismatch")
            return dict(words=len(program.rate_request), rates=count, chunks=1,
                        retries=retries+r.udp["retries"], wall_s=time.perf_counter()-start, residency="patched")
    for part in program.chunks():
        r = submit(link, part)
        if r.records != part[2]+len(part)-3-len(program.identity) or r.out:
            raise net.NetError("DDR staging acknowledgment mismatch")
        retries += r.udp["retries"]
        chunks += 1
    return dict(words=len(program.words), chunks=chunks, retries=retries, wall_s=time.perf_counter()-start, residency="uploaded")


def _expand(out, start, n, slots):
    """Decode a v27 final population frame. Reject trailing and truncated replies."""
    if len(out) < start or (out[10] & 65535) != n:
        raise net.NetError("invalid W7 population header")
    encoding = out[10] >> 16
    flat = [0]*(slots*n)
    pos = start
    if encoding == 1:
        for row in range(slots):
            for i in range(0, n, 32):
                if pos >= len(out) or out[pos] >> min(n-i, 32):
                    raise net.NetError("invalid W7 population mask")
                mask = out[pos]
                pos += 1
                while mask:
                    bit = mask & -mask
                    if pos >= len(out) or not 0 < out[pos] <= 0xffffff:
                        raise net.NetError("invalid W7 population")
                    flat[row*n+i+bit.bit_length()-1] = out[pos]
                    pos += 1
                    mask ^= bit
    elif encoding == 2:
        bits = buf = 0
        for i in range(n*slots):
            if bits < 24:
                if pos == len(out):
                    raise net.NetError("short W7 population frame")
                buf |= out[pos] << bits
                pos += 1
                bits += 32
            flat[i] = buf & 0xffffff
            buf >>= 24
            bits -= 24
        if buf:
            raise net.NetError("nonzero W7 population padding")
    else:
        raise net.NetError("unknown W7 population encoding")
    if pos != len(out):
        raise net.NetError("long W7 population frame")
    return out[:10] + [n] + out[11:start] + flat


def edge_read_limit(variant, scans, updates):
    if variant == images.W7_DDR_RAPID:
        # A skipped row may prefetch up to four lines, with no updates.
        # A consumed row touches at most two partial lines plus one
        # full line per 16 updates. Each row is counted once in scans.
        return 4*scans + updates//16
    return updates


def restore_counts(values, n, slots):
    pop, bounds, nodes, hot = values
    if (pop > n*slots or bounds > n or nodes > 127+5*4095 or hot > 5*4096):
        raise net.NetError("invalid incremental restoration counters")
    return dict(population_writes=pop, bound_writes=bounds, selector_writes=nodes, hot_writes=hot)


def decode(program, command, out):
    slots, mode = command[4], command[3]
    n, count = len(program.lane.initial), len(program.sizes)
    pins = [mode] if mode < count else []
    if mode == PROPOSALS:
        words = (program.pin_limit+3)//4
        pins = [v-128 for word in command[-words:] for v in word.to_bytes(4, "little") if v]
    header = {
        **dict.fromkeys(images.PREFETCH_IMAGES, 33), **dict.fromkeys(images.II2_IMAGES, 41),
        images.W7_DDR_OVERLAP: 41+2*count, **dict.fromkeys(images.PARALLEL_IMAGES, 44+2*count),
        **dict.fromkeys(images.RESTORE_IMAGES, 48+2*count),
        images.W7_DDR_WIDE: 30, images.W7_DDR_FLOW: 27,
        images.W7_DDR_PIPE: 23, images.W7_DDR_MIG: 22, images.W7_DDR_HP: 18, images.W7_DDR_AUTO: 16,
    }.get(program.variant, HEADER)
    if program.variant in images.EXTENDED_IMAGES:
        out = _expand(out, header+count, n, slots)
    if (len(out) != header+count+n*slots or out[7] != mode or out[10:12] != [n, count]
            or sum(out[header:header+count]) != out[0] or out[4]+out[5] != out[0]
            or out[4] != sum(out[header+b] for b in pins)):
        raise net.NetError("inconsistent DDR selector reply")
    row = dict(bounds=program.policy, candidates=out[0], barriers=out[1], scans=out[2], updates=out[3],
               hits=out[4], misses=out[5], patches=out[6], mode=mode, pins=pins,
               load_s=(out[8] | out[9] << 32)/net.GT_HZ, selections=out[header:header+count])
    if program.variant in images.RESTORE_IMAGES:
        row.update(restore_counts(out[44:48], n, slots))
    parallel = program.variant in images.PARALLEL_IMAGES
    if program.variant in images.PROFILE_IMAGES and mode == PROPOSALS:
        for field, start in (("updates", header-2*count), ("patches", header-count)):
            bank = out[start:start+count]
            if (sum(bank) & 0xffffffff) != row[field]:
                raise net.NetError(f"inconsistent W7 block {field}")
            row["block_"+field] = bank
        if any(p > u for p, u in zip(row["block_patches"], row["block_updates"])):
            raise net.NetError("W7 block patches exceed updates")
    if header >= 16:
        row.update(warm_tables=bool(out[12]), repair_s=out[13]/w7.pl_hz(program.variant),
                   cold_refreshes=out[14], restored=out[15])
        if program.variant in images.DIRECT_DDR_IMAGES:
            if out[14] != (out[5] if mode == PROPOSALS else 0):
                raise net.NetError("DDR descriptor read count mismatch")
            if out[16]%128 or (mode == PROPOSALS and not out[16]) or out[17] not in (0, 1):
                raise net.NetError("invalid HP0 setup counters")
            row.update(cold_refreshes=0, descriptor_reads=out[14], setup_bytes=out[16],
                       reused_list=bool(out[17]))
    if program.variant in images.MIG_IMAGES:
        before, after = map(_temperature, out[18:20])
        recalibrated = before["recal_count"] != after["recal_count"]
        if mode == PROPOSALS:
            if (abs(after["drift_c"]) > 3 or (abs(before["drift_c"]) > 3 and not recalibrated)
                    or (recalibrated and row["warm_tables"])):
                raise net.NetError("invalid PL DDR calibration or restore state")
            max_lines = 64512 if program.variant in images.WIDE_IMAGES else 3*w7.ddr_limit(program.variant)//4
            # v22 can reuse PS tables while refreshing a descriptor prefix.
            partial = program.variant in images.BURST_IMAGES and row["warm_tables"] and out[21]
            max_edges = edge_read_limit(program.variant, row["scans"], row["updates"])
            if (not partial and row["warm_tables"] != (out[21] == 0)) or out[21] > max_lines or out[20] > max_edges:
                raise net.NetError("invalid PL DDR traffic counters")
        if program.variant in images.PIPE_IMAGES:
            if program.variant in images.WIDE_IMAGES:
                if out[27] > out[3] or out[28] > out[5] or out[29] > out[5]:
                    raise net.NetError("invalid v18 spill or overlap counters")
                row.update(metadata_reads=out[27], early_searches=out[28], overlap_rounds=out[29])
            if program.variant in images.PREFETCH_IMAGES:
                if (out[30] > min(out[22], out[27]) or bool(out[30]) != bool(out[27])
                        or out[31] > out[20] + out[27] or (not out[27] and (out[31] or out[32]))):
                    raise net.NetError("invalid repair prefetch counters")
                row.update(peak_metadata_reads=out[30], mixed_reads=out[31], metadata_stall_cycles=out[32])
            if out[22] > (7 if program.variant in images.BURST_IMAGES else 4) or bool(out[22])!=bool(out[14] or out[20]):
                raise net.NetError("invalid outstanding PL DDR read count")
            row.update(peak_reads=out[22])
            if program.variant in images.II2_IMAGES and mode == PROPOSALS:
                launch, gap, edge, token, drain, credit, idle, fast = out[33:41]
                # Counters are unsigned 32-bit clocks. A very long job
                # can wrap the launch and repair totals.
                mask = 0xffffffff
                if (launch != ((out[3]+gap+edge+token+out[32]) & mask) or fast > out[3]
                        or gap != (0 if parallel else out[3]) or (not out[27] and credit)):
                    raise net.NetError("inconsistent W7 repair counters")
                row["repair_cycles"] = dict(launch=launch, issue=out[3], gap=gap, edge_wait=edge,
                    token_wait=token, metadata_wait=out[32], drain=drain, other=(out[13]-launch-drain)&mask,
                    credit_blocked=credit, return_idle=idle, two_clock_issues=fast)
                if parallel:
                    zeros, cleared, adjacent = out[41:44]
                    if (cleared > min(zeros, out[6]) or zeros-cleared > out[3]-out[6]
                            or adjacent+fast > out[3]):
                        raise net.NetError("inconsistent W7 parallel repair counters")
                    row["parallel_repair"] = dict(zero_products=zeros, zero_patches=cleared,
                        multiplies=out[3]-zeros, adjacent_issues=adjacent)
            if program.variant in images.FLOW_IMAGES:
                row["scheduler_cycles"] = dict(zip(("issue", "drain", "cold", "service"), out[23:27]))
        row.update(memory="PL DDR3", thermal_before=before, thermal_after=after,
                   recalibrated=recalibrated, edge_reads=out[20], written_lines=out[21])
    return row, out[header+count:]


def run(link, program, seed, slots, mode=None, first=0):
    return _launch(link, program, seed, slots, mode, first, 1)[0]


def run_groups(link, program, seed, remaining, first=0):
    """Submit up to 16 groups and return only complete acknowledged groups."""
    groups = min(16, remaining//16)
    if program.variant not in images.EXTENDED_IMAGES or groups <= 1:
        return [run(link, program, seed, min(remaining, 16), first=first)]
    return _launch(link, program, seed, 16, None, first, groups)


def _launch(link, program, seed, slots, mode, first, groups):
    require_idle(link, program.variant)
    # Freeze residency for the request. Update it only after every returned
    # group has passed validation.
    pins = program.residency(slots)["pins"] if groups > 1 else mode
    cmds = [program.command(seed, slots, pins, first+slots*i) for i in range(groups)]
    cmd = cmds[0] if groups == 1 else [BATCH, groups, *(word for c in cmds for word in c)]
    recovery = None
    def launch():
        try:
            return submit(link, cmd)
        except HardwareFault as exc:
            if program.variant not in (images.W7_DDR_GUARD, *images.EXTENDED_IMAGES):
                raise
            # Preserve the original job failure even if telemetry is unavailable.
            context = dict(ticket=program.ticket, seed=seed, first=first, slots=slots)
            try:
                context["snapshot"] = first_fault(link, program.variant)
            except (net.NetError, OSError) as err:
                context["snapshot_error"] = str(err)
            raise HardwareFault(exc.status, context) from exc

    start = time.perf_counter()
    try:
        r = launch()
    except ThermalDrift as exc:
        if program.variant not in images.MIG_IMAGES or cmds[0][3] != PROPOSALS:
            raise
        # Only a confirmed discard permits replay. Keep the original ticket,
        # seeds, stream offset and pin list. A second failure propagates.
        recovery = dict(rejected_sample=exc.sample, discarded_s=exc.wall_s,
                        reset=temperature(link, recalibrate=True, variant=program.variant))
        require_idle(link, program.variant)
        r = launch()
    if not 0 < r.records <= slots*groups or r.records % slots or r.drain_s <= 0:
        raise net.NetError("invalid DDR slot count or timing")
    if recovery is not None:
        r.wall_s = time.perf_counter()-start
    rows = []
    pos = ticks = total = 0
    for i in range(r.records//slots):
        if groups == 1:
            frame, events, seconds = r.out, r.events, r.drain_s
            pos = len(frame)
        else:
            if pos+4 > len(r.out):
                raise net.NetError("short DDR batch")
            size, events, lo, hi = r.out[pos:pos+4]
            cycles = lo | hi << 32
            seconds = cycles/net.GT_HZ
            ticks += cycles
            frame = r.out[pos+4:pos+4+size]
            pos += size+4
        row, final = decode(program, cmds[i], frame)
        if seconds <= 0 or events > row["candidates"]:
            raise net.NetError("invalid DDR counters")
        if recovery is not None and i == 0:
            if row["warm_tables"]:
                raise net.NetError("PL DDR tables were not restored after thermal replay")
            row.update(recalibrated=True, thermal_replay=recovery)
        wall = r.wall_s*seconds/r.drain_s
        row.update(events=events, run_s=seconds, wall_s=wall, udp=r.udp if not i else {"requests": 0, "retries": 0},
                   run_events_s=events/seconds, wall_events_s=events/wall, request=int(i==0),
                   result_words=len(frame))
        total += events
        rows.append((row, final))
    if pos != len(r.out) or total != r.events or (groups > 1 and abs(ticks-r.drain_s*net.GT_HZ) > .5):
        raise net.NetError("inconsistent DDR batch")
    if mode is None and program.variant in images.AUTO_DDR_IMAGES:
        row = rows[-1][0]
        ddr_cache.learn(program, slots, row["selections"], row["pins"], row["cold_refreshes"], row=row)
    return rows
