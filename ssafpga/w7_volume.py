"""Experimental time-dependent volume schedules for W7 v31 and later ARM servers.

Input rates are stochastic count rates at t=0. Each reaction may have its
own (V(t)/V(0))**power law. The default for unassigned reactions is fixed.
"""
from dataclasses import dataclass, replace
import math
import struct
from time import perf_counter

from . import ddr, images, net
from ssa_model.lane_b import MAX_RATE


@dataclass(frozen=True)
class Volume:
    """Relative volume at the horizon and interpolation from initial ratio 1."""
    fold: float
    kind: str = "exponential"

    def __post_init__(self):
        if self.kind not in ("exponential", "linear") or not math.isfinite(self.fold) or self.fold <= 0:
            raise ValueError("expected a positive finite fold and linear or exponential growth")

    def average(self, power, left, right):
        """Exact mean rate factor over a normalized time interval."""
        if not 0 <= left < right <= 1 or not math.isfinite(power):
            raise ValueError("invalid relative interval or power")
        if self.fold == 1 or power == 0:
            return 1.
        if self.kind == "exponential":
            z = power*math.log(self.fold)
            h = z*(right-left)
            return math.exp(z*left)*(math.expm1(h)/h if h else 1.)
        a = (1-left)+self.fold*left
        u = (self.fold-1)*(right-left)/a
        if not u:
            return a**power
        log_ratio = math.log1p(u) if u > -1 else math.log(self.fold/a)
        q = power+1
        return (a**power)*(math.expm1(q*log_ratio)/q if q else log_ratio)/u


def _encode(x):
    if not math.isfinite(x) or x <= 0:
        raise ValueError("rate multiplier must be positive and finite")
    m, e = math.frexp(x)
    c = round(m*(1 << 24))
    if c == 1 << 24:
        c >>= 1
        e += 1
    if not -128 <= e-24 <= 127:
        raise OverflowError("volume multiplier outside W7 range")
    return c | (((e-24) & 255) << 24)


def _scaled(channel, word):
    if not channel.mantissa:
        return channel
    # Use exact integer arithmetic independently of the ARM's bit tests.
    product = channel.mantissa*(word & 0xffffff)
    drop = product.bit_length()-24
    c = (product+(1 << (drop-1))) >> drop
    shift = channel.shift+((word >> 24)+128)%256-128+drop
    if c == 1 << 24:
        c >>= 1
        shift += 1
    if not -120 <= shift <= 63:
        raise OverflowError("scaled coefficient outside W7 range")
    return replace(channel, mantissa=c, shift=shift)


def checksum(values):
    result = 2166136261
    for v in values:
        result = ((result ^ int(v))*16777619) & 0xffffffff
    return result


@dataclass(frozen=True)
class Schedule:
    program: ddr.Program
    classes: bytes
    factors: tuple
    ends: tuple
    tables: tuple = ()  # v34 only, one (shift, *knots) per interval

    def lane_at(self, i):
        lane = self.program.lane
        factors = self.factors[i]
        channels = [_scaled(ch, factors[j-1]) if j else ch
                    for ch, j in zip(lane.channels, self.classes, strict=True)]
        return replace(lane, channels=channels, end=self.ends[i])

    def command(self, seed, slots=16, first=0):
        """Each interval uses a disjoint range of jumped RNG streams."""
        n, g = len(self.ends), len(self.factors[0])
        m = len(self.classes)
        padded = self.classes+bytes(-m % 4)
        extra = sum(map(len,self.tables))
        if 4+len(padded)//4+n*(14+4*slots+g)+extra > net.PROG_MAX_W:
            raise ValueError("volume schedule exceeds the 10G mailbox")
        words = [ddr.ENVELOPE if self.tables else ddr.VOLUME, n, g, m, *struct.unpack(f"<{len(padded)//4}I", padded)]
        for i, (ticks, factors) in enumerate(zip(self.ends, self.factors, strict=True)):
            cmd = self.program.command(seed, slots, self.program.pins, first+i*slots)
            cmd[6:8] = ddr.pair(ticks)
            if self.tables:
                words.extend(self.tables[i])
            words.extend(factors)
            words.extend(cmd)
        return words

    def run(self, link, seed, slots=16, first=0):
        """Run one already uploaded model. Include command construction and readback."""
        start = perf_counter()
        cmd = self.command(seed, slots, first)
        ddr.require_idle(link, self.program.variant)
        replay = False
        try:
            r = ddr.submit(link, cmd)
        except ddr.ThermalDrift:
            # The entire transaction was discarded. Retry it once from x0.
            ddr.temperature(link, recalibrate=True, variant=self.program.variant)
            replay = True
            r = ddr.submit(link, cmd)
        return self.decode(cmd,r,seed,slots,first,start,replay)

    def decode(self,cmd,r,seed,slots,first,start,replay):
        width = {images.W7_DDR_VOLUME:10, **dict.fromkeys(images.RESTORE_IMAGES,19)}.get(self.program.variant,15)
        offset = width*len(self.ends)
        if len(r.out) <= offset or r.records != slots:
            raise net.NetError("incomplete volume schedule")
        row, final = ddr.decode(self.program, cmd[-(14+4*slots):], r.out[offset:])
        windows = []
        for j in range(0, offset, width):
            e, c, l, h, a, b, t0, t1, check, updates = r.out[j:j+10]
            before, after = map(ddr._temperature, (t0, t1))
            recal = before["recal_count"] != after["recal_count"]
            if (e > c or not (a or b) or abs(after["drift_c"]) > 3
                    or (abs(before["drift_c"]) > 3 and not recal)):
                raise net.NetError("invalid window timing, counters or calibration")
            windows.append(dict(events=e, candidates=c, updates=updates, checksum=check,
                                load_s=(l+(h << 32))/net.GT_HZ, device_s=(a+(b << 32))/net.GT_HZ,
                                recalibrated=recal))
            if width >= 15:
                warm, touched, restored, lines, beats = r.out[j+10:j+15]
                m = len(self.program.order)
                if (warm not in (0,1) or (warm and (not j or recal)) or touched > m
                        or restored > m or not beats or beats%16 or lines > 64512
                        or (not warm and (touched != m or restored != m))):
                    raise net.NetError("invalid boundary work counters")
                windows[-1].update(incremental=bool(warm), evaluated=touched, restored=restored,
                                   written_lines=lines, setup_beats=beats)
                if width == 19:
                    windows[-1].update(ddr.restore_counts(r.out[j+15:j+19], len(self.program.lane.initial), slots))
        if (sum(w["events"] for w in windows) != r.events
                or abs(sum(w["device_s"] for w in windows)-r.drain_s) > 1/net.GT_HZ
                or windows[-1]["checksum"] != checksum(final)
                or windows[-1]["candidates"] != row["candidates"]):
            raise net.NetError("inconsistent volume reply")
        return dict(windows=windows, seed=seed, slots=slots, first=first, events=r.events,
                    thermal_replay=replay, device_s=r.drain_s, job_s=r.job_s,
                    wall_s=perf_counter()-start, udp=r.udp), final

    def verify(self, row, final):
        """Fixed-point C replay through all boundaries, outside the timed run."""
        state = None
        slots = row["slots"]
        if len(row["windows"]) != len(self.ends):
            raise ValueError("missing interval")
        for i, window in enumerate(row["windows"]):
            ref = self.lane_at(i).run(slots, row["seed"], first=row["first"]+i*slots,
                                      populations=state, deferred=True,
                                      thinning=(self.tables[i][0], self.classes, self.tables[i][1:])
                                      if self.tables else None)
            state = ref["final"]
            if (any(ref[k] != window[k] for k in ("events", "candidates", "updates"))
                    or checksum(x for pop in state for x in pop) != window["checksum"]):
                raise ValueError(f"window {i} disagrees with C")
        if final != [x for pop in state for x in pop]:
            raise ValueError("final populations disagree with C")


def schedule(program, laws, windows):
    """Map original reaction indices to (Volume, exponent), with equal time windows.

    Use 1-order for conventional local mass action. Set powers explicitly
    for effective laws, surface chemistry and transport. The model ticket,
    original ordering and initial counts always refer to the base upload.
    """
    if program.variant not in images.VOLUME_IMAGES or not isinstance(windows, int) or not 1 <= windows <= 512:
        raise ValueError("expected a v31 or newer volume program and 1..512 windows")
    lane = program.lane
    if lane.end < windows:
        raise ValueError("time resolution too low")
    ids = bytearray(len(program.order))
    groups = {}
    for j, law in laws.items():
        v, power = law
        if j not in program.positions or not isinstance(v, Volume) or not math.isfinite(power):
            raise ValueError("invalid reaction index, volume or power")
        if law not in groups and len(groups) == 255:
            raise ValueError("maximum 255 volume classes")
        ids[program.positions[j]] = groups.setdefault(law, len(groups)+1)
    if not groups:
        raise ValueError("supply at least one volume law")
    edges = [(lane.end*i)//windows for i in range(windows+1)]
    ranges = list(zip(edges[:-1], edges[1:]))
    factors = tuple(tuple(_encode(v.average(p, a/lane.end, b/lane.end)) for v, p in groups)
                    for a, b in ranges)
    # Check the smallest occupancy and the initial bound at the extrema.
    # Subsequent state-dependent range checks remain enabled in hardware.
    # Each power of a positive linear or exponential law is monotone.
    left, right = factors[0], factors[-1]
    high = [lane.upper(x) for x in lane.initial]
    total = 0
    for ch, j in zip(lane.channels, ids, strict=True):
        if j:
            minimum = {s: offset+1 for s, offset in ch.factors}
            for word in (left[j-1], right[j-1]):
                _scaled(ch, word).propensity(minimum)
            total += max(_scaled(ch, word).propensity(high) for word in (left[j-1], right[j-1]))
        else:
            total += ch.propensity(high)
    if total > MAX_RATE:
        raise OverflowError("volume envelope exceeds W7 range")
    return Schedule(program, bytes(ids), factors, tuple(b-a for a, b in ranges))


def lower(model, horizon):
    """Lower mass-action IR with at most one varying volume per rate.
    All initial volume and parameter factors are folded into the base c.
    """
    from .model import Model, _network_of
    ir = model.ir
    if (ir.events or ir.rate_rules or ir.lattice or ir.unsupported or ir.observables
            or any(c.division or c.law.kind not in ("constant", "linear", "exponential")
                   or not math.isfinite(c.size) or c.size <= 0 for c in ir.compartments)
            or any(r.prop.form != "mass_action" for r in ir.reactions)):
        raise ValueError("expected mass action with prescribed volumes and endpoint counts only")
    nw = _network_of(ir)
    laws = {}
    for j, r in enumerate(ir.reactions):
        for key, power in r.prop.scales.items():
            kind, name = key.split(":", 1)
            if kind == "P":
                base = ir.parameters[name]
            elif kind == "V":
                comp = ir.compartment(name)
                base = comp.size
                if power and comp.varies:
                    if j in laws:
                        raise ValueError(f"{r.id}: multiple varying volumes in a single rate")
                    laws[j] = Volume(ir.volume(name, horizon)/base, comp.law.kind), power
            else:
                raise ValueError(f"unsupported scale {key}")
            nw.reactions[j].c *= base**power
    return Model(nw, model.path), laws


def compile_model(model, horizon, windows, *, cache=None, bounds="auto", capacity=4096,
                  variant=images.W7_DDR_VOLUME):
    """Upload the returned schedule's .program once before calling .run()."""
    base, laws = lower(model, horizon)
    program = ddr.compile_model(base, horizon, capacity, variant,
                                cache=cache, bounds=bounds)
    return schedule(program, laws, windows)
