"""Design B integer model. Prepare static mass-action channels for the SRSSA lane."""
from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import json
import subprocess
import tempfile

from .lane_a import LaneConfig, round_sig
from .xoroshiro import Stream, stream_state

COUNT_BITS = 24
MAX_COUNT = (1 << COUNT_BITS) - 1
MAX_RATE = (1 << 64) - 1
EXE = Path(__file__).resolve().parents[1] / "c" / "lane_b.exe"


@dataclass(frozen=True)
class Channel:
    mantissa: int
    shift: int
    # One factor per consumed molecule. Offset counts earlier uses of the same species.
    factors: tuple[tuple[int, int], ...]
    changes: tuple[tuple[int, int], ...]

    def propensity(self, x):
        p = self.mantissa * math.prod(max(0, x[i] - offset) for i, offset in self.factors)
        q = p << self.shift if self.shift >= 0 else (p + (1 << (-self.shift-1))) >> -self.shift
        if p and not 0 < q <= MAX_RATE:
            raise OverflowError("propensity out of range")
        return q


def compile_channel(r, frac, *, coefficient=None):
    if r.order() > 4 or any(k < 1 for k in r.reactants.values()):
        raise ValueError("Design B supports orders zero through four")
    changes = tuple(sorted(r.net().items()))
    if len(r.reactants.keys() | dict(changes).keys()) > 4:
        raise ValueError("Design B has four count addresses per candidate")
    if any(not -128 <= d <= 127 for _, d in changes):
        raise ValueError("stoichiometric change exceeds signed byte")
    rate = r.c if coefficient is None else coefficient
    if not math.isfinite(rate) or rate < 0:
        raise ValueError("invalid stochastic rate")
    factors = tuple((i, offset) for i, k in sorted(r.reactants.items()) for offset in range(k))
    # Divide by factorials once on the host. The datapath needs only multipliers.
    c = rate / math.prod(math.factorial(k) for k in r.reactants.values())
    m, e = math.frexp(c)
    C = round(m * (1 << 24))
    if C == 1 << 24:
        C >>= 1
        e += 1
    shift = e - 24 + frac
    if r.c and (not C or not -120 <= shift < 64):
        raise ValueError("rate constant cannot be represented")
    chan = Channel(C, shift, factors, changes)
    # Positive propensities must survive quantisation even at minimum occupancy.
    chan.propensity(r.reactants)
    return chan


@dataclass
class LaneB:
    channels: list[Channel]
    initial: list[int]
    frac: int
    ft: int
    end: int
    cfg: LaneConfig
    sparse_bounds: bool = False

    def upper(self, value):
        """Only the small-count policy removes the positive one-copy pad."""
        if self.sparse_bounds and value < 8:
            return value
        return min(MAX_COUNT, value+(value+9)//10)

    @classmethod
    def compile(cls, network, T, frac=40, *, coefficients=None):
        if not (0 < T < 2**60 and 0 <= frac <= 56):
            raise ValueError("invalid horizon or rate fraction bits")
        if not 1 <= len(network.reactions) <= 65536 or not 1 <= len(network.x0) <= 65536:
            raise ValueError("Design B model size out of range")
        if any(not 0 <= x <= MAX_COUNT or x != int(x) for x in network.x0):
            raise ValueError("initial count exceeds 24 bits or is not an integer")
        ft = 62 - max(1, math.ceil(math.log2(T + 1)))
        end = round(T * (1 << ft))
        if not end:
            raise ValueError("horizon rounds to zero")
        if coefficients is None:
            channels = [compile_channel(r, frac) for r in network.reactions]
        else:
            rates = coefficients(ft, end)
            channels = [compile_channel(r, frac, coefficient=c)
                        for r,c in zip(network.reactions, rates, strict=True)]
        return cls(channels, list(map(int, network.x0)), frac, ft, end, LaneConfig())

    def text(self, populations=None, thinning=None):
        version = 1 + int(populations is not None) + 2*int(thinning is not None)
        out = [f"LANE_B {version} {len(self.channels)} {len(self.initial)} {self.frac} {self.ft} {self.end}"]
        for u, extra in ((self.cfg.neglog.ln1p, [self.cfg.neglog.ln2]), (self.cfg.recip.inv1p, [])):
            out.append(" ".join(map(str, [u.xin, u.k, u.degree, u.D, u.F, u.G, *extra])))
            out.extend(" ".join(map(str, row)) for row in u.coefs)
        for row in ([self.initial] if populations is None else populations):
            if len(row) != len(self.initial):
                raise ValueError("invalid population width")
            out.append(" ".join(map(str, row)))
        for c in self.channels:
            line = [c.mantissa, c.shift, len(c.factors), len(c.changes)]
            for pair in c.factors + c.changes:
                line.extend(pair)
            out.append(" ".join(map(str, line)))
        if thinning:
            shift, ids, table = thinning
            if len(ids)!=len(self.channels) or len(table)%512:
                raise ValueError("invalid thinning reference input")
            out.append(" ".join(map(str, (shift,len(table)//512,*ids,*table))))
        return "\n".join(out) + "\n"

    def run(self, slots=64, seed=1, banks=4, *, trace=False, timeout=300, deferred=False, first=0,
            repair_profile=False, populations=None, thinning=None):
        if not (1 <= slots <= 64 and banks in (1, 2, 4, 8) and 0 <= seed < 2**64):
            raise ValueError("expected 1..64 slots, 1/2/4/8 banks and an unsigned 64-bit seed")
        if not 0 <= first <= 2**64-slots:
            raise ValueError("stream range exceeds 64 bits")
        state = list(map(str, stream_state(seed, first))) if first else []
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "lane_b.txt"
            if populations is not None and len(populations) != slots:
                raise ValueError("expected one population row per slot")
            path.write_text(self.text(populations, thinning))
            r = subprocess.run([str(EXE), str(path), str(slots), str(seed), str(banks), str(int(trace)),
                                str(int(deferred)), *state, *(["sparse"] if self.sparse_bounds else []),
                                *(["repairs"] if repair_profile else [])],
                               capture_output=True, text=True, timeout=timeout)
        if r.returncode:
            raise RuntimeError(r.stderr.strip())
        return json.loads(r.stdout)

    def descriptor_words(self):
        """Four little-endian words per channel for the integrated W7 lane."""
        if len(self.channels) > 4096 or len(self.initial) > 512:
            raise ValueError("integrated lane supports 4096 reactions and 512 species")
        for r in self.channels:
            delta = dict(r.changes)
            addr = sorted(delta.keys() | {s for s, _ in r.factors})
            v = sum(s << (9*i) | (delta.get(s, 0) & 255) << (36+8*i) for i, s in enumerate(addr))
            for i in range(4):
                index = addr.index(r.factors[i][0]) if i < len(r.factors) else 4
                v |= index << (68+3*i)
            v |= sum(d << (80+2*i) for i, (_, d) in enumerate(r.factors))
            v |= r.mantissa << 88 | (r.shift & 255) << 112
            yield from ((v >> bit) & 0xffffffff for bit in (0, 32, 64, 96))

    def reference(self, slots, seed, *, deferred=False, on_pause=None, first=0):
        """Independent linear-scan oracle. Rebuild all propensities on every attempt."""
        x = [self.initial.copy() for _ in range(slots)]
        rng = [Stream(*stream_state(seed, first+k)) for k in range(slots)]
        t = [0]*slots
        lo = [v-v//10 for v in self.initial]
        hi = [self.upper(v) for v in self.initial]
        restart = None
        dirty = {}

        def refresh(i):
            live = [row[i] for h, row in enumerate(x) if t[h] < self.end]
            a, b = min(live), max(live)
            lo[i], hi[i] = a-a//10, self.upper(b)

        trace = []
        while min(t) < self.end:
            for k, stream in enumerate(rng):
                if k == restart:
                    for i in {s for row in dirty.values() for s in row}:
                        refresh(i)
                    if on_pause:
                        on_pause(lo, hi, dirty, t)
                    dirty.clear()
                    restart = None
                if t[k] == self.end:
                    continue
                upper = [r.propensity(hi) for r in self.channels]
                total = sum(upper)
                if total > MAX_RATE:
                    raise OverflowError("bound sum overflow")
                if not total:
                    t[k] = self.end
                    continue
                L = self.cfg.neglog((stream.next64() >> 11) + 1)
                R, n = self.cfg.recip(total)
                prod = round_sig(L, 24)*round_sig(R, 24)
                sh = self.ft + self.frac - self.cfg.neglog.F - self.cfg.recip.F - (n-1)
                tau = prod << sh if sh >= 0 else (prod + (1 << (-sh-1))) >> -sh
                t[k] = min(self.end, t[k] + tau)
                if k == restart:
                    for i in {s for row in dirty.values() for s in row}:
                        refresh(i)
                    if on_pause:
                        on_pause(lo, hi, dirty, t)
                    dirty.clear()
                    restart = None
                if t[k] == self.end:
                    continue
                target = (stream.next64() * total) >> 64
                j = 0
                while target >= upper[j]:
                    target -= upper[j]
                    j += 1
                test = (stream.next64() * upper[j]) >> 64
                yes = test < self.channels[j].propensity(x[k])
                trace.append([k, t[k], j, int(yes)])
                if yes:
                    for i, change in self.channels[j].changes:
                        x[k][i] += change
                        if not 0 <= x[k][i] <= MAX_COUNT:
                            raise OverflowError("count overflow")
                        if not lo[i] <= x[k][i] <= hi[i] or (self.sparse_bounds and x[k][i] == 0):
                            if deferred:
                                if restart is None:
                                    restart = k
                                dirty.setdefault(k, []).append(i)
                            else:
                                refresh(i)
        return trace, x
