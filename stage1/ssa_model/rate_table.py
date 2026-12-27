"""Tabulated propensity f(u) of a count, or of a weighted sum of two: the specification of the lane's rate-table unit
(stage2/rtl/rate_table.sv is its bit-exact copy, stage1/c/lane_a.c its C copy; docs/rational_lane.md).

A reaction slot with a table takes the place of h_j(x) in lane_a: P_j = C_j * m and exponent ce_j + s, where
f(x) ~= m * 2^(s - bias). The contents are data, so one unit serves Hill activation and repression with any
exponent, Michaelis-Menten, substrate inhibition, or any other nonnegative law of its argument.

The argument (images of revision 5; revision 4 reads one count, u = x):
    u = floor((wa x_a + wb x_b) / 2^6)              14 fraction bits, u < 2^35
with weights wa, wb of 20 fraction bits, wa + wb <= 2^24 (16.0), one pair per window. Weight 1.0 gives u = x.
Address of u, with v = floor(u / 2^14) its integer part:
    v < 64          a = v,                                    t = u mod 2^14
    v >= 64         o = bitlen(v) - 7,  a = 64 (o + 1) + (v >> o) mod 64,  t = (u >> o) mod 2^14
so each octave has 64 segments, every whole u up to 127 has its own entry (t = 0: no interpolation), and
t / 2^14 is the offset within the segment. An entry is 72 bits, {s 7, c2 17 signed, c1 23 signed, c0 25}:
    acc = c1 + floor(c2 t / 2^13)
    m   = floor((c0 2^14 + acc t) / 2^15)          0 <= m < 2^24
At u = x, t is a multiple of 16 and this is revision 4's arithmetic with 10-bit offsets, bit for bit.

The propensity (lane_a.propensities) is P = F m with exponent ce + s + sF, where F is a 17-bit number:
    mode 0  the window's constant C_j                       sF = 0
    mode 1  C_j x_m rounded half up to 17 significant bits
    mode 2  floor(m' / 2^7) of table j + 1, sF = s' + 7     (C_j is not used; reaction j + 1 is a placeholder)
c0 and c1 are in half units of m, c2 in units of m; the host folds the rounding offsets into c0.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

COUNT_BITS, SUB, TB = 17, 6, 14
DEPTH = (1 << SUB) * (COUNT_BITS - SUB + 1)           # 768 entries: every count of one species
FULL = 1024                                           # the memory: arguments below 2^21
WF, W_ONE, W_SUM = 20, 1 << 20, 1 << 24               # weights: fraction bits, 1.0, largest wa + wb
W0, W1, W2, WS = 25, 23, 17, 7
S_MAX = (1 << WS) - 1
XMAX = (1 << COUNT_BITS) - 1


@dataclass(frozen=True)
class Arg:
    """What table j reads and what multiplies it: species a and b (b = -1: none), mode, and mode 1's species m."""
    a: int
    b: int = -1
    mode: int = 0
    m: int = -1


def argument(wa: int, wb: int, xa: int, xb: int) -> int:
    return (wa * xa + wb * xb) >> (WF - TB)


def address(u: int) -> tuple[int, int]:
    v = u >> TB
    o = max(0, v.bit_length() - 1 - SUB)
    return ((o + 1) << SUB | (v >> o) & ((1 << SUB) - 1) if v >> SUB else v), (u >> o) & ((1 << TB) - 1)


def segment(a: int) -> tuple[int, int]:
    """First count and number of counts of entry a."""
    if a < 1 << SUB:
        return a, 1
    u = (a >> SUB) - 1
    return ((1 << SUB) | (a & ((1 << SUB) - 1))) << u, 1 << u


@dataclass(frozen=True)
class RateTable:
    rows: tuple                 # DEPTH or FULL x (c0, c1, c2, s)
    bias: int                   # f(x) = m 2^(s - bias)
    max_rel_err: float          # at the counts checked by fit()

    def __call__(self, x: int) -> tuple[int, int]:
        """(m, s) of a count."""
        return self.at(x << TB)

    def at(self, u: int) -> tuple[int, int]:
        """(m, s) of an argument with TB fraction bits."""
        a, t = address(u)
        c0, c1, c2, s = self.rows[a]
        acc = c1 + ((c2 * t) >> (TB - 1))
        return ((c0 << TB) + acc * t) >> (TB + 1), s

    def value(self, x: int) -> float:
        m, s = self(x)
        return math.ldexp(m, s - self.bias)

    def values(self) -> np.ndarray:
        """The value at every count, 0 .. XMAX."""
        return self.values_at(np.arange(XMAX + 1, dtype=np.int64) << TB)

    def values_at(self, u: np.ndarray) -> np.ndarray:
        """The value at arguments with TB fraction bits."""
        c0, c1, c2, s = (np.array(v, dtype=np.int64) for v in zip(*self.rows))
        v = u >> TB
        o = np.maximum(np.frexp(np.maximum(v, 1).astype(float))[1] - 1 - SUB, 0)
        a = np.where(v < 1 << SUB, v, (o + 1 << SUB) | (v >> o & (1 << SUB) - 1))
        t = u >> o & (1 << TB) - 1
        m = (c0[a] << TB) + (c1[a] + (c2[a] * t >> TB - 1)) * t >> TB + 1
        return np.ldexp(m.astype(float), (s[a] - self.bias).astype(int))

    def words(self) -> list[int]:
        """The 72-bit memory words."""
        return [c0 | (c1 & ((1 << W1) - 1)) << W0 | (c2 & ((1 << W2) - 1)) << (W0 + W1) | s << (W0 + W1 + W2)
                for c0, c1, c2, s in self.rows]


def fit(f, depth: int = DEPTH, real: bool = False, vector: bool = False) -> RateTable:
    """Table of f(u) >= 0. ValueError if f is negative, not finite, or too steep for an entry
    (above 127, a change of more than 1/8 within a 64th of an octave).
    real: the argument takes any value, so every entry interpolates (otherwise only whole ones).
    vector: f takes an array."""
    segs, top, nodes = [], None, []
    for a in range(depth):
        x0, n = segment(a)
        k = min(n, 9)
        xs = ([x0 + n * (0.5 - 0.5 * math.cos(math.pi * i / 8)) for i in range(9)] if real else
              sorted({x0 + (i * (n - 1)) // max(1, k - 1) for i in range(k)}))
        nodes.append((x0, n, xs))
    flat = [x for _, _, xs in nodes for x in xs]
    vals = iter(np.asarray(f(np.array(flat, float)), float).tolist() if vector else map(lambda x: float(f(x)), flat))
    for x0, n, xs in nodes:
        ys = [next(vals) for _ in xs]
        if not all(math.isfinite(y) and y >= 0 for y in ys):
            raise ValueError(f"the law is negative or not finite between counts {x0} and {x0 + n - 1}")
        segs.append((x0, n, xs, ys))
        if max(ys) > 0:
            e = math.frexp(max(ys))[1]
            top = e if top is None else max(top, e)
    if top is None:
        raise ValueError("the law is zero at every count")
    # the largest entry gets s = S_MAX - 1, or S_MAX when it rounds up a binade; small ones lose bits below s = 0
    bias = S_MAX - 1 + 24 - top
    rows, worst = [], 0.0
    for x0, n, xs, ys in segs:
        hi = max(ys)
        if hi == 0:
            rows.append((0, 0, 0, 0))
            continue
        e = math.frexp(hi)[1]
        if hi > math.ldexp(1 - 2.0 ** -20, e):         # rounding must not carry to 2^24
            e += 1
        t = np.array([(x - x0) / n for x in xs])
        deg = min(2, len(xs) - 1)
        for spare in range(9 if real else 1):          # a steep start (u, u^2, ...) gives up mantissa bits for slope
            s = min(S_MAX, max(0, e - 24 + bias + spare))
            y = np.array([math.ldexp(v, bias - s) for v in ys])
            c = np.polynomial.polynomial.polyfit(t, y, deg) if deg else np.array([y[0]])
            c = [float(v) for v in c] + [0.0] * (2 - deg)
            if real and x0 == 0 and ys[0] == 0:        # through zero, and never below it
                b, a = np.linalg.lstsq(np.stack([t, t * t], 1), y, rcond=None)[0]
                c = [0.0, float(b), float(a)] if b >= 0 else [0.0, 0.0, float(y @ t ** 2 / (t ** 2 @ t ** 2))]
            c0 = max(0, round(2 * c[0])) + 1           # + 1: m is rounded, not floored
            c1, c2 = round(2 * c[1] + (0.5 if deg == 2 else 0)), round(c[2])
            if abs(c1) < 1 << (W1 - 1) and abs(c2) < 1 << (W2 - 1) and c0 < 1 << W0:
                break
        else:
            raise ValueError(f"the law is too steep for a table entry near count {x0}")
        rows.append((c0, c1, c2, s))
    tab = RateTable(tuple(rows), bias, 0.0)
    for x0, n, xs, ys in segs:
        for x, y in zip(xs, ys):
            u = min(int(x * (1 << TB)), ((x0 + n) << TB) - 1)
            m, s = tab.at(u)
            if not 0 <= m < 1 << 24:
                raise ValueError(f"table value out of range at count {x}")
            if s and y:
                worst = max(worst, abs(math.ldexp(m, s - bias) / y - 1))
    return RateTable(tab.rows, bias, worst)
