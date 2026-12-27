"""Tabulated propensity f(x) of one species count: the specification of the lane's rate-table unit
(stage2/rtl/rate_table.sv is its bit-exact copy, stage1/c/lane_a.c its C copy; docs/rational_lane.md).

A reaction slot with a table takes the place of h_j(x) in lane_a: P_j = C_j * m and exponent ce_j + s, where
f(x) ~= m * 2^(s - bias). The contents are data, so one unit serves Hill activation and repression with any
exponent, Michaelis-Menten, substrate inhibition, or any other nonnegative law of ONE count.

Address of a count x (0 .. 2^17 - 1):
    x < 64          a = x,                                    t = 0
    x >= 64         u = bitlen(x) - 7,  a = 64 (u + 1) + (x >> u) mod 64,  t = (x mod 2^u) << (10 - u)
so each octave has 64 segments, every count up to 127 has its own entry (t = 0: no interpolation), and
t / 1024 is the offset within the segment. An entry is 72 bits, {s 7, c2 17 signed, c1 23 signed, c0 25}:
    acc = c1 + floor(c2 t / 2^9)
    m   = floor((c0 2^10 + acc t) / 2^11)          0 <= m < 2^24
c0 and c1 are in half units of m, c2 in units of m; the host folds the rounding offsets into c0.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

COUNT_BITS, SUB, TB = 17, 6, 10
DEPTH = (1 << SUB) * (COUNT_BITS - SUB + 1)           # 768 entries
W0, W1, W2, WS = 25, 23, 17, 7
S_MAX = (1 << WS) - 1
XMAX = (1 << COUNT_BITS) - 1


def address(x: int) -> tuple[int, int]:
    if x < 1 << SUB:
        return x, 0
    u = x.bit_length() - 1 - SUB
    return ((u + 1) << SUB) | ((x >> u) & ((1 << SUB) - 1)), (x & ((1 << u) - 1)) << (TB - u)


def segment(a: int) -> tuple[int, int]:
    """First count and number of counts of entry a."""
    if a < 1 << SUB:
        return a, 1
    u = (a >> SUB) - 1
    return ((1 << SUB) | (a & ((1 << SUB) - 1))) << u, 1 << u


@dataclass(frozen=True)
class RateTable:
    rows: tuple                 # DEPTH x (c0, c1, c2, s)
    bias: int                   # f(x) = m 2^(s - bias)
    max_rel_err: float          # at the counts checked by fit()

    def __call__(self, x: int) -> tuple[int, int]:
        """(m, s) of a count."""
        a, t = address(x)
        c0, c1, c2, s = self.rows[a]
        acc = c1 + ((c2 * t) >> (TB - 1))
        return ((c0 << TB) + acc * t) >> (TB + 1), s

    def value(self, x: int) -> float:
        m, s = self(x)
        return math.ldexp(m, s - self.bias)

    def values(self) -> np.ndarray:
        """The value at every count, 0 .. XMAX."""
        c0, c1, c2, s = (np.array(v, dtype=np.int64) for v in zip(*self.rows))
        x = np.arange(XMAX + 1, dtype=np.int64)
        u = np.maximum(np.frexp(np.maximum(x, 1).astype(float))[1] - 1 - SUB, 0)
        a = np.where(x < 1 << SUB, x, (u + 1 << SUB) | (x >> u & (1 << SUB) - 1))
        t = np.where(x < 1 << SUB, 0, (x & (1 << u) - 1) << TB - u)
        m = (c0[a] << TB) + (c1[a] + (c2[a] * t >> TB - 1)) * t >> TB + 1
        return np.ldexp(m.astype(float), (s[a] - self.bias).astype(int))

    def words(self) -> list[int]:
        """The 72-bit memory words."""
        return [c0 | (c1 & ((1 << W1) - 1)) << W0 | (c2 & ((1 << W2) - 1)) << (W0 + W1) | s << (W0 + W1 + W2)
                for c0, c1, c2, s in self.rows]


def fit(f) -> RateTable:
    """Table of f(count) >= 0. ValueError if f is negative, not finite, or too steep for an entry
    (above 127, a change of more than 1/8 within a 64th of an octave)."""
    segs, top = [], None
    for a in range(DEPTH):
        x0, n = segment(a)
        k = min(n, 9)
        xs = sorted({x0 + (i * (n - 1)) // max(1, k - 1) for i in range(k)})
        ys = [float(f(x)) for x in xs]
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
        s = min(S_MAX, max(0, e - 24 + bias))
        y = np.array([math.ldexp(v, bias - s) for v in ys])
        t = np.array([(x - x0) / n for x in xs])
        deg = min(2, len(xs) - 1)
        c = np.polynomial.polynomial.polyfit(t, y, deg) if deg else np.array([y[0]])
        c = [float(v) for v in c] + [0.0] * (2 - deg)
        c0 = round(2 * c[0]) + 1                       # + 1: m is rounded, not floored
        c1, c2 = round(2 * c[1] + (0.5 if deg == 2 else 0)), round(c[2])
        if abs(c1) >= 1 << (W1 - 1) or abs(c2) >= 1 << (W2 - 1) or not 0 <= c0 < 1 << W0:
            raise ValueError(f"the law is too steep for a table entry near count {x0}")
        rows.append((c0, c1, c2, s))
    tab = RateTable(tuple(rows), bias, 0.0)
    for x0, n, xs, ys in segs:
        for x, y in zip(xs, ys):
            m, s = tab(x)
            if not 0 <= m < 1 << 24:
                raise ValueError(f"table value out of range at count {x}")
            if s and y:
                worst = max(worst, abs(math.ldexp(m, s - bias) / y - 1))
    return RateTable(tab.rows, bias, worst)
