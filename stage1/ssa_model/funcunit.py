"""Fixed-point function units: segmented polynomials, as the hardware computes them (bit-exact).

SegPoly approximates g(x) on [0, 1). Its input is an integer X of `xin` bits (x = X / 2^xin).
- The top k bits select one of 2^k segments.
- The next D bits form t, and delta = t * 2^-(k+D) is the offset within the segment. Bits below
  these are dropped.
- Horner evaluation in integers. Coefficient i is stored at its own scale 2^(F+G-i*k): the term
  c_i * delta^i is below 2^(-i*k), so the low i*k bits of c_i never matter. Each step is then
      acc = C_d;  acc = C_i + round(acc * t / 2^D)  for i = d-1 .. 0
  and the result is rounded to F fractional bits. G guard bits absorb the intermediate roundings.
  Higher-order coefficients are narrower: about 45, 36, 28 bits for F = 40, k = 8, degree 2.
This is the structure of Lee et al. (2006): segment LUT plus a short polynomial. Each multiply is
at most (coefficient width) x D bits, which sets the DSP count.

Coefficients: least-squares fit in float64 at Chebyshev nodes of each segment, then rounded.
float64 limits them to about 2^-50 relative, which is below every F used here.

The two units built on it:
- neglog(U): -ln(u) for u = U / 2^53, U in [1, 2^53]. Leading-zero count, normalise, then
  ln(1 + x) for x in [0, 1).
- recip(A): 1 / A for an integer A >= 1. Normalise, then 1 / (1 + x).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np


def _rshift_round(v: int, s: int) -> int:
    """v / 2^s rounded half up (s >= 0); arithmetic on Python ints, so exact for negative v too."""
    if s <= 0:
        return v << (-s)
    return (v + (1 << (s - 1))) >> s


@dataclass
class SegPoly:
    func: callable
    xin: int          # input fraction bits
    k: int = 8        # segment-index bits
    degree: int = 2
    D: int = 24       # offset bits kept
    F: int = 40       # output fraction bits
    G: int = 4        # guard bits
    coefs: list[list[int]] = field(default_factory=list, repr=False)

    def __post_init__(self) -> None:
        if self.k + self.D > self.xin:
            self.D = self.xin - self.k
        nseg, h = 1 << self.k, 2.0 ** -self.k
        S = self.F + self.G
        n = max(4 * (self.degree + 1), 16)
        nodes = 0.5 * h * (1 - np.cos(np.pi * (np.arange(n) + 0.5) / n))      # Chebyshev on [0, h)
        self.coefs = []
        for s in range(nseg):
            x0 = s * h
            y = np.array([self.func(x0 + d) for d in nodes])
            p = np.polynomial.polynomial.polyfit(nodes, y, self.degree)       # p[i] * delta^i
            self.coefs.append([int(round(c * 2.0 ** (S - i * self.k))) for i, c in enumerate(p)])

    def __call__(self, X: int) -> int:
        s = X >> (self.xin - self.k)
        t = (X >> (self.xin - self.k - self.D)) & ((1 << self.D) - 1)
        c = self.coefs[s]
        acc = c[self.degree]
        for i in range(self.degree - 1, -1, -1):
            acc = c[i] + _rshift_round(acc * t, self.D)
        return _rshift_round(acc, self.G)

    def lut_bits(self) -> int:
        """Coefficient memory: segments x sum of coefficient widths (sign included)."""
        widths = [max(abs(c[i]) for c in self.coefs).bit_length() + 1 for i in range(self.degree + 1)]
        return (1 << self.k) * sum(widths)

    def coef_widths(self) -> list[int]:
        return [max(abs(c[i]) for c in self.coefs).bit_length() + 1 for i in range(self.degree + 1)]


U_BITS = 53                    # uniforms are U / 2^53 with U in [1, 2^53]


@dataclass
class NegLog:
    """-ln(U / 2^53) in fixed point with F fractional bits."""
    k: int = 8
    degree: int = 2
    D: int = 24
    F: int = 40
    G: int = 4

    def __post_init__(self) -> None:
        self.ln1p = SegPoly(math.log1p, xin=U_BITS, k=self.k, degree=self.degree, D=self.D, F=self.F, G=self.G)
        self.ln2 = int(round(math.log(2) * 2 ** self.F))

    def __call__(self, U: int) -> int:
        if U >= 1 << U_BITS:
            return 0
        n = U.bit_length()                       # 1 .. 53
        z1 = U_BITS - n + 1                      # u = f * 2^-z1, f in [1, 2)
        X = (U << z1) - (1 << U_BITS)            # fraction of f, 53 bits
        return z1 * self.ln2 - self.ln1p(X)


RECIP_XIN = 63


@dataclass
class Recip:
    """1/A for integer A >= 1, returned as (R, n) with 1/A ~= R * 2^-F * 2^-(n-1), R in (2^(F-1), 2^F]."""
    k: int = 8
    degree: int = 2
    D: int = 24
    F: int = 34
    G: int = 4

    def __post_init__(self) -> None:
        self.inv1p = SegPoly(lambda x: 1.0 / (1.0 + x), xin=RECIP_XIN, k=self.k, degree=self.degree, D=self.D,
                             F=self.F, G=self.G)

    def __call__(self, A: int) -> tuple[int, int]:
        n = A.bit_length()
        # normalise A to 64 bits: g = A / 2^(n-1) in [1, 2); fraction X has 63 bits
        Xn = (A << (64 - n)) if n <= 64 else (A >> (n - 64))
        X = Xn - (1 << 63)
        return self.inv1p(X), n
