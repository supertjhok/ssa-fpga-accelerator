#!/usr/bin/env python3
"""Worst-case and mean rate errors of each Design A number format, computed directly.

Every approximation in the lane is equivalent to running the EXACT SSA on a slightly perturbed model:
propensities a_j(x)(1 + d_j(x)), plus a perturbed waiting-time law. This script bounds d per knob:

  Mc    rate-constant mantissa: |d| <= 2^-(Mc+1), fixed per reaction (a parameter error, like quoting
        c_j to ~Mc*0.3 significant digits)
  Hm    h_j rounded to Hm significant bits: |d| <= 2^-(Hm+1), depends on the state
  W     propensities truncated to W bits below the largest: |d_j| < 2^(E-W) / P_j, i.e. 2^-(W - g)
        for a propensity g binades below the largest (the model's dynamic range sets g)
  Wsel  selection multiply from the top Wsel bits: like W with W -> Wsel
  1/A   the reciprocal unit's relative error (and Wtau rounding of it) scales a0: d depends on A0's
        mantissa, i.e. on the state. Measured here over a dense sweep of mantissas.
  -ln u the waiting time's -ln u unit: an error that depends on u, not the state. Its mean bias
        stretches time uniformly; measured here over a dense sweep of u.

Each line gives the max and mean |d|. A state-dependent |d| of 1e-6 is invisible in any run of up to
about 1e12 events (relative resolution ~1/sqrt(events)), and far below how well rate constants are
known.

Usage: python stage1/bounds.py
"""
from __future__ import annotations

import math
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ssa_model.funcunit import RECIP_XIN, U_BITS, NegLog, Recip  # noqa: E402
from ssa_model.lane_a import round_sig  # noqa: E402

N_SAMPLES = 1 << 15


def recip_err(rc: Recip, wtau: int) -> tuple[float, float]:
    """max and mean relative error of the reciprocal over mantissas (uniform in [1, 2))."""
    rng = random.Random(1)
    span = 1 << RECIP_XIN
    errs = []
    for i in range(N_SAMPLES):
        X = (i * span) // N_SAMPLES + rng.randrange(span // N_SAMPLES)
        R = round_sig(rc.inv1p(X), wtau)
        exact = 1.0 / (1.0 + X / span)
        errs.append(R / 2.0 ** rc.F / exact - 1.0)
    return max(abs(e) for e in errs), sum(errs) / len(errs)


def neglog_err(nl: NegLog, wtau: int) -> tuple[float, float]:
    """max absolute error of -ln u (in units of the mean waiting time) and its mean (bias)."""
    rng = random.Random(2)
    errs = []
    for _ in range(N_SAMPLES):
        U = rng.getrandbits(U_BITS) + 1
        L = round_sig(nl(U), wtau)
        errs.append(L / 2.0 ** nl.F + math.log(U / 2.0 ** U_BITS))
    return max(abs(e) for e in errs), sum(errs) / len(errs)


def main() -> int:
    print("Fixed-width knobs (closed form):")
    for mc in (24, 20, 18, 17, 14, 10):
        print(f"  Mc={mc:2d}: |d| <= {2.0 ** -(mc + 1):.1e} (per-reaction constant)")
    for hm in (24, 20, 18, 16, 12, 8):
        print(f"  Hm={hm:2d}: |d| <= {2.0 ** -(hm + 1):.1e} (state-dependent)")
    print("  W, Wsel: |d| < 2^-(W - g) for a propensity g binades below the largest; "
          "W = 52 with g = 20 gives 2e-10.")
    print("\nFunction units (dense sweep; d for 1/A is state-dependent; -ln u bias stretches time):")
    print(f"  {'config':22s} {'1/A max|d|':>11s} {'1/A mean d':>11s} {'-ln u max err':>14s} {'-ln u bias':>11s}")
    cases = [("reference k8 deg2", 8, 2, 8, 2, 0), ("k5 deg2", 5, 2, 5, 2, 0), ("k3 deg2", 3, 2, 3, 2, 0),
             ("k8 deg1", 8, 1, 8, 1, 0), ("k6 deg1", 6, 1, 6, 1, 0),
             ("ref, Wtau=32", 8, 2, 8, 2, 32), ("ref, Wtau=24", 8, 2, 8, 2, 24),
             ("ref, Wtau=21", 8, 2, 8, 2, 21), ("ref, Wtau=18", 8, 2, 8, 2, 18), ("ref, Wtau=12", 8, 2, 8, 2, 12)]
    for name, nk, nd, rk, rd, wt in cases:
        rmax, rmean = recip_err(Recip(k=rk, degree=rd), wt)
        lmax, lmean = neglog_err(NegLog(k=nk, degree=nd), wt)
        print(f"  {name:22s} {rmax:11.1e} {rmean:+11.1e} {lmax:14.1e} {lmean:+11.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
