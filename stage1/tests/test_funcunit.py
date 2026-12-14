import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from ssa_model.funcunit import NegLog, Recip, U_BITS  # noqa: E402


def _inputs(rng, n):
    xs = [1, 2, 3, (1 << U_BITS) - 1, 1 << U_BITS, 1 << 52, (1 << 52) + 1]
    for _ in range(n):
        b = rng.randint(1, U_BITS)
        xs.append(rng.randint(1 << (b - 1), (1 << b) - 1))
    return xs


def test_neglog_accuracy():
    nl = NegLog()
    rng = random.Random(1)
    worst = 0.0
    for U in _inputs(rng, 20000):
        ref = -math.log(U / 2 ** U_BITS)
        got = nl(U) / 2 ** nl.F
        worst = max(worst, abs(got - ref))
    # k=8, degree 2: truncation error ~ (2^-8)^3 / 3 ~ 2e-8
    assert worst < 5e-8, worst


def test_neglog_monotone_on_samples():
    nl = NegLog()
    prev = None
    for U in range(1, 1 << 16):        # small U: large -ln u, all exponent paths
        v = nl(U)
        if prev is not None:
            assert v <= prev
        prev = v


def test_recip_accuracy():
    rc = Recip()
    rng = random.Random(2)
    worst = 0.0
    for _ in range(20000):
        A = rng.randint(1, (1 << rng.randint(1, 64)) - 1) or 1
        R, n = rc(A)
        got = R / 2 ** rc.F / 2 ** (n - 1)
        worst = max(worst, abs(got * A - 1))
    assert worst < 5e-8, worst
