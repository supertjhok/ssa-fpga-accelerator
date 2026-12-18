"""What the ARM does when a slot pauses in timeline mode (docs/board_tier1.md §2-3): the
specification that include/ssa_w5.h (ARM program and C copy) implements line for line.

A pause window carries a list of actions, applied in order:
  Divide(species): each listed species becomes Binomial(n, 1/2), by popcount of draws from the
      slot's division stream (as study/hybrid.c `divide`): 64 molecules per draw, then the low
      n mod 64 bits of one more draw.
  Assign(targets, codes): every code is evaluated first (on the counts as they are after the
      earlier actions), then each target is set to floor(v + 0.5), clamped to [0, 2^count_bits - 1]
      (NaN gives 0), as study/hybrid.c `fire`.

Codes are whitelist stack programs: only IEEE basic operations, so every platform gets the same
bits. Each op is (opcode, argument):
  0 CONST v | 1 COUNT i | 2 + | 3 - | 4 * | 5 / | 6 neg | 7 abs | 8 floor | 9 ceil |
  10 < | 11 <= | 12 > | 13 >= | 14 == | 15 != | 16 and k | 17 or k | 18 not | 19 pw k
(and, or, pw as compiler/ir.py `run`). Parameters, volumes and time are constants at a pause and
the compiler has folded them into CONST.

Division stream of a slot: xoroshiro128** seeded by `dstream_state(dseed, index)`, index the
global stream index of the slot's main stream (first + slot); one stream per slot, continuing
across the slot's refilled trajectories.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .xoroshiro import MASK64, Stream, splitmix64

OPS = ("const", "count", "+", "-", "*", "/", "neg", "abs", "floor", "ceil",
       "<", "<=", ">", ">=", "==", "!=", "and", "or", "not", "pw")
OP = {n: i for i, n in enumerate(OPS)}


@dataclass
class Divide:
    species: list[int]


@dataclass
class Assign:
    targets: list[int]
    codes: list[list[tuple[int, float]]]


def dstream_state(dseed: int, index: int) -> tuple[int, int]:
    x = (dseed ^ ((index + 1) * 0x9E3779B97F4A7C15)) & MASK64
    a, x = splitmix64(x)
    b, _ = splitmix64(x)
    if a == 0 and b == 0:
        b = 1
    return a, b


def _div(a: float, b: float) -> float:
    """IEEE a / b (Python raises on b == 0)."""
    if b == 0.0:
        if a == 0.0 or math.isnan(a):
            return math.nan
        neg = (a < 0) != (math.copysign(1.0, b) < 0)
        return -math.inf if neg else math.inf
    return a / b


def evaluate(code: list[tuple[int, float]], x: list[int]) -> float:
    st: list[float] = []
    for op, arg in code:
        if op == 0:
            st.append(float(arg))
        elif op == 1:
            st.append(float(x[int(arg)]))
        elif 2 <= op <= 5 or 10 <= op <= 15:
            b = st.pop()
            a = st.pop()
            st.append({2: lambda: a + b, 3: lambda: a - b, 4: lambda: a * b, 5: lambda: _div(a, b),
                       10: lambda: float(a < b), 11: lambda: float(a <= b), 12: lambda: float(a > b),
                       13: lambda: float(a >= b), 14: lambda: float(a == b), 15: lambda: float(a != b)}[op]())
        elif op == 6:
            st.append(-st.pop())
        elif op == 7:
            st.append(abs(st.pop()))
        elif op == 8:
            v = st.pop()
            st.append(float(math.floor(v)) if math.isfinite(v) else v)
        elif op == 9:
            v = st.pop()
            st.append(float(math.ceil(v)) if math.isfinite(v) else v)
        elif op in (16, 17):
            k = int(arg)
            vals = st[-k:]
            del st[-k:]
            st.append(float(all(v != 0 for v in vals) if op == 16 else any(v != 0 for v in vals)))
        elif op == 18:
            st.append(float(st.pop() == 0))
        elif op == 19:
            k = int(arg)
            vals = st[-(2 * k + 1):]
            del st[-(2 * k + 1):]
            out = vals[-1]
            for i in range(k):
                if vals[2 * i + 1] != 0:
                    out = vals[2 * i]
                    break
            st.append(out)
        else:
            raise ValueError(f"opcode {op}")
    if len(st) != 1:
        raise ValueError(f"program left {len(st)} values")
    return st[0]


def to_count(v: float, cmax: int) -> int:
    if math.isnan(v):
        return 0
    q = math.floor(v + 0.5) if math.isfinite(v) else v
    if q <= 0:
        return 0
    return cmax if q >= cmax else int(q)


def binomial_half(n: int, ds: Stream) -> int:
    m = 0
    while n >= 64:
        m += bin(ds.next64()).count("1")
        n -= 64
    if n > 0:
        m += bin(ds.next64() & ((1 << n) - 1)).count("1")
    return m


def apply_actions(actions: list, x: list[int], ds: Stream, cmax: int) -> None:
    """In place on x (counts at the pause)."""
    for a in actions:
        if isinstance(a, Divide):
            for s in a.species:
                x[s] = binomial_half(x[s], ds)
        else:
            vals = [evaluate(c, x) for c in a.codes]
            for s, v in zip(a.targets, vals):
                x[s] = to_count(v, cmax)
