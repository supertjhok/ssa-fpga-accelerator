"""xoroshiro128** (Blackman & Vigna), the uniform generator of the hardware lanes.

Why this generator (docs/design_space.md §6): it passes BigCrush and PractRand; it needs no DSP (the
"**" scrambler is rotl(s0 * 5, 7) * 9, and *5, *9 are shift-and-add); its state is 128 bits per
trajectory.

State update (xoroshiro128 parameters a, b, c = 24, 16, 37):
    out = rotl(s0 * 5, 7) * 9
    s1 ^= s0
    s0 = rotl(s0, 24) ^ s1 ^ (s1 << 16)
    s1 = rotl(s1, 37)

Streams. Trajectory i uses the stream that starts 2^64 * i steps after the seed state. The jump is a
linear map over GF(2): this module builds the 128x128 transition matrix from the update itself and
raises it to the power 2^64 by repeated squaring, so it does not depend on remembered constants.
Vigna's published JUMP constants are checked against it in the tests.
"""
from __future__ import annotations

from functools import lru_cache

MASK64 = (1 << 64) - 1


def rotl(x: int, k: int) -> int:
    return ((x << k) | (x >> (64 - k))) & MASK64


def step(s0: int, s1: int) -> tuple[int, int, int]:
    """One step: returns (output, new s0, new s1)."""
    out = (rotl((s0 * 5) & MASK64, 7) * 9) & MASK64
    s1 ^= s0
    s0 = rotl(s0, 24) ^ s1 ^ ((s1 << 16) & MASK64)
    s1 = rotl(s1, 37)
    return out, s0, s1


def _advance(v: int) -> int:
    """The state update as a map on a 128-bit integer (s0 in the low 64 bits)."""
    _, s0, s1 = step(v & MASK64, v >> 64)
    return s0 | (s1 << 64)


# A GF(2) matrix is a tuple of 128 column images: col[i] = image of basis vector e_i.
def _apply(cols: tuple[int, ...], v: int) -> int:
    r = 0
    i = 0
    while v:
        if v & 1:
            r ^= cols[i]
        v >>= 1
        i += 1
    return r


def _compose(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    """a after b."""
    return tuple(_apply(a, c) for c in b)


@lru_cache(maxsize=None)
def matrix_pow2(k: int) -> tuple[int, ...]:
    """Transition matrix raised to 2^k."""
    if k == 0:
        return tuple(_advance(1 << i) for i in range(128))
    m = matrix_pow2(k - 1)
    return _compose(m, m)


def jump(s0: int, s1: int, log2_steps: int = 64) -> tuple[int, int]:
    """Advance the state by 2^log2_steps steps."""
    v = _apply(matrix_pow2(log2_steps), s0 | (s1 << 64))
    return v & MASK64, v >> 64


def jump_vigna(s0: int, s1: int) -> tuple[int, int]:
    """Vigna's jump() for xoroshiro128 (2^64 steps), from the published constants: test use only."""
    J = (0xDF900294D8F554A5, 0x170865DF4B3201FC)
    a0 = a1 = 0
    for w in J:
        for b in range(64):
            if (w >> b) & 1:
                a0 ^= s0
                a1 ^= s1
            _, s0, s1 = step(s0, s1)
    return a0, a1


def splitmix64(x: int) -> tuple[int, int]:
    """SplitMix64, used only to turn a user seed into the first 128-bit state."""
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return z ^ (z >> 31), x


def seed_state(seed: int) -> tuple[int, int]:
    a, x = splitmix64(seed)
    b, _ = splitmix64(x)
    if a == 0 and b == 0:
        b = 1
    return a, b


def stream_state(seed: int, i: int) -> tuple[int, int]:
    """Start state of stream i (the seed state jumped 2^64 * i steps), in one jump per set bit of i."""
    s0, s1 = seed_state(seed)
    v, b = s0 | (s1 << 64), 0
    while i >> b:
        if i >> b & 1:
            v = _apply(matrix_pow2(64 + b), v)
        b += 1
    return v & MASK64, v >> 64


# Ablation (paper experiment E10): reach stream `start` by stepping from stream 0, as before
# stream_state existed (each board job then cost time growing with its first stream: 4 s at 60,000).
SEQUENTIAL = False


def stream_states(seed: int, n: int, start: int = 0) -> list[tuple[int, int]]:
    """Start states of streams start..n-1 (stream i = seed state jumped 2^64 * i steps)."""
    if SEQUENTIAL and start:
        return stream_states(seed, n, 0)[start:]
    s = stream_state(seed, start) if start else seed_state(seed)
    out = []
    for _ in range(start, n):
        out.append(s)
        s = jump(*s)
    return out


class Stream:
    """One trajectory's generator."""

    __slots__ = ("s0", "s1", "draws")

    def __init__(self, s0: int, s1: int) -> None:
        self.s0, self.s1, self.draws = s0, s1, 0

    def next64(self) -> int:
        out, self.s0, self.s1 = step(self.s0, self.s1)
        self.draws += 1
        return out
