#!/usr/bin/env python3
"""Host side of ssa_top: register map (mirror of rtl/ssa_regs.sv), the bus program that loads a
model into lanes, and decoding of the readout. The same program is what the ARM driver will
write over AXI (stage 3); here a testbench replays it.

Program format (one operation per line, numbers in hex):
    W addr data         write
    R addr              read; the testbench prints "addr data" to its output
    P addr mask value   poll: read until (data & mask) == value
    N cycles            wait
    M                   mark: the testbench prints "M cycle"
"""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage1"))
sys.path.insert(0, str(HERE))
from gen_model import ft_tint, lane_tables  # noqa: E402
from ssa_model.lane_a import CompiledModel, LaneConfig  # noqa: E402
from ssa_model.xoroshiro import stream_states  # noqa: E402

# ---- register map (rtl/ssa_regs.sv) -----------------------------------------------------------
ID_VALUE = 0x55A00003
A_ID, A_GEOM, A_GEOM2, A_RUN, A_DONE, A_IDLE, A_SEL, A_ERR, A_RDST = 0x000, 0x001, 0x002, 0x004, 0x005, 0x006, 0x007, 0x008, 0x009
A_STG_X, A_STG_RNG, A_STG_D, A_STG_C, A_STG_RC, A_STG_FT, A_STG_TL, A_STG_TH = 0x010, 0x020, 0x024, 0x02C, 0x02D, 0x02E, 0x030, 0x031
A_CMD, A_RDSEL = 0x040, 0x048
A_RD_X, A_RD_T, A_RD_ST, A_RD_FL = 0x050, 0x060, 0x062, 0x068
A_STG_N, A_REC_POP, A_REC_CNT, A_RF_LEFT, A_REC = 0x032, 0x049, 0x069, 0x06A, 0x070
OP_LOAD_SLOT, OP_LOAD_STOICH, OP_SET_REACT, OP_SET_TIME = 1, 2, 3, 4
OP_SET_X0, OP_SET_REFILL, OP_SET_MODE = 5, 6, 7
A_DMA_CTL, A_DMA_BASE, A_DMA_LOG2, A_DMA_RD, A_DMA_WR, A_DMA_ST, A_DMA_NREC = 0x00A, 0x00B, 0x00C, 0x00D, 0x00E, 0x00F, 0x003


@dataclass
class Geometry:
    M: int
    N: int
    K: int = 64
    CB: int = 17
    MC: int = 17

    @property
    def nxw(self) -> int:
        return (self.N * self.CB + 31) // 32

    @property
    def ndw(self) -> int:
        return (self.N * 8 + 31) // 32

    @property
    def rec_words(self) -> int:
        return 1 + self.nxw + 2 + 6


def words(value: int, n: int) -> list[int]:
    return [(value >> (32 * i)) & 0xFFFFFFFF for i in range(n)]


def pack(vals: list[int], bits: int) -> int:
    v = 0
    for i, x in enumerate(vals):
        v |= (x & ((1 << bits) - 1)) << (i * bits)
    return v


class Program:
    def __init__(self) -> None:
        self.ops: list[str] = []

    def w(self, a: int, d: int) -> None:
        self.ops.append(f"W {a:x} {d & 0xFFFFFFFF:x}")

    def r(self, a: int) -> None:
        self.ops.append(f"R {a:x}")

    def poll(self, a: int, mask: int, value: int) -> None:
        self.ops.append(f"P {a:x} {mask:x} {value:x}")

    def wait(self, n: int) -> None:
        self.ops.append(f"N {n:x}")

    def mark(self) -> None:
        self.ops.append("M")

    def drain(self, lanes: int, nwords: int) -> None:
        """Drain the record FIFOs of the lanes in a mask until every one is done and empty."""
        self.ops.append(f"Q {lanes:x} {nwords:x}")

    def dma_drain(self, lanes: int, nwords: int, mode: int = 0) -> None:
        """Consume the record DMA ring until every lane in the mask is done and all is written.
        mode 0: copy the records out; 1 (board only): fold them into per-lane hashes and per-slot
        counts (stage3/arm/ssarun.c); 2 (10G images only): fold them into per-batch moments of the
        species counts (stage3/arm/ssajob.c)."""
        self.ops.append(f"{'DHS'[mode]} {lanes:x} {nwords:x}")

    def cmd(self, op: int, idx: int = 0) -> None:
        self.w(A_CMD, (op << 28) | idx)

    def text(self) -> str:
        return "\n".join(self.ops) + "\n"


def load_model(p: Program, g: Geometry, m: CompiledModel, cfg: LaneConfig, T_end: float, lanes: int) -> None:
    """The model's tables and time format, to every lane in the mask `lanes` (broadcast)."""
    t = lane_tables(m, g.M, g.N)
    p.w(A_SEL, lanes)
    for j in range(g.M):
        p.w(A_STG_C, ((t["ce"][j] & 0x3FF) << g.MC) | t["C"][j])
        p.w(A_STG_RC, (t["rb"][j] << 10) | (t["ra"][j] << 2) | t["rt"][j])
        p.cmd(OP_SET_REACT, j)
    for j in range(g.M):
        for i, wd in enumerate(words(pack(t["delta"][j], 8), g.ndw)):
            p.w(A_STG_D + i, wd)
        p.cmd(OP_LOAD_STOICH, j)
    Ft, T_int = ft_tint(cfg, T_end)
    p.w(A_STG_FT, Ft)
    p.w(A_STG_TL, T_int & 0xFFFFFFFF)
    p.w(A_STG_TH, T_int >> 32)
    p.cmd(OP_SET_TIME)


def load_slots(p: Program, g: Geometry, x0: list[int], lane: int, seed: int, first: int) -> None:
    """Every slot of one lane: initial counts x0 and RNG streams first .. first + K - 1."""
    p.w(A_SEL, 1 << lane)
    for i, wd in enumerate(words(pack(x0 + [0] * (g.N - len(x0)), g.CB), g.nxw)):
        p.w(A_STG_X + i, wd)
    for k, (s0, s1) in enumerate(stream_states(seed, first + g.K)[first:]):
        for i, wd in enumerate(words(s0 | (s1 << 64), 4)):
            p.w(A_STG_RNG + i, wd)
        p.cmd(OP_LOAD_SLOT, k)


def set_refill(p: Program, g: Geometry, x0: list[int], lane: int, n: int) -> None:
    """Refill mode for one lane: n more trajectories after the K loaded ones, each restarting from x0."""
    p.w(A_SEL, 1 << lane)
    for i, wd in enumerate(words(pack(x0 + [0] * (g.N - len(x0)), g.CB), g.nxw)):
        p.w(A_STG_X + i, wd)
    p.cmd(OP_SET_X0)
    p.w(A_STG_N, n)
    p.cmd(OP_SET_REFILL)
    p.cmd(OP_SET_MODE, 1)


def decode_record(g: Geometry, w: list[int], first: int, n_real: int) -> tuple[int, str]:
    """A record's words, as (slot, a line of the C copy's traj output for stream first + slot)."""
    slot, absorbed = w[0] & 0x3F, (w[0] >> 8) & 1
    reads = [(A_RD_X + i, w[1 + i]) for i in range(g.nxw)]
    reads += [(A_RD_T, w[1 + g.nxw]), (A_RD_T + 1, w[2 + g.nxw])]
    reads += [(A_RD_ST + i, w[3 + g.nxw + i]) for i in range(6)]
    reads += [(A_RD_FL, absorbed << 1)]
    return slot, decode_slot(g, reads, first + slot, n_real)


def dma_setup(p: Program, base: int, log2: int) -> None:
    """Clear and enable the record DMA: ring of 2^log2 bytes at base (aligned to its size)."""
    assert base % (1 << log2) == 0 and 7 <= log2 <= 30
    p.w(A_DMA_CTL, 0)
    p.w(A_DMA_CTL, 2)
    p.w(A_DMA_BASE, base)
    p.w(A_DMA_LOG2, log2)
    p.w(A_DMA_CTL, 1)


def encode_record(g: Geometry, line: str, first: int, lane: int) -> list[int]:
    """Inverse of decode_record: the record words (lane tag in word 0, as the record DMA writes
    them) of a line of the C copy's traj/seq output."""
    v = [int(x) for x in line.split()]
    index, events, t, stalls, trunc0, neg, ovf, absorbed, gapx, counts = *v[:9], v[9:]
    x = sum(c << (i * g.CB) for i, c in enumerate(counts))
    st = events | stalls << 40 | trunc0 << 72 | neg << 104 | ovf << 120 | gapx << 136
    w0 = ((index - first) & 63) | absorbed << 8 | lane << 12
    return ([w0] + [(x >> (32 * i)) & 0xFFFFFFFF for i in range(g.nxw)] + [t & 0xFFFFFFFF, t >> 32]
            + [(st >> (32 * i)) & 0xFFFFFFFF for i in range(6)])


def rec_hash(w: list[int]) -> int:
    """The record hash of stage3/arm/ssarun.c (op 8)."""
    M64 = (1 << 64) - 1
    h = 0
    for i, x in enumerate(w):
        h = (h + ((x ^ (i * 0x85EBCA6B)) & 0xFFFFFFFF) * (((0x9E3779B1 + i * 0x7F4A7C16) | 1) & 0xFFFFFFFF)) & M64
    h ^= h >> 29
    h = (h * 0xBF58476D1CE4E5B9) & M64
    h ^= h >> 32
    return h


def read_slot(p: Program, g: Geometry, lane: int, slot: int) -> None:
    p.w(A_RDSEL, (lane << 8) | slot)
    p.poll(A_RDST, 1, 1)
    for a in [*range(A_RD_X, A_RD_X + g.nxw), A_RD_T, A_RD_T + 1, *range(A_RD_ST, A_RD_ST + 6), A_RD_FL]:
        p.r(a)


def decode_slot(g: Geometry, reads: list[tuple[int, int]], index: int, n_real: int) -> str:
    """The reads of one read_slot(), as a line of the C copy's `traj` output."""
    d = dict(reads)
    x = sum(d[A_RD_X + i] << (32 * i) for i in range(g.nxw))
    counts = [(x >> (i * g.CB)) & ((1 << g.CB) - 1) for i in range(n_real)]
    t = d[A_RD_T] | (d[A_RD_T + 1] << 32)
    st = sum(d[A_RD_ST + i] << (32 * i) for i in range(6))
    f = lambda lo, w: (st >> lo) & ((1 << w) - 1)  # noqa: E731
    events, stalls, trunc0, neg, ovf, gapx = f(0, 40), f(40, 32), f(72, 32), f(104, 16), f(120, 16), f(136, 32)
    absorbed = (d[A_RD_FL] >> 1) & 1
    return " ".join(map(str, [index, events, t, stalls, trunc0, neg, ovf, absorbed, gapx, *counts]))
