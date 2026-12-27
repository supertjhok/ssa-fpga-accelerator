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
ID_VALUE = 0x55A00004
A_ID, A_GEOM, A_GEOM2, A_RUN, A_DONE, A_IDLE, A_SEL, A_ERR, A_RDST = 0x000, 0x001, 0x002, 0x004, 0x005, 0x006, 0x007, 0x008, 0x009
A_STG_X, A_STG_RNG, A_STG_D, A_STG_C, A_STG_RC, A_STG_FT, A_STG_TL, A_STG_TH = 0x010, 0x020, 0x024, 0x02C, 0x02D, 0x02E, 0x030, 0x031
A_CMD, A_RDSEL = 0x040, 0x048
A_RD_X, A_RD_T, A_RD_ST, A_RD_FL = 0x050, 0x060, 0x062, 0x068
A_STG_N, A_REC_POP, A_REC_CNT, A_RF_LEFT, A_REC = 0x032, 0x049, 0x069, 0x06A, 0x070
OP_LOAD_SLOT, OP_LOAD_STOICH, OP_SET_REACT, OP_SET_TIME = 1, 2, 3, 4
OP_SET_X0, OP_SET_REFILL, OP_SET_MODE = 5, 6, 7
A_DMA_CTL, A_DMA_BASE, A_DMA_LOG2, A_DMA_RD, A_DMA_WR, A_DMA_ST, A_DMA_NREC = 0x00A, 0x00B, 0x00C, 0x00D, 0x00E, 0x00F, 0x003
# timeline mode (docs/board_tier1.md)
A_STG_W, A_STG_DL, A_STG_DH, A_STG_WF = 0x033, 0x034, 0x035, 0x036
A_STG_GL, A_STG_GH, A_STG_DGL, A_STG_DGH, A_STG_GN, A_STG_WRAP, A_RSP = 0x037, 0x038, 0x039, 0x03A, 0x03B, 0x03C, 0x03F
OP_RESUME, OP_SET_WIN, OP_SET_GRID = 8, 9, 10
MODE_REFILL, MODE_TL = 1, 2
REC_FINAL, REC_GRID, REC_PAUSE = 0, 1, 2
# voxel-slot lanes (docs/voxel_lane.md; GEOM2 bits 31:16 name them)
A_STG_V, A_VX_RA, A_VX_ST, A_VX_DCYC, A_VX_DRAWS, A_VX_R = 0x0A0, 0x0A4, 0x090, 0x091, 0x092, 0x094
OP_VX_CFG, OP_VX_SET = 11, 12
OP_SET_TWT = 14                                        # their weights, per window (images of revision 5)
OP_SET_TAB = 13                                        # rate tables (docs/rational_lane.md)
VX_NB, VX_LM, VX_SM, VX_TP, VX_TA, VX_RL, VX_WK = range(7)  # VX_CFG targets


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

    def tl_drain(self, lanes: int, nwords: int) -> None:
        """Timeline mode: consume the record DMA ring until every lane in the mask is done, answering
        each PAUSE record with RESUME (testbench: from top_resume.txt; ARM: its actions)."""
        self.ops.append(f"E {lanes:x} {nwords:x}")

    def arm_tl_drain(self, lanes: int, nwords: int, mode: int, GN: int, dseed: int, firsts: list[int],
                     aoff: list[int], blob: list[int], observables: list[int] | None = None) -> None:
        """Op 10. Mode 0 copies records, 2 folds moments. A nonempty observable
        program upgrades mode 2 to wire mode 4 on job server v5 or newer."""
        if observables:
            if mode != 2:
                raise ValueError("timeline observables require moments mode")
            mode = 4
        firsts = (list(firsts) + [0] * 16)[:16]
        words = [lanes, nwords, mode, GN, dseed & 0xFFFFFFFF, dseed >> 32 & 0xFFFFFFFF, *firsts,
                 len(aoff), *aoff, len(blob), *blob]
        if observables:
            words += [len(observables), *observables]
        self.ops.append("T " + " ".join(f"{w:x}" for w in words))

    def arm_vx_ensemble(self, lanes: int, nwords: int, mode: int, GN: int, NV: int, nbar: int, ntraj: int,
                        seed: int, firsts: list[int], nxw: int, x0_words: list[int]) -> None:
        """The ARM job server's voxel ensemble (stage3/arm/ssajob.c op 11; ssafpga/board_vx.py): ntraj
        trajectories per lane, slots loaded with x0_words (64 x nxw) and RNG states from seed; mode 0 copy,
        2 moments. Not for tb_top."""
        assert len(x0_words) == 64 * nxw
        firsts = (list(firsts) + [0] * 16)[:16]
        words = [lanes, nwords, mode, GN, NV, nbar, ntraj, seed & 0xFFFFFFFF, seed >> 32 & 0xFFFFFFFF, *firsts,
                 nxw, *x0_words]
        self.ops.append("X " + " ".join(f"{w:x}" for w in words))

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
    p.w(A_STG_W, 0)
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


def load_tables(p: Program, m: CompiledModel, lanes: int, which=None) -> None:
    """The rate tables of reactions 0, 1, ... (an image whose lanes have as many). STG_D words are written
    only when they change. which: these tables only (all of them can exceed one 10G job program)."""
    p.w(A_SEL, lanes)
    last: dict[int, int] = {}
    for j, tab in enumerate(m.tables):
        if which is not None and j not in which:
            continue
        for a, v in enumerate(tab.words()):
            for i, wd in enumerate(words(v, 3)):
                if last.get(i) != wd:
                    p.w(A_STG_D + i, wd)
                    last[i] = wd
            p.w(A_CMD, (OP_SET_TAB << 28) | (j << 24) | a)


def load_weights(p: Program, m: CompiledModel, tl, lanes: int) -> None:
    """The weights of every window's rate-table arguments (images of revision 5): 1.0 of the one reactant if the
    model names none. Entries of STG_D are written only when they change."""
    p.w(A_SEL, lanes)
    rows = tl.wt if m.args else [[(1 << 20, 0)] * len(m.tables)] * len(tl.D)
    last: dict[int, int] = {}
    for w, row in enumerate(rows):
        p.w(A_STG_W, w)
        for j, (wa, wb) in enumerate(row):
            for i, wd in enumerate(words(wa | wb << 24, 2)):
                if last.get(i) != wd:
                    p.w(A_STG_D + i, wd)
                    last[i] = wd
            p.w(A_CMD, (OP_SET_TWT << 28) | (j << 24))


def table_programs(m: CompiledModel, tl, lanes: int, weights: bool, encode, limit: int) -> list[Program]:
    """Programs that load the rate tables, and the weights if the lanes have them, each at most `limit` words long.
    They wait for the lanes to be idle first."""
    def start():
        p = Program()
        p.w(A_RUN, 0)
        p.poll(A_IDLE, lanes, lanes)
        return p
    out, j = [], 0
    while j < len(m.tables):
        k = len(m.tables)
        while True:
            p = start()
            load_tables(p, m, lanes, range(j, k))
            if len(encode(p.ops)) <= limit or k == j + 1:
                break
            k -= 1
        out.append(p)
        j = k
    if weights and m.tables:
        load_weights(p := start(), m, tl, lanes)
        out.append(p)
    return out


def _load_window(p: Program, g: Geometry, m: CompiledModel, tl, t: dict, w: int) -> None:
    p.w(A_STG_W, w)
    for j in range(g.M):
        C = tl.C[w][j] if j < len(tl.C[w]) else 0
        ce = tl.ce[w][j] if j < len(tl.ce[w]) else 0
        p.w(A_STG_C, ((ce & 0x3FF) << g.MC) | C)
        if w == 0:
            rc = (int(j < len(m.tables)) << 18) | (t["rb"][j] << 10) | (t["ra"][j] << 2) | t["rt"][j]
            if j < len(m.args):
                q = m.args[j]
                rc = q.mode << 27 | max(q.m, 0) << 19 | 1 << 18 | max(q.b, 0) << 10 | q.a << 2 | t["rt"][j]
            p.w(A_STG_RC, rc)
        p.cmd(OP_SET_REACT, j)
    D = tl.D[w]
    p.w(A_STG_DL, D & 0xFFFFFFFF)
    p.w(A_STG_DH, D >> 32)
    p.w(A_STG_WF, (int(tl.wrap[w]) << 1) | int(tl.pause[w]))
    p.cmd(OP_SET_WIN)


def window_programs(g: Geometry, m: CompiledModel, tl, lanes: int, encode, limit: int) -> list[Program]:
    """Programs that load every window but window 0, each at most `limit` words long, for a timeline too long for one
    program. They wait for the lanes to be idle first. load_timeline(..., windows=False) then loads the rest."""
    t, out, p, size = lane_tables(m, g.M, g.N), [], None, 0
    for w in reversed(range(1, len(tl.D))):
        one = Program()
        _load_window(one, g, m, tl, t, w)
        n = len(encode(one.ops))
        if p is None or size + n > limit:
            p = Program()
            p.w(A_RUN, 0)
            p.poll(A_IDLE, lanes, lanes)
            p.w(A_SEL, lanes)
            size = len(encode(p.ops))
            out.append(p)
        p.ops += one.ops
        size += n
    return out


def load_timeline(p: Program, g: Geometry, m: CompiledModel, tl, cfg: LaneConfig, T_end: float, lanes: int,
                  tables: bool = True, windows: bool = True) -> None:
    """A timeline-mode model (ssa_model.lane_a.Timeline) to the lanes in the mask: the constants of
    every window (window 0 last, with the reaction structure), the window table, stoichiometry, time
    and grid. Load before the slots: LOAD_SLOT reads window 0's entry and the grid. tables=False: the lanes
    still hold this model's rate tables. windows=False: they hold all windows but window 0 (window_programs)."""
    t = lane_tables(m, g.M, g.N)
    if tables:
        load_tables(p, m, lanes)
        if m.tables:
            load_weights(p, m, tl, lanes)
    NW = len(tl.D)
    if NW > 512:
        raise ValueError(f"{NW} windows: the lane holds 512")
    p.w(A_SEL, lanes)
    for w in reversed(range(NW if windows else 1)):
        _load_window(p, g, m, tl, t, w)
    for j in range(g.M):
        for i, wd in enumerate(words(pack(t["delta"][j], 8), g.ndw)):
            p.w(A_STG_D + i, wd)
        p.cmd(OP_LOAD_STOICH, j)
    Ft, T_int = ft_tint(cfg, T_end)
    p.w(A_STG_FT, Ft)
    p.w(A_STG_TL, T_int & 0xFFFFFFFF)
    p.w(A_STG_TH, T_int >> 32)
    p.cmd(OP_SET_TIME)
    G0 = tl.G0 & ((1 << 64) - 1)
    p.w(A_STG_GL, G0 & 0xFFFFFFFF)
    p.w(A_STG_GH, G0 >> 32)
    p.w(A_STG_DGL, tl.DG & 0xFFFFFFFF)
    p.w(A_STG_DGH, tl.DG >> 32)
    gn, wrap = tl.GN, tl.WRAP0
    if tl.ramp:
        j, falling = tl.ramp
        if not 0 <= j < min(32, len(m.C)) or cfg.Wsel != 48:
            raise ValueError("invalid ramp reaction or selection precision")
        gn |= (1 << 22) | (int(falling) << 21) | (j << 16)
    if tl.trigger:
        i, cut, below = tl.trigger
        if not 0 <= i < min(16, len(m.x0)) or not 1 <= cut < (1 << 17):
            raise ValueError("invalid threshold species or cut")
        wrap |= (1 << 31) | (int(below) << 30) | (i << 26) | (cut << 9)
    p.w(A_STG_GN, gn)
    p.w(A_STG_WRAP, wrap)
    p.cmd(OP_SET_GRID)


def decode_tl_record(g: Geometry, w: list[int], first: int, n_real: int) -> tuple[int, int, str]:
    """A timeline record's words, as (slot, kind, a line of the C copy's `recs` output)."""
    slot, absorbed, kind, k = w[0] & 0x3F, (w[0] >> 8) & 1, (w[0] >> 9) & 3, w[0] >> 16
    x = sum(v << (32 * i) for i, v in enumerate(w[1:1 + g.nxw]))
    counts = [(x >> (g.CB * i)) & ((1 << g.CB) - 1) for i in range(n_real)]
    t = w[1 + g.nxw] | (w[2 + g.nxw] << 32)
    st = sum(v << (32 * i) for i, v in enumerate(w[3 + g.nxw:9 + g.nxw]))
    stats = [st & (1 << 40) - 1, (st >> 40) & 0xFFFFFFFF, (st >> 72) & 0xFFFFFFFF, (st >> 104) & 0xFFFF,
             (st >> 120) & 0xFFFF, (st >> 136) & 0xFFFFFFFF]
    return slot, kind, " ".join(map(str, [first + slot, kind, k, t, *stats, absorbed, *counts]))


def load_slots(p: Program, g: Geometry, x0: list[int], lane: int, seed: int, first: int) -> None:
    """Every slot of one lane: initial counts x0 and RNG streams first .. first + K - 1."""
    p.w(A_SEL, 1 << lane)
    for i, wd in enumerate(words(pack(x0 + [0] * (g.N - len(x0)), g.CB), g.nxw)):
        p.w(A_STG_X + i, wd)
    for k, (s0, s1) in enumerate(stream_states(seed, first + g.K, first)):
        for i, wd in enumerate(words(s0 | (s1 << 64), 4)):
            p.w(A_STG_RNG + i, wd)
        p.cmd(OP_LOAD_SLOT, k)


def load_slot_states(p: Program, g: Geometry, lane: int, xs: list[list[int]], rngs: list[tuple[int, int]]) -> None:
    """Every slot of one lane with its own counts and RNG state (s0, s1)."""
    p.w(A_SEL, 1 << lane)
    last: dict[int, int] = {}
    for k, (x, (s0, s1)) in enumerate(zip(xs, rngs)):
        for base, n, v in ((A_STG_X, g.nxw, pack(list(x) + [0] * (g.N - len(x)), g.CB)), (A_STG_RNG, 4, s0 | (s1 << 64))):
            for i, wd in enumerate(words(v, n)):
                if last.get(base + i) != wd:
                    p.w(base + i, wd)
                    last[base + i] = wd
        p.cmd(OP_LOAD_SLOT, k)


def load_voxel(p: Program, entries: list[tuple[int, int, int]], hop_mask: int, nbar: int, lanes: int,
               div_masks: list[int] = ()) -> None:
    """A voxel-slot lane's diffusion unit (the lanes in the mask): table entries (target, addr, value) by
    VX_CFG (STG_V words are written only when they change), then voxel mode, the hop mask, the barriers per
    trajectory and the division's thin-pass masks (at most 4; VX_SET), and timeline mode. Load the timeline
    before and the slots after."""
    p.w(A_SEL, lanes)
    last: dict[int, int] = {}
    for tgt, addr, v in entries:
        for i, wd in enumerate(words(v, 4)):
            if last.get(i) != wd:
                p.w(A_STG_V + i, wd)
                last[i] = wd
        p.w(A_CMD, (OP_VX_CFG << 28) | (tgt << 24) | addr)
    assert len(div_masks) <= 4
    dm = [0, 0, 0, 0]
    for k, mk in enumerate(div_masks):
        dm[k] = mk
    p.w(A_STG_V, hop_mask)
    p.w(A_STG_V + 1, nbar)
    p.w(A_STG_V + 2, dm[0] | (dm[1] << 16))
    p.w(A_STG_V + 3, dm[2] | (dm[3] << 16))
    p.cmd(OP_VX_SET, 1)
    p.cmd(OP_SET_MODE, MODE_TL)                              # voxel mode runs on timeline mode


def read_voxel(p: Program, lane: int, jobs: int) -> None:
    """A voxel lane's barrier status (VX_ST, VX_DCYC, VX_DRAWS) and its jobs' RNG states (4 words each)."""
    p.w(A_RDSEL, lane << 8)
    for a in (A_VX_ST, A_VX_DCYC, A_VX_DRAWS):
        p.r(a)
    for j in range(jobs):
        p.w(A_VX_RA, j)
        p.wait(8)
        for i in range(4):
            p.r(A_VX_R + i)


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
