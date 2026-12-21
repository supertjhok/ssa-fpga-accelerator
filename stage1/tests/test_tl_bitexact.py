"""Timeline mode (docs/board_tier1.md): the C copy (stage1/c/lane_a.c, LANE_A 4–6) must reproduce the
Python specification (ssa_model.lane_a.simulate_tl) record for record: kind, index, time,
statistics, absorbed flag and counts, over several trajectories back to back on each stream (a
refilled slot), including the ARM's actions at pauses (ssa_model.arm_w5, include/ssa_w5.h)."""
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from ssa_model.arm_w5 import OP, Assign, Divide  # noqa: E402
from ssa_model.lane_a import (NEVER, CompiledModel, LaneConfig, Timeline, export_text_tl,  # noqa: E402
                              run_sequence_tl)

ROOT = HERE.parent
EXE = HERE / "c" / "lane_a.exe"
MINGW = Path(os.environ.get("SSA_MINGW_BIN", r"C:\msys64\mingw64\bin"))
TESTS = ROOT / "third_party/converted/tests"


def _ft(T):
    return 62 - max(1, math.ceil(math.log2(T + 1)))


def _fix(t, T):
    return int(round(t * (1 << _ft(T))))


def _scaled(m: CompiledModel, f: list[float], Mc: int = 17):
    """Window constants: reaction j's constant times f[j], rounded to Mc bits as from_network does."""
    C, ce = [], []
    for j in range(len(m.C)):
        c = m.C[j] * 2.0 ** m.ce[j] * f[j]
        mm, e = math.frexp(c)
        Cj, ej = int(round(mm * (1 << Mc))), e - Mc
        if Cj == 1 << Mc:
            Cj, ej = Cj >> 1, ej + 1
        C.append(Cj)
        ce.append(ej)
    return C, ce


def case_grid():
    m = CompiledModel.from_net_file(TESTS / "dimerisation.net")
    T = 5.0
    return m, T, Timeline.single(m, G0=0, DG=_fix(0.5, T), GN=9)


def case_windows():
    """birth-death with the birth rate stepped every 0.7 (an absolute schedule, then unbounded)."""
    m = CompiledModel.from_net_file(TESTS / "birth_death.net")
    T = 6.0
    W = 6
    C, ce, D = [], [], []
    for w in range(W):
        c, e = _scaled(m, [1.0 + 0.3 * w if len(r) == 0 else 1.0 for r in m.reac])
        C.append(c)
        ce.append(e)
        D.append(_fix(0.7, T) if w < W - 1 else NEVER)
    return m, T, Timeline(C, ce, D, [False] * W, [False] * W, G0=_fix(0.25, T), DG=_fix(0.4, T), GN=100)


def case_division():
    """two-stage expression in a growing cell: 4 volume windows per cycle (order-0 and order-2 laws
    scaled), division at the end of each cycle (pause: binomial halving of every species but the
    first), the cycle repeating (wrap to window 0)."""
    m = CompiledModel.from_net_file(TESTS / "two_stage.net")
    T = 5.0
    W = 4
    C, ce, D = [], [], []
    for w in range(W):
        v = 2 ** ((w + 0.5) / W)
        c, e = _scaled(m, [v ** (1 - sum(n for _, n in r)) for r in m.reac])
        C.append(c)
        ce.append(e)
        D.append(_fix(0.3, T))
    keep = 0
    acts = {W - 1: [Divide([s for s in range(len(m.x0)) if s != keep])]}
    tl = Timeline(C, ce, D, [w == W - 1 for w in range(W)], [w == W - 1 for w in range(W)],
                  G0=_fix(0.1, T), DG=_fix(0.3, T), GN=16, WRAP0=0, actions=acts, dseed=12345)
    return m, T, tl


def case_dose():
    """telegraph with a dose at t = 1.5 (species 1 += 40, species 0 set to (x0 > 0) * 3) and a
    second at t = 3 (species 1 set to x1 / 2, floor(x + 0.5) by the assignment's rounding)."""
    m = CompiledModel.from_net_file(TESTS / "telegraph.net")
    T = 5.0
    c, e = list(m.C), list(m.ce)
    d1 = [(OP["count"], 1), (OP["const"], 40.0), (OP["+"], 0)]
    d0 = [(OP["count"], 0), (OP["const"], 0.0), (OP[">"], 0), (OP["const"], 3.0), (OP["*"], 0)]
    half = [(OP["count"], 1), (OP["const"], 2.0), (OP["/"], 0)]
    tl = Timeline([c, c, c], [e, e, e], [_fix(1.5, T), _fix(1.5, T), NEVER], [True, True, False],
                  [False] * 3, G0=0, DG=_fix(0.5, T), GN=10,
                  actions={0: [Assign([1, 0], [d1, d0])], 1: [Assign([1], [half])]}, dseed=7)
    return m, T, tl


CASES = {"grid": case_grid, "windows": case_windows, "division": case_division, "dose": case_dose}


def case_ramp(falling=False):
    m = CompiledModel.from_net_file(TESTS / "birth_death.net")
    T = 4.
    tl = Timeline.single(m, _fix(.5, T), _fix(.5, T), 7)
    tl.ramp = (0, falling)
    return m, T, tl


def case_trigger(below=False):
    m, T, tl = case_ramp(below)
    if below:
        m.x0[0] = 6
        tl.C[0], tl.ce[0] = _scaled(m, [.5, 18.])
    tl.trigger = (0, 5, below)
    tl.actions[512] = [Assign([0], [[(OP["const"], 9. if below else 1.)]])]
    return m, T, tl


def case_edge(M=16):
    """Highest indices and high bit of the threshold, with simultaneous assignments."""
    T = 2.
    m = CompiledModel("edge", [f"X{i}" for i in range(16)], [0]*15 + [65534],
                      [0]*(M-1) + [65536], [0]*(M-1) + [-12], [()]*M,
                      [[] for _ in range(M-1)] + [[(15, 1)]], [0.]*M)
    tl = Timeline.single(m, _fix(.5, T), _fix(.5, T), 3)
    tl.ramp = (M-1, False)
    tl.trigger = (15, 65537, False)
    tl.actions[512] = [Assign([15, 0], [[(OP["const"], 65534.)], [(OP["count"], 15)]])]
    return m, T, tl


W5B_CASES = {"rise": case_ramp, "fall": lambda: case_ramp(True), "edge": case_edge,
             "threshold": case_trigger, "below": lambda: case_trigger(True)}


@pytest.mark.skipif(not EXE.exists(), reason="build stage1/c/lane_a.exe first")
@pytest.mark.parametrize("name", [*CASES, *W5B_CASES])
def test_tl_c_matches_python(tmp_path, name):
    m, T, tl = (CASES | W5B_CASES)[name]()
    cfg = LaneConfig(count_bits=17)
    f = tmp_path / "model.txt"
    f.write_text(export_text_tl(m, cfg, tl, T))
    seed, first, counts = 31, 5, [3, 1, 2]
    (tmp_path / "counts.txt").write_text(" ".join(map(str, counts)))
    env = dict(os.environ, PATH=str(MINGW) + os.pathsep + os.environ.get("PATH", ""))
    out = subprocess.run([str(EXE), str(f), str(seed), str(first), str(len(counts)), "recs",
                          str(tmp_path / "counts.txt"), "2"], capture_output=True, text=True, check=True,
                         env=env).stdout.splitlines()
    want = []
    for i, n in enumerate(counts):
        for r in run_sequence_tl(m, cfg, tl, T, n, seed=seed, index=first + i):
            want.append([first + i, r.kind, r.k, r.t, *r.stats, int(r.absorbed), *r.x])
    got = [[int(v) for v in line.split()] for line in out]
    assert len(got) == len(want)
    for a, b in zip(got, want):
        assert a == b
    kinds = {r[1] for r in want}
    assert 1 in kinds and 0 in kinds                     # grid and final records
    if name in ("division", "dose", "threshold", "below", "edge"):
        assert 2 in kinds                                # pauses happened
    if name == "edge":
        assert any(row[11] == 65537 for row in got)       # pre-assignment value
