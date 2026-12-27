"""Timeline mode (docs/board_tier1.md): the C copy (stage1/c/lane_a.c, LANE_A 4–8) must reproduce the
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
EXE = Path(os.environ.get("SSA_LANE_EXE") or HERE / "c" / "lane_a.exe")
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


def _network(x0, reactions, tables):
    """CompiledModel of (rate, reactant pattern, net change) rows; the first len(tables) read tables."""
    from ssa_model import rate_table
    tabs = [rate_table.fit(f) for f in tables]
    C, ce = [], []
    for j, (c, _, _) in enumerate(reactions):
        mm, e = math.frexp(c)
        Cj, ej = int(round(mm * (1 << 17))), e - 17
        if Cj == 1 << 17:
            Cj, ej = Cj >> 1, ej + 1
        C.append(Cj)
        ce.append(ej - (tabs[j].bias if j < len(tabs) else 0))
    return CompiledModel("tables", [f"s{i}" for i in range(len(x0))], list(x0), C, ce, [r for _, r, _ in reactions],
                         [sorted(n) for _, _, n in reactions], [0.0] * len(reactions), tabs)


def case_repressor():
    """The repressilator (docs/rational_lane.md): 3 repressed transcriptions through rate tables."""
    kt, kp, tl = math.log(2) / 2, math.log(2) / 10, 60 * 0.167
    rx = [(1.0, (((i + 2) % 3 + 3, 1),), [(i, 1)]) for i in range(3)]
    rx += [(0.03, (), [(i, 1)]) for i in range(3)] + [(tl, ((i, 1),), [(i + 3, 1)]) for i in range(3)]
    rx += [(kt, ((i, 1),), [(i, -1)]) for i in range(3)] + [(kp, ((i + 3, 1),), [(i + 3, -1)]) for i in range(3)]
    m = _network([0, 20, 0, 0, 0, 0], rx, [lambda p: 29.97 * 1600 / (1600 + p * p)] * 3)
    T = 2.0
    return m, T, Timeline.single(m, G0=_fix(0.5, T), DG=_fix(0.5, T), GN=3)


def case_totals():
    """The repressilator with the exact average over a two-site operator at the total repressor count: 3
    transcriptions and 3 repressor decays through rate tables, the decays reading the species they consume."""
    kt, kp, tl = math.log(2) / 2, math.log(2) / 10, 60 * 0.167
    W = lambda n: 1 + 2 * n / 224 + n * (n - 1) / 2016  # noqa: E731
    make, decay = lambda n: 29.97 / W(n), lambda n: kp * (n - (2 * n / 224 + 2 * n * (n - 1) / 2016) / W(n))
    rx = [(1.0, (((i + 2) % 3 + 3, 1),), [(i, 1)]) for i in range(3)] + [(1.0, ((i + 3, 1),), [(i + 3, -1)]) for i in range(3)]
    rx += [(0.03, (), [(i, 1)]) for i in range(3)] + [(tl, ((i, 1),), [(i + 3, 1)]) for i in range(3)]
    rx += [(kt, ((i, 1),), [(i, -1)]) for i in range(3)]
    m = _network([0, 20, 0, 0, 0, 0], rx, [make] * 3 + [decay] * 3)
    T = 2.0
    return m, T, Timeline.single(m, G0=_fix(0.5, T), DG=_fix(0.5, T), GN=3)


def case_laws():
    """Four different laws at counts from 0 to 100,000 (every table region), whose rates also step with
    the window: repression n = 4, activation n = 3.5, Michaelis-Menten, substrate inhibition."""
    laws = [lambda x: 1 / (1 + (x / 1000) ** 4), lambda x: x ** 3.5 / (5000 ** 3.5 + x ** 3.5), lambda x: x / (777 + x),
            lambda x: x / (50 + x + x * x / 200)]
    rx = [(5e3, ((0, 1),), [(0, 1)]), (4e4, ((1, 1),), [(1, -127)]), (9e3, ((2, 1),), [(2, -1), (3, 1)]),
          (7e3, ((3, 1),), [(3, -1)]), (2e2, (), [(1, 127)]), (1.0, ((0, 1),), [(0, -1)]), (3e3, (), [(0, -1), (0, 1)][1:])]
    m = _network([900, 100000, 60, 0], rx, laws)
    T = 0.05
    C, ce = _scaled(m, [0.5, 1.0, 2.0, 1.5, 1.0, 1.0, 1.0])
    return m, T, Timeline([list(m.C), C], [list(m.ce), ce], [_fix(0.02, T), NEVER], [False] * 2, [False] * 2,
                          G0=_fix(0.01, T), DG=_fix(0.01, T), GN=4)


def case_sums():
    """Revision 5: tables of weighted sums, times a third count or a second table, with weights that change per
    window as a growing volume's do. A changing enzyme, competitive inhibition, two Hill terms, a crowded source."""
    from ssa_model import rate_table
    from ssa_model.rate_table import W_ONE, Arg
    fits = [rate_table.fit(lambda u: 1 / (400 + u), 1024, True), rate_table.fit(lambda u: 1 / (90 + u), 1024, True),
            rate_table.fit(lambda u: 1 / (1 + (u / 700) ** 3), 1024, True), rate_table.fit(lambda u: u * u / (2e4 + u * u), 1024, True),
            rate_table.fit(lambda u: 50 / (1 + u / 8), 1024)]
    # 0 S E, 1 enzyme, 2 inhibitor, 3 product
    rx = [(9.0, ((0, 1),), [(0, -1), (3, 1)]), (4e3, ((0, 1),), [(0, -1), (3, 1)]), (1.0, ((3, 1),), [(1, 1)]),
          (0.0, ((0, 1),), []), (40.0, ((1, 1),), [(2, 1)]), (3e3, (), [(0, 1)]), (0.7, ((1, 1),), [(1, -1)]),
          (0.4, ((2, 1),), [(2, -1)]), (0.05, ((3, 1),), [(3, -127)])]
    m = _network([3000, 40, 11, 90000], rx, [lambda x: 1.0] * 5)
    for j, tab in enumerate(fits):
        m.ce[j] += m.tables[j].bias - tab.bias - (fits[j + 1].bias if j == 2 else 0)
    m.ce[2] = 10 - fits[2].bias - fits[3].bias             # mode 2 leaves the constant out: about 1024 x 0.15 per unit time
    m.tables = fits
    m.args = [Arg(0, -1, 1, 1), Arg(0, 2, 1, 0), Arg(3, 1, 2), Arg(0), Arg(1, 2)]
    T = 0.3
    C2, ce2 = _scaled(m, [0.8, 0.8, 1, 1, 1.25, 1.25, 1, 1, 1])
    w = lambda f, g=0.0: (round(f * W_ONE), round(g * W_ONE))  # noqa: E731
    return m, T, Timeline([list(m.C), C2], [list(m.ce), ce2], [_fix(0.13, T), NEVER], [False] * 2, [False] * 2,
                          G0=_fix(0.1, T), DG=_fix(0.1, T), GN=2,
                          wt=[[w(7.3), w(3.1, 12.9), w(0.013, 1.7), w(1.0), w(1.0, 1.0)],
                              [w(5.84), w(2.48, 10.32), w(0.0104, 1.36), w(0.8), w(1.0, 1.0)]])


# need 3, 4, 6 and 5 rate tables; the last one of revision 5
RATE_CASES = {"repressor": case_repressor, "laws": case_laws, "totals": case_totals, "sums": case_sums}
W5B_CASES = {"rise": case_ramp, "fall": lambda: case_ramp(True), "edge": case_edge,
             "threshold": case_trigger, "below": lambda: case_trigger(True)}


@pytest.mark.skipif(not EXE.exists(), reason="build stage1/c/lane_a.exe first")
@pytest.mark.parametrize("name", [*CASES, *W5B_CASES, *RATE_CASES])
def test_tl_c_matches_python(tmp_path, name):
    m, T, tl = (CASES | W5B_CASES | RATE_CASES)[name]()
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
