"""Rate tables (docs/rational_lane.md): fit error, table limits, and the compiler's path from the IR."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "stage1"), str(ROOT / "stage2"), str(ROOT / "compiler")]
import ir as I  # noqa: E402
from ssa_model import rate_table as R  # noqa: E402
from ssa_model.lane_a import LaneConfig, export_text_tl  # noqa: E402

from ssafpga.lane_w5 import Refused, compile_tl, refuse  # noqa: E402


def hill(k, n, act=False):
    return lambda x: (x ** n if act else k ** n) / (k ** n + x ** n)


def test_addresses_cover_every_count_once():
    for x in [*range(300), 1023, 1024, 65535, 65536, R.XMAX]:
        a, t = R.address(x << R.TB)
        x0, n = R.segment(a)
        assert x0 <= x < x0 + n and t == (x - x0) * 16384 // n
        a, t = R.address((x << R.TB) + 12345)                         # between counts
        x0, n = R.segment(a)
        assert x0 <= x < x0 + n and t == ((x - x0 << R.TB) + 12345) // n
    assert R.address(R.XMAX << R.TB)[0] == R.DEPTH - 1 and R.address((1 << 35) - 1) == (R.FULL - 1, (1 << R.TB) - 1)


@pytest.mark.parametrize("f, tol", [(hill(40, 2), 6e-7), (hill(1000, 4), 3e-6), (hill(5000, 3.5, True), 4e-7),
                                    (hill(40, 4, True), 2e-7), (hill(40, 4, True), 2e-7), (lambda x: x / (777 + x), 2e-7), (lambda x: 3 * x, 1e-15)])
def test_error(f, tol):
    t = R.fit(f)
    xs = [*range(2000), *range(2000, R.XMAX, 37), R.XMAX]
    assert max(abs(t.value(x) / f(x) - 1) for x in xs if f(x)) < tol
    assert max(abs(t.value(x) / f(x) - 1) for x in range(1, 128)) < 2 ** -23      # own entry: rounding only
    assert t.value(0) == pytest.approx(f(0), rel=1e-7)
    assert all(0 <= t(x)[0] < 1 << 24 for x in xs) and all(0 <= w < 1 << 72 for w in t.words())


@pytest.mark.parametrize("f", [hill(500, 12), lambda x: x - 5.0, lambda x: 0.0, lambda x: float("nan")])
def test_refused(f):
    with pytest.raises(ValueError):
        R.fit(f)


def model(code=None, extra=()):
    law = code or [["c", 50.0], ["c", 100.0], ["n", 1], ["c", 2.0], ["^"], ["c", 100.0], ["+"], ["/"], ["*"]]
    rx = [I.Reaction("birth", {0: 1}, I.MassAction(3.0, {}), "c"), I.Reaction("make", {1: 1}, I.MassAction(2.0, {0: 1}), "c"),
          I.Reaction("law", {0: 1}, I.Program("rational", law), "c"), I.Reaction("decay", {1: -1}, I.MassAction(0.1, {1: 1}), "c")]
    return I.ModelIR("m", ["a", "b"], [0, 5], [*rx, *extra], ["c", "c"], [I.Compartment("c", 1.0)])


def test_compile_puts_tables_first():
    cm, tl, _ = compile_tl(model(), 1.0, (0.5, 1.0), tables=4)
    assert len(cm.tables) == 1 and cm.reac[0] == ((1, 1),) and cm.net[0] == [(0, 1)] and len(cm.C) == 4
    x = 7
    m, s = cm.tables[0](x)
    assert tl.C[0][0] * m * 2.0 ** (s + tl.ce[0][0]) == pytest.approx(50 * 100 / (100 + x * x), rel=1e-6)
    text = export_text_tl(cm, LaneConfig(count_bits=17), tl, 1.0)
    assert text.startswith("LANE_A 7") and text.count("\n") > R.DEPTH


def test_refusals():
    assert "rational" in refuse(model(), (1.0,))                                     # an image without tables
    two = [["n", 0], ["n", 1], ["*"], ["c", 1.0], ["n", 1], ["+"], ["/"]]              # reads two counts
    assert refuse(model(two), (1.0,), tables=4, sums=False)                          # tables of one count
    assert refuse(model(two), (1.0,), tables=4) is None                              # of weighted sums
    assert refuse(model(), (1.0,), tables=4) is None
    extra = [I.Reaction(f"l{k}", {0: 1}, model().reactions[2].prop, "c") for k in range(4)]
    with pytest.raises(Refused, match="lane has 4"):
        compile_tl(model(extra=extra), 1.0, tables=4)
    eats = I.Reaction("eats", {1: -1}, model().reactions[2].prop, "c")                  # rate > 0 at count 0
    assert "count zero" in refuse(model(extra=[eats]), (1.0,), tables=4)


# ---- what the supervisor may send to the board ------------------------------------------------------------
def problem(ir, T=2.0, times=None):
    from ssafpga import Model, config
    from ssafpga import engines as E
    return E.Problem(Model(None, config.ROOT / f"{ir.name}.net", ir), T, times=times)


def one(law, net, extra=(), **k):
    """Species a, b; a made at a constant rate; one reaction with the law."""
    rx = [I.Reaction("in", {0: 1}, I.MassAction(20.0, {}), "c"), I.Reaction("law", net, I.Program("rational", law), "c"), *extra]
    return I.ModelIR("one", ["a", "b"], [3, 5], rx, ["c", "c"], [I.Compartment("c", 1.0)], **k)


MM = [["c", 30.0], ["n", 0], ["*"], ["c", 40.0], ["n", 0], ["+"], ["/"]]


def test_vectorized_law_is_the_ir_law():
    from ssafpga.lane_w5 import _all_counts
    step = [["c", 7.0], ["n", 0], ["c", 300.0], [">"], ["n", 0], ["c", 2.0], ["^"], ["c", 9.0], ["+"], ["pw", 1]]
    both = [["n", 0], ["c", 5.0], [">="], ["n", 0], ["c", 90.0], ["<"], ["and", 2], ["n", 0], ["neg"], ["exp"], ["*"]]
    for code in (MM, step, both):
        got = _all_counts(code)
        assert all(got[x] == pytest.approx(I.run(code, [x], 0, {}, {}), rel=1e-14) for x in [*range(400), 5000, R.XMAX])
    t = R.fit(hill(1000, 4))
    assert all(t.values()[x] == t.value(x) for x in [*range(300), 1023, 1024, 65535, 65536, R.XMAX])


def test_a_table_must_follow_the_law_at_every_count():
    jump = [["c", 1.0], ["n", 0], ["c", 5003.0], [">"], ["c", 2.0], ["pw", 1]]
    spike = [["c", 9.0], ["n", 0], ["c", 70001.0], ["=="], ["c", 2.0], ["pw", 1]]       # between the counts fit() looks at
    assert "near count" in refuse(one(jump, {1: 1}), (1.0,), tables=6)
    assert "does not follow the law near count 70001" in refuse(one(spike, {1: 1}), (1.0,), tables=6)
    low = [["c", 1.0], ["n", 0], ["c", 50.0], [">"], ["c", 2.0], ["pw", 1]]              # counts to 127 have entries of their own
    assert refuse(one(low, {1: 1}), (1.0,), tables=6) is None


def test_a_reaction_consumes_only_what_its_law_reads():
    assert refuse(one(MM, {0: -1, 1: 1}), (1.0,), tables=6) is None
    assert "consumes b, which its rate law does not read" in refuse(one(MM, {1: -1}), (1.0,), tables=6)
    assert "at count 1" in refuse(one(MM, {0: -2}), (1.0,), tables=6)                    # rate > 0 with one molecule


def test_constant_counts_are_constants():
    es = [["c", 6.0], ["n", 1], ["*"], ["n", 0], ["*"], ["c", 40.0], ["n", 0], ["+"], ["/"]]    # k E S / (K + S), E = 5
    a, b = (compile_tl(one(x, {0: -1}), 1.0, tables=6)[0].tables[0] for x in (es, MM))
    assert (a.values() == b.values()).all()
    moves = I.Reaction("e", {1: 1}, I.MassAction(1.0, {}), "c")
    assert "several changing counts (a, b)" in refuse(one(es, {0: -1}, [moves]), (1.0,), tables=6, sums=False)
    assert refuse(one(es, {0: -1}, [moves]), (1.0,), tables=6) is None
    fixed = compile_tl(one([["n", 1], ["c", 2.0], ["/"]], {0: 1}), 1.0, tables=6)[0]             # reads only the constant count
    assert not fixed.tables and fixed.C[1] * 2.0 ** fixed.ce[1] == pytest.approx(2.5, rel=1e-5)


def test_refusals_name_the_reason():
    par = [["p", "k"], *MM[1:]]
    ev = [I.Event("e", {"time": 0.5}, [I.Assignment("parameter", "k", [["c", 2.0]])])]
    m = one(par, {0: -1}, parameters={"k": 30.0})
    assert refuse(m, (1.0,), tables=6) is None
    m.events = ev
    assert "a parameter that an event changes" in refuse(m, (1.0,), tables=6, sums=False)
    vol = one([*MM, ["V", "c"], ["*"]], {0: -1})
    vol.compartments[0].law = I.VolumeLaw("exponential", 0.3)
    assert "a volume that changes" in refuse(vol, (1.0,), tables=6, sums=False)
    assert refuse(m, (1.0,), tables=6) is None and refuse(vol, (1.0,), tables=6) is None
    m = one([*MM, ["t"], ["*"]], {0: -1})
    assert "reads the time" in refuse(m, (1.0,), tables=6)


def test_board_uses_the_rate_table_image(monkeypatch, tmp_path):
    from ssafpga import engines as E
    from ssafpga import images
    name, code, lanes, size = E.TABLE_IMAGE
    assert images.RELEASES[name] == code
    d = tmp_path / name
    d.mkdir()
    for f in ("ssa_zc706.bit", "ssa_zc706_ps7_init.tcl"):
        (d / f).write_text("")
    (d / "image_id.txt").write_text(f"{code:08X}")
    monkeypatch.setattr(images, "installed", lambda b: tmp_path / Path(b).name)
    p, b = problem(one(MM, {0: -1, 1: 1}), times=(1.0, 2.0)), E.Board()
    assert b.capable(p) is None and E.LaneC().capable(p) is None and b.size(p) == size
    assert b._direct_image(p) == (d, code, lanes) and b.streams(p) == 64 * lanes
    (d / "image_id.txt").write_text("55A30810")                                         # not a rate-table image
    assert b._direct_image(p)[0] is None and TABLE_ERROR in b.eligible(p)
    plain = problem(model(code=None).__class__("m", ["a"], [1], [model().reactions[1]], ["c"], [I.Compartment("c", 1.0)]))
    plain.ir.reactions[0] = I.Reaction("in", {0: 1}, I.MassAction(1.0, {}), "c")
    assert E.rate_tables(plain) == 0                                                     # keeps the 9-lane image
    many = [I.Reaction(f"l{k}", {1: 1}, I.Program("rational", MM), "c") for k in range(6)]
    assert "7 rate tables" in b.capable(problem(one(MM, {0: -1}, many)))
    wide = [I.Reaction(f"l{k}", {1: 1}, I.MassAction(1.0, {}), "c") for k in range(15)]
    assert "16 x 16" in b.capable(problem(one(MM, {0: -1}, wide)))


TABLE_ERROR = "nonlinear rate laws need the rate-table image"


def test_lane_copy_agrees_with_rssa():
    import numpy as np

    from ssafpga import config
    from ssafpga import engines as E
    if not (config.lane_exe().exists() and (E.STUDY / "hybrid.exe").exists()):
        pytest.skip("build lane_a.exe and hybrid.exe")
    out = I.Reaction("out", {1: -1}, I.MassAction(0.7, {1: 1}), "c")
    p, n = problem(one(MM, {0: -1, 1: 1}, [out]), 8.0, (2.0, 5.0, 8.0)), 40000
    a, b = E.LaneC().run(p, n, 5, threads=4).mom, E.RssaCpu().run(p, n, 6, threads=4).mom
    va, vb = a.M2 / n, b.M2 / n
    assert np.all(np.abs(a.mean - b.mean) < 4.5 * np.sqrt((va + vb) / n))
    assert np.all(np.abs(va - vb) < 4.5 * np.sqrt((a.M4 / n - va ** 2 + b.M4 / n - vb ** 2) / n))


def test_own_jtag_tools_do_not_exclude_the_board(monkeypatch, tmp_path):
    """hw_server outlives an image load by 20 s: the next model may need another image."""
    import time

    from ssafpga import engines as E
    from ssafpga import net
    p, b, tools = problem(one(MM, {0: -1, 1: 1})), E.Board(), ["hw_server.exe"]
    monkeypatch.setattr(E, "foreign_board_tools", lambda: list(tools))
    monkeypatch.setattr(E.Board, "net_image", lambda self, p: tmp_path)
    monkeypatch.setattr(E.Board, "probe", lambda self, p: False)
    assert "may be in use" in b.eligible(p)                                              # another user's
    monkeypatch.setattr(net, "jtag_done", time.monotonic())
    assert b.eligible(p) is None
    monkeypatch.setattr(E.time, "sleep", lambda s: tools.clear())
    E.await_own_tools()
    assert not tools                                                                     # waited until they had stopped
    tools.append("xsdb.exe")
    monkeypatch.setattr(net, "jtag_done", time.monotonic() - 60)
    E.await_own_tools()
    assert tools and "may be in use" in b.eligible(p)                                    # does not wait for others
