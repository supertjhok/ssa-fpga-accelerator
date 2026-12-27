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
        a, t = R.address(x)
        x0, n = R.segment(a)
        assert x0 <= x < x0 + n and t == (x - x0) * 1024 // n
    assert R.address(R.XMAX)[0] == R.DEPTH - 1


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
    assert refuse(model(two), (1.0,), tables=4)
    assert refuse(model(), (1.0,), tables=4) is None
    extra = [I.Reaction(f"l{k}", {0: 1}, model().reactions[2].prop, "c") for k in range(4)]
    with pytest.raises(Refused, match="4 rate tables"):
        compile_tl(model(extra=extra), 1.0, tables=4)
    eats = I.Reaction("eats", {1: -1}, model().reactions[2].prop, "c")                  # rate > 0 at count 0
    assert "count zero" in refuse(model(extra=[eats]), (1.0,), tables=4)
