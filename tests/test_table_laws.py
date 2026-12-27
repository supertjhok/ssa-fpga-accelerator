"""Nonlinear laws of several counts and in growing volumes on rate tables (docs/rational_lane.md, ssafpga/table_laws.py):
which laws have the form, the lane's propensity against the law in every window, and the statistics of the C copy
against an engine that evaluates the law itself."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "stage1"), str(ROOT / "stage2"), str(ROOT / "compiler")]
import ir as I  # noqa: E402
from ssa_model import rate_table as R  # noqa: E402
from ssa_model.lane_a import LaneConfig, export_text_tl, propensity  # noqa: E402

from ssafpga import table_laws as T  # noqa: E402
from ssafpga.lane_w5 import compile_tl, refuse, table_error  # noqa: E402


def rpn(text: str) -> list:
    """'E S * K' style postfix: S E I are counts 0 1 2, V the volume, k a parameter."""
    names = {"S": 0, "E": 1, "I": 2}
    return [["n", names[w]] if w in names else ["V", "c"] if w == "V" else ["p", "k"] if w == "k" else
            [w] if w in "+-*/^" else ["c", float(w)] for w in text.split()]


FIXED = [[{}, {}]]
GROW = [[{"c": v}, {}] for v in (1.0, 1.3, 1.99)]
DOSE = [[{}, {"k": k}] for k in (300.0, 50.0, 1200.0)]
COMPETE = "S 300 1 I 40 / + * S + /"                                     # S / (K (1 + I / Ki) + S)
HILLS = "S 300 S + / 1 1 I 90 / 2.5 ^ + / *"                             # S / (K + S) x 1 / (1 + (I / Ki)^2.5)


@pytest.mark.parametrize("text, eats, states, mode, tables", [
    ("E S * 300 S + /", {0: 1}, FIXED, 1, 1), (COMPETE, {0: 1}, FIXED, 1, 1), ("S 300 S + E + /", {0: 1}, FIXED, 1, 1),
    (HILLS, {0: 1}, FIXED, 2, 2), ("5 S * 300 V * S + / V *", {0: 1}, GROW, 1, 1), ("V 1 S 80 V * / 2 ^ + /", {}, GROW, 0, 1),
    ("E S * 300 V * S + /", {0: 1}, GROW, 1, 1), ("S k S + /", {0: 1}, DOSE, 1, 1), ("S 3 1 I 4.3 / + * S + /", {0: 1}, FIXED, 1, 1)])
def test_forms(text, eats, states, mode, tables):
    code = rpn(text)
    law = T.law(code, {o[1] for o in code if o[0] == "n"}, eats, states)
    assert law.mode == mode and len(law.tables) == tables and law.error < 5e-6
    rng, n = np.random.default_rng(1), 3000
    for s in states:                                                     # other counts than table_laws.check's
        x = {i: rng.integers(1, 1 << rng.integers(3, 17), n) for i in law.free}
        want = T.smooth(code, x, *s)[0]
        assert np.max(np.abs(law.lane(x, *law.window(s)) / want - 1)) < T.TOL_LAW


@pytest.mark.parametrize("text, eats, states, why", [
    ("S 300 S 1 I 50 / + * + /", {0: 1}, FIXED, "does not have the form"),                  # uncompetitive
    ("E S * 300 S + I + /", {0: 1}, FIXED, "does not have the form"),                       # three counts, one a factor twice
    ("E S * 300 S + /", {2: 1}, FIXED, "count zero of a species it consumes"),
    ("E S * 300 S + /", {0: 2}, FIXED, "count 1 of a species it consumes"),
    ("V S 300 V * S + / * 1 1 I 90 V * / 2 ^ + / *", {}, GROW, "common rate changes with time"),
    ("5000 100 S S * + /", {0: 1}, FIXED, "at counts 0"),                                  # positive at count zero
    ("S I - 300 +", {}, FIXED, "negative")])
def test_refusals(text, eats, states, why):
    code = rpn(text)
    with pytest.raises(T.NoForm, match=why):
        T.law(code, {o[1] for o in code if o[0] == "n"}, eats, states)


def cell(laws, extra=(), growth=None, x0=(300, 20, 40), **k):
    """Species S, E, I in one compartment; laws: (postfix, net change)."""
    law = I.VolumeLaw("exponential", growth) if growth else None
    comp = I.Compartment("c", 1.0, law, I.Division(2.0, 1.0)) if growth else I.Compartment("c", 1.0)
    rx = [I.Reaction(f"law{j}", net, I.Program("rational", rpn(t)), "c") for j, (t, net) in enumerate(laws)]
    return I.ModelIR("cell", ["S", "E", "I"], list(x0), [*rx, *extra], ["c"] * 3, [comp], **k)


def enzymes():
    """Substrate made at a constant rate, converted by an enzyme that is itself made and lost, with an inhibitor."""
    ma = lambda c, p: I.MassAction(c, p)  # noqa: E731
    return cell([("6 E * S * 120 S + /", {0: -1, 2: 1}), ("90 S * 60 1 I 30 / + * S + /", {0: -1}), (HILLS + " 40 *", {1: 1})],
                [I.Reaction("in", {0: 1}, ma(150.0, {}), "c"), I.Reaction("e-", {1: -1}, ma(0.5, {1: 1}), "c"),
                 I.Reaction("i-", {2: -1}, ma(1.0, {2: 1}), "c")])


def growing():
    """A dividing cell: a repressed source, V f(I / V), and a Michaelis-Menten loss in concentrations."""
    ma = lambda c, p, **s: I.MassAction(c, p, **s)  # noqa: E731
    return cell([("V 200 * 1 I 60 V * / 2 ^ + /", {0: 1}), ("E S * 3 * 100 V * S + /", {0: -1, 2: 1})],
                [I.Reaction("e", {1: 1}, ma(10.0, {}, scales={"V:c": 1.0}), "c"), I.Reaction("e-", {1: -1}, ma(0.3, {1: 1}), "c"),
                 I.Reaction("i-", {2: -1}, ma(0.8, {2: 1}), "c")], growth=0.5)


@pytest.mark.parametrize("make, T_end", [(enzymes, 2.0), (growing, 3.0)])
def test_lane_propensity_follows_the_law_in_every_window(make, T_end):
    m, cfg = make(), LaneConfig(count_bits=17)
    cm, tl, _ = compile_tl(m, T_end, (1.0, T_end), tables=6)
    assert table_error(m, T_end) < T.TOL_TABLE and len(cm.args) == len(cm.tables) == len(tl.wt[0])
    assert export_text_tl(cm, cfg, tl, T_end).startswith("LANE_A 8") and all(a + b <= R.W_SUM for r in tl.wt for a, b in r)
    names, one, t = {r.id: r for r in m.reactions}, 1 << cm_ft(T_end), 0
    laws = [j for j, g in enumerate(cm.args) if not (j and cm.args[j - 1].mode == 2)]
    rng = np.random.default_rng(4)
    for w in range(0, len(tl.D), max(1, len(tl.D) // 40)):
        a = sum(tl.D[:w]) / one
        b = min(T_end, a + tl.D[w] / one)
        if a >= T_end:
            break
        c = m.compartments[0]
        v = 1.0 if not c.varies else np.exp(0.5 * ((a + b) / 2 % (np.log(2) / 0.5)))
        for j, r in zip(laws, [r for r in m.reactions if isinstance(r.prop, I.Program)]):
            for x in rng.integers(0, 2000, (12, 3)).tolist():
                got = propensity(cm, j, x, tl.C[w][j], 24, tl.wt[w]) * 2.0 ** tl.ce[w][j]
                assert got == pytest.approx(I.run(names[r.id].prop.code, x, 0.0, {"c": float(v)}, {}), rel=4e-5)


def cm_ft(T_end):
    from ssafpga.lane_w5 import ft_of
    return ft_of(T_end, LaneConfig(count_bits=17))


@pytest.mark.parametrize("make, T_end", [(enzymes, 3.0), (growing, 3.0)])
def test_statistics_agree_with_an_engine_that_evaluates_the_law(make, T_end):
    from ssafpga import config
    from ssafpga import engines as E
    from ssafpga.model import Model
    if not (config.lane_exe().exists() and (E.STUDY / "hybrid.exe").exists()):
        pytest.skip("build lane_a.exe and hybrid.exe")
    p, n = E.Problem(Model(None, config.ROOT / "cell.net", make()), T_end, times=(1.0, T_end)), 20000
    a, b = E.LaneC().run(p, n, 5, threads=6).mom, E.RssaCpu().run(p, n, 6, threads=6).mom
    va, vb = a.M2 / n, b.M2 / n
    assert np.all(np.abs(a.mean - b.mean) < 4.5 * np.sqrt((va + vb) / n))
    assert np.all(np.abs(va - vb) < 4.5 * np.sqrt((a.M4 / n - va ** 2 + b.M4 / n - vb ** 2) / n))


def test_growth_needs_the_weighted_image():
    m = growing()
    assert "a volume that changes" in refuse(m, (3.0,), tables=6, sums=False) and refuse(m, (3.0,), tables=6) is None
