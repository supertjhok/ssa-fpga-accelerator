"""W3 (docs/work_plan.md): study/hybrid.c (rssa_cpu exact; hybrid_cpu) on the model IR v2 features, against
exact references (CME, closed forms). The full comparison, also against ir_ref, is study/w3_check.py."""
import sys

import numpy as np
import pytest

from ssafpga import config
from ssafpga import engines as E

sys.path.insert(0, str(config.ROOT / "study"))
import w3_check as W  # noqa: E402

need = pytest.mark.skipif(not (config.ROOT / "study" / "hybrid.exe").exists(), reason="build study/hybrid.exe")
CASES = {c[0]: c for c in W.cases() if c[3] in ("cme", "ode", "exact")}


@need
@pytest.mark.parametrize("name", sorted(CASES))
def test_rssa_against_exact(name):
    _, mdl, times, kind, arg = CASES[name]
    if kind == "cme":
        mu, var = W.cme(mdl.ir, times, arg)
    elif kind == "ode":
        mu, var = W.poisson_ode(arg, 0, times)
    else:
        mu, var = arg(times)
    mom, _, _ = W.run_engine(E.RssaCpu(), mdl, times, 6000, 31)
    z, y = W.score(mom, mu, var)
    assert z < 4.5 and y < 5.5, (z, y)


@need
def test_plain_text_unchanged():
    """Plain models at one time keep the old input format (earlier results reproduce)."""
    from ssafpga import Model
    m = Model.load(config.ROOT / "third_party" / "converted" / "tests" / "dimerisation.net")
    assert not E.RssaCpu()._text(E.Problem(m, 1.0)).startswith("ssair")
    assert E.RssaCpu()._text(E.Problem(m, 1.0, times=[0.5, 1.0])).startswith("ssair 1")


def test_interval_bounds_hold():
    import random
    import ir as I
    random.seed(2)
    code = [["c", 30.0], ["V", "c"], ["*"], ["c", 1.0], ["n", 0], ["c", 10.0], ["V", "c"], ["*"], ["/"], ["c", 2.0],
            ["^"], ["+"], ["/"], ["t"], ["cos"], ["abs"], ["*"]]
    for _ in range(300):
        a = random.randint(0, 40); b = a + random.randint(0, 8)
        tl = random.uniform(0, 10); th = tl + random.uniform(0, 2); vl = random.uniform(1, 2); vh = vl + random.uniform(0, .3)
        lo, hi = I.run_interval(code, [a], [b], tl, th, {"c": vl}, {"c": vh}, {})
        for _ in range(30):
            v = I.run(code, [random.randint(a, b)], random.uniform(tl, th), {"c": random.uniform(vl, vh)}, {})
            assert lo - 1e-9 <= v <= hi + 1e-9
