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


def _exact(name):
    _, mdl, times, kind, arg = CASES[name]
    if kind == "cme":
        mu, var = W.cme(mdl.ir, times, arg)
    elif kind == "ode":
        mu, var = W.poisson_ode(arg, 0, times)
    else:
        mu, var = arg(times)
    return mdl, times, mu, var


@need
@pytest.mark.parametrize("name", sorted(CASES))
def test_rssa_against_exact(name):
    mdl, times, mu, var = _exact(name)
    mom, _, _ = W.run_engine(E.RssaCpu(), mdl, times, 6000, 31)
    z, y = W.score(mom, mu, var)
    assert z < 4.5 and y < 5.5, (z, y)


need_gpu = pytest.mark.skipif(not E.GPU_IR_EXE.exists(), reason="build stage0/cuda/ssa_ir.exe")


@need_gpu
@pytest.mark.parametrize("name", sorted(CASES))
def test_dm_gpu_against_exact(name):
    """dm_gpu's IR path (stage0/cuda/ssa_ir.cu, W4) on every feature with an exact reference."""
    mdl, times, mu, var = _exact(name)
    e = E.DmGpu()
    p = E.Problem(mdl, times[-1], times=times)
    assert not e._old(p) and e.capable(p) is None and e.eligible(p) is None
    mom, _, _ = W.run_engine(e, mdl, times, 16384, 31)
    z, y = W.score(mom, mu, var)
    assert z < 4.5 and y < 5.5, (z, y)


@need_gpu
def test_dm_gpu_clock_trigger():
    e = E.DmGpu()
    p = E.Problem(clock_model(), 1.0, times=[0.25, 1.0])
    assert e.capable(p) is None
    mom = e.run(p, 20000, 3).mom
    assert mom.mean[0] == 0 and abs(mom.mean[1] - 5.0) < 4 * np.sqrt(5.0 / 20000), mom.mean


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


# ---- W3 second part: clocks, draws, continuous triggers, tau-leaping and jump_cpu on the IR ----
import ir as I  # noqa: E402

SUITE = config.ROOT / "paper" / "external" / "sbml-test-suite" / "cases" / "stochastic"


def test_draws_python():
    """compiler/ir.py draw: each family's mean against its closed form (truncation: [lo, hi] inclusive)."""
    rng = np.random.default_rng(5)
    want = {("normal", (1.0, 2.0)): 1.0, ("uniform", (2.0, 4.0)): 3.0, ("exponential", (0.5,)): 2.0,
            ("gamma", (2.0, 1.5)): 3.0, ("poisson", (3.5,)): 3.5, ("chisquare", (3.0,)): 3.0,
            ("rayleigh", (2.0,)): 2.0 * np.sqrt(np.pi / 2), ("bernoulli", (0.3,)): 0.3, ("laplace", (1.0, 2.0)): 1.0,
            ("lognormal", (0.5, 0.4)): np.exp(0.5 + 0.08), ("binomial", (40.0, 0.25)): 10.0,
            ("normal", (0.0, 1.0, 0.0, np.inf)): np.sqrt(2 / np.pi)}
    for (name, args), mu in want.items():
        x = np.array([I.draw(rng, name, list(args)) for _ in range(20000)])
        assert abs(x.mean() - mu) < 5 * x.std() / np.sqrt(len(x)) + 1e-12, (name, x.mean(), mu)
    x = np.array([I.draw(rng, "poisson", [1.5, 2, 18]) for _ in range(5000)])
    assert x.min() >= 2 and x.max() <= 18


def clock_model():
    """Production switches on when the clock q + t reaches 0.5 (a state trigger that reads t): X(1) ~ Poisson(5)
    exactly; a trigger seen only at the next reaction, window end or grid time gives less."""
    ev = I.Event("on", {"state": [["p", "q"], ["t"], ["+"], ["c", 0.5], [">="]]},
                 [I.Assignment("parameter", "k", [["c", 10.0]]),
                  I.Assignment("parameter", "q", [["c", -1e9]])])
    ir = I.ModelIR("clock", ["X"], [0], [I.Reaction("prod", {0: 1}, I.MassAction(1.0, {}, {"P:k": 1.0}), "c")],
                   ["c"], [I.Compartment("c", 1.0)], {"q": 0.0, "k": 0.0}, [ev])
    from ssafpga import Model
    return Model(None, config.ROOT / "clock.net", ir)


@need
@pytest.mark.parametrize("eng", ["rssa_cpu", "tauleap_cpu", "ir_ref"])
def test_continuous_trigger_on_time(eng):
    e = {x.name: x for x in (E.RssaCpu(), E.TauLeapCpu(), E.IrRef())}[eng]
    m = clock_model()
    assert "continuous_trigger" in m.ir.features
    p = E.Problem(m, 1.0, times=[0.25, 1.0])
    assert e.capable(p) is None
    n = 20000 if eng != "ir_ref" else 4000
    if hasattr(e, "prepare"):
        e.prepare(p, 8)
    mom = e.run(p, n, 3, threads=8).mom
    assert mom.mean[0] == 0
    assert abs(mom.mean[1] - 5.0) < 4 * np.sqrt(5.0 / n), mom.mean


@need
@pytest.mark.skipif(not (SUITE / "00040").exists(), reason="SBML Test Suite not in paper/external")
def test_sbml_distrib_case():
    """SBML suite case 40 (a clock and X = normal(0, 1.5) every time unit) through the importer and rssa_cpu."""
    from ssafpga import Model
    m = Model.load(SUITE / "00040" / "00040-sbml-l3v1.xml")
    assert {"continuous_trigger", "draws"} <= m.ir.features and not m.ir.unsupported
    times = [1.0, 2.0, 3.0, 4.0]
    mom = E.RssaCpu().run(E.Problem(m, 4.0, times=times), 20000, 7, threads=8).mom
    assert np.all(np.abs(mom.mean) < 4 * 1.5 / np.sqrt(20000)), mom.mean
    assert np.all(np.abs(np.sqrt(mom.var) - 1.5) < 0.05), mom.var


@need
def test_tauleap_on_the_ir():
    """tauleap_cpu (hybrid.c mode 2) on growth + division: its exact steps thin, so with small counts it is exact."""
    _, mdl, times, kind, arg = CASES["growth + division (binomial), Poisson"]
    mu, var = arg(times)
    e = E.TauLeapCpu()
    p = E.Problem(mdl, times[-1], times=times)
    assert e._exe(p) == "hybrid.exe"
    mom = e.run(p, 8000, 11, threads=8).mom
    z, y = W.score(mom, mu, var)
    assert z < 4.5 and y < 5.5, (z, y)


@pytest.mark.skipif(not E.JumpCpu.JULIA.exists(), reason="julia not installed")
def test_jump_cpu_on_the_ir():
    """jump_cpu's IR path (jump_ir.jl): the clock trigger on time, and growth + division against its closed form."""
    e = E.JumpCpu()
    p = E.Problem(clock_model(), 1.0, times=[0.25, 1.0])
    assert e._use_ir(p) and e.capable(p) is None and e.eligible(p) is None
    e.prepare(p, 8)
    mom = e.run(p, 20000, 3, threads=8).mom
    assert mom.mean[0] == 0 and abs(mom.mean[1] - 5.0) < 4 * np.sqrt(5.0 / 20000), mom.mean
    _, mdl, times, kind, arg = CASES["growth + division (binomial), Poisson"]
    mu, var = arg(times)
    mom, _, _ = W.run_engine(e, mdl, times, 8000, 11)
    z, y = W.score(mom, mu, var)
    assert z < 4.5 and y < 5.5, (z, y)


def test_julia_worker_is_restarted_once(monkeypatch, capsys):
    J, calls = E.JumpCpu, []

    def died(alive, times):
        def prepare(self, p, threads):
            calls.append(1)
            J._proc = alive
            if len(calls) <= times:
                raise RuntimeError("jump_server.jl exited (code 1)")
        return prepare
    monkeypatch.setattr(J, "_proc", None)
    monkeypatch.setattr(J, "restarts", 0)
    monkeypatch.setattr(J, "_prepare", died(None, 1))
    J().prepare(None)
    assert len(calls) == 2 and J.restarts == 1 and "starting it again" in capsys.readouterr().err
    for alive, times, n in ((None, 9, 2), (object(), 9, 1)):      # dies again; the model's own error
        calls.clear()
        monkeypatch.setattr(J, "_prepare", died(alive, times))
        with pytest.raises(RuntimeError):
            J().prepare(None)
        assert len(calls) == n
