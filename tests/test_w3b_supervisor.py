"""W3b must reach the ODE worker with full-precision state and honest provenance."""
import math

import numpy as np
import pytest

from ssafpga import Model, engines as E, supervise as S
from ssafpga.ir_engine import ODE_RTOL, ODE_ATOL
from compiler.tests.test_ir import sbml
import ir as I


compiled = pytest.mark.skipif(not (E.STUDY / "hybrid.exe").exists(), reason="build study/hybrid.exe")


def test_rate_rule_routing_and_provenance(tmp_path, monkeypatch):
    path = sbml(tmp_path, [("c", 1, True)], [("S", "c", 0.25, True)], [], [],
                [("rate", "S", "-S")])
    m = Model.load(path)
    p = E.Problem(m, 1., times=(0., .5, 1.))
    assert [cls.name for cls in E.ALL if cls().capable(p) is None] == ["ode_cpu", "ode_gpu", "ir_ref"]
    monkeypatch.setattr(S, "LOG", tmp_path / "pilot.jsonl")
    # Even an exhausted pilot must leave a usable numerical reference.
    prefs = S.Preferences(n=8, threads=1, pilot_s=.01, devices=("cpu",))
    with pytest.raises(RuntimeError, match="numerical integration"):
        S.run(m, p.T, prefs, times=p.times, verbose=False)
    prefs.accuracy = .05
    result = S.run(m, p.T, prefs, times=p.times, verbose=False)
    assert result.plan.engines == ["ir_ref"] and result.n == 8
    assert result.bias_check is None and result.plan.bias == {}
    prov = result.provenance["engines"]["ir_ref"]
    assert not prov["exact"] and "DOP853" in prov["method"]
    assert (prov["rtol"], prov["atol"]) == (ODE_RTOL, ODE_ATOL)
    np.testing.assert_allclose(result.stats["mean"], [.25 * math.exp(-t) for t in p.times], rtol=1e-9)


@compiled
def test_compiled_solver_and_reference_agree(tmp_path, monkeypatch):
    # The decay time is short enough to require step rejection. The second
    # state and the observable also exercise parameter feedback and dense output.
    path = sbml(tmp_path, [("c", 1, True)], [("S", "c", .125, True), ("O", "c", 0, True)],
                [("k", 1., False)], [], [("rate", "k", "-100*k"), ("rate", "S", "k"),
                                         ("assignment", "O", "S + k")])
    m = Model.load(path)
    times = (0., .0005, .007, .007, .015, .123456789, 1.123456789)
    monkeypatch.setattr(S, "LOG", tmp_path / "runs.jsonl")
    prefs = S.Preferences(n=16, accuracy=.05, threads=2, devices=("cpu",), pilot_s=.4)
    res = S.run(m, times[-1], prefs, times=times, verbose=False)
    assert res.plan.engines == ["ode_cpu"] and res.n == 16 and res.plan.bias == {}
    assert res.bias_check is None
    prov = res.provenance["engines"]["ode_cpu"]
    assert not prov["exact"] and "Dormand-Prince" in prov["method"]
    assert (prov["rtol"], prov["atol"]) == (ODE_RTOL, ODE_ATOL)
    assert np.all(res.stats["var"] == 0.)
    ref = S.run(m, times[-1], prefs, times=times, force="ir_ref", verbose=False)
    k = np.exp(-100 * np.asarray(times))
    amount = .125 + (1-k) / 100
    np.testing.assert_allclose(res.stats["mean"], np.column_stack([amount, amount + k]).ravel(), atol=1e-9)
    np.testing.assert_allclose(res.stats["mean"], ref.stats["mean"], atol=1e-9)


@compiled
def test_feedback_distribution_and_grid_invariance(tmp_path):
    # Survival of X follows exp(-t^2/2). The amount S freezes exactly at the
    # firing time, so E[S(t)] is the integral of that survival function.
    path = sbml(tmp_path, [("c", 1, True)], [("S", "c", 0, True), ("X", "c", 1, True)],
                [], [("stop", {"X": 1}, {}, "X*S", False)], [("rate", "S", "X")])
    m, ts, n = Model.load(path), np.array([0., .25, .7, 1.2, 2.]), 12000
    engine = E.OdeCpu()
    c = engine.run(E.Problem(m, ts[-1], times=tuple(ts)), n, 41, threads=3)
    tail = engine.run(E.Problem(m, ts[-1]), n, 41, threads=1)
    assert c.work == tail.work == c.info["ode_events"]
    np.testing.assert_allclose(c.mom.mean[-2:], tail.mom.mean, atol=1e-12, rtol=0)
    live = np.exp(-ts**2 / 2)
    s = np.array([math.sqrt(math.pi / 2) * math.erf(t / math.sqrt(2)) for t in ts])
    expected = np.column_stack([s, live]).ravel()
    var = np.column_stack([2 * (1-live) - s**2, live*(1-live)]).ravel()
    assert np.all(np.abs(c.mom.mean - expected) <= 5*np.sqrt(var/n) + 1e-12)
    np.testing.assert_allclose(c.mom.var, var, atol=.012)


@compiled
def test_parameter_driven_birth_moments(tmp_path):
    path = sbml(tmp_path, [("c", 1, True)], [("X", "c", 0, True), ("Y", "c", 0, True)],
                [("k", 1, False)], [("x", {}, {"X": 1}, "k", False), ("y", {}, {"Y": 1}, "2*k", False)],
                [("rate", "k", "k")])
    ts, n = (.1, .5, 1.), 16000
    p = E.Problem(Model.load(path), ts[-1], times=ts)
    c = E.OdeCpu().run(p, n, 77, threads=4)
    expected = np.outer(np.expm1(ts), [1, 2]).ravel()
    assert np.all(np.abs(c.mom.mean - expected) < 5*np.sqrt(expected/n))
    assert np.all(np.abs(c.mom.var - expected) < 5*np.sqrt((expected + 2*expected**2)/n))
    assert round(c.mom.mean[-2:].sum() * n) == c.work


def test_old_binary_excluded(tmp_path, monkeypatch):
    monkeypatch.setattr(E, "STUDY", tmp_path)
    m = I.ModelIR("decay", ["S"], [.1], [], rate_rules=[I.RateRule("species", "0", [["n", 0], ["neg"]])])
    p = E.Problem(Model(None, tmp_path / "decay.xml", m), 1.)
    assert "rebuild" in E.OdeCpu().eligible(p)
    assert E.IrRef().capable(p) is None
    monkeypatch.setattr(E, "GPU_ODE_EXE", tmp_path / "ssa_ode.exe")
    assert "rebuild" in E.OdeGpu().eligible(p)


def test_cuda_limits_and_plans(tmp_path, monkeypatch):
    from study.w3b_check import feedback
    p, _, _ = feedback()
    assert E.OdeGpu().capable(p) is None
    p.ir.compartments.extend(I.Compartment(f"c{i}", 1.) for i in range(8))
    assert "8 compartments" in E.OdeGpu().capable(p)
    p.ir.compartments = p.ir.compartments[:1]
    p.ir.rate_rules[0].code = [["c", 1]]*65 + [["+"]]*64
    assert "64 entries" in E.OdeGpu().capable(p)
    monkeypatch.setattr(S, "LOG", tmp_path / "plans.jsonl")
    rates = {name: S.Rate(name, device, 1e5, .1, None, "pilot")
             for name, device in (("ode_cpu", "cpu"), ("ode_gpu", "gpu"), ("ir_ref", "cpu"))}
    prof = dict(key="test", features=["rate_rule"])
    plans = S.plan(prof, rates, S.Preferences(accuracy=.05), 1000000)
    assert any(q.engines == ["ode_cpu", "ode_gpu"] for q in plans)
    assert all(q.bias == {} and q.check is None and not q.n_check and
               len(q.engines) == len({rates[e].device for e in q.engines}) for q in plans)
    assert not S.plan(prof, rates, S.Preferences(accuracy=0.), 1000000)


@pytest.mark.skipif(not E.GPU_ODE_EXE.exists(), reason="build stage0/cuda/ssa_ode.exe")
def test_cuda_supervisor(tmp_path, monkeypatch):
    from study.w3b_check import feedback
    p, mean, var = feedback()
    monkeypatch.setattr(S, "LOG", tmp_path / "cuda.jsonl")
    prefs = S.Preferences(n=32768, accuracy=.05, devices=("gpu",), pilot_s=.4)
    res = S.run(p.model, p.T, prefs, seed=55, times=p.times, verbose=False)
    assert res.plan.engines == ["ode_gpu"] and res.bias_check is None and res.n == prefs.n
    prov = res.provenance["engines"]["ode_gpu"]
    assert not prov["exact"] and prov["gpu"] and (prov["rtol"], prov["atol"]) == (ODE_RTOL, ODE_ATOL)
    assert np.all(np.abs(res.stats["mean"] - mean) <= 5*np.sqrt(var/res.n) + 1e-12)


@pytest.mark.skipif(not E.GPU_ODE_EXE.exists(), reason="build stage0/cuda/ssa_ode.exe")
def test_cuda_multiple_rules_and_batch_invariance(tmp_path, monkeypatch):
    path = sbml(tmp_path, [("c", 1, True)],
                [("S", "c", 0, True), ("X", "c", 1, True), ("Y", "c", 0, True)],
                [("k", 1., False)],
                [("stop", {"X": 1}, {}, "X*S", False), ("birth", {}, {"Y": 1}, "2*k", False)],
                [("rate", "S", "X"), ("rate", "k", "-k")])
    ts, n = np.array([0., .1, .5, 1., 1.5, 2.]), 32768
    p = E.Problem(Model.load(path), ts[-1], times=tuple(ts))
    gpu = E.OdeGpu()
    args = gpu._args
    def run_batch(batch):
        monkeypatch.setattr(gpu, "_args", lambda *a: [*args(*a), str(batch)])
        return gpu.run(p, n, 55)

    a, b = run_batch(n), run_batch(3001)
    assert a.work == b.work and a.info["ode_steps"] == b.info["ode_steps"]
    assert len(a.parts) == len(b.parts) > 1
    for left, right in zip(a.parts, b.parts):
        for field in ("n", "mean", "M2", "M3", "M4"):
            np.testing.assert_array_equal(getattr(left, field), getattr(right, field))
    live = np.exp(-.5*ts**2)
    s = np.array([math.sqrt(math.pi/2) * math.erf(t/math.sqrt(2)) for t in ts])
    y = -2*np.expm1(-ts)
    expected = np.column_stack([s, live, y]).ravel()
    var = np.column_stack([2*(1-live) - s*s, live*(1-live), y]).ravel()
    assert np.all(np.abs(a.mom.mean - expected) <= 5*np.sqrt(var/n) + 1e-12)
    assert round(n*(1-a.mom.mean[-2] + a.mom.mean[-1])) == a.work


def test_cuda_pilot_failure_leaves_cpu_reference(tmp_path, monkeypatch):
    from study.w3b_check import feedback
    p, _, _ = feedback()
    gpu = E.OdeGpu()
    monkeypatch.setattr(S, "LOG", tmp_path / "fallback.jsonl")
    monkeypatch.setattr(gpu, "eligible", lambda p: None)

    def fail(*args, **kwargs):
        raise RuntimeError("device unavailable")

    monkeypatch.setattr(gpu, "run", fail)
    prefs = S.Preferences(n=8, accuracy=.05, pilot_s=.03, threads=1)
    prof, rates, _ = S.analyze(p, prefs, [gpu, E.IrRef()])
    assert "device unavailable" in prof["excluded"]["ode_gpu"]
    assert set(prof["eligible"]) == set(rates) == {"ir_ref"}
