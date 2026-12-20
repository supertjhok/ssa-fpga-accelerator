"""Regression cases from the W6 review. No hardware required."""
import json

import numpy as np
import pytest

from ssafpga import supervise as S
from ssafpga.moments import Moments


def test_plan_reserves_physical_devices(monkeypatch):
    monkeypatch.setattr(S, "_learned", lambda key: {})
    rates = {x: S.Rate(x, d, t, .6 if d == "gpu" else .01, None, "test")
             for x, d, t in [("dm_gpu", "gpu", 1000), ("split_gpu", "gpu", 2500),
                             ("rssa_cpu", "cpu", 500), ("board_vx", "board", 2400)]}
    plans = S.plan(dict(key="audit", N=192), rates, S.Preferences(accuracy=.1, weight=0, order=2), 100000)
    for plan in plans:
        assert len({rates[k].device for k in plan.engines}) == len(plan.engines)
    for name in ("split_gpu", "board_vx"):
        assert any(set(p.engines) == {name, "rssa_cpu"} for p in plans)
    assert any(p.engines == ["split_gpu"] and p.check == "dm_gpu" for p in plans)


def test_grid_and_observables_enter_check_size(monkeypatch):
    monkeypatch.setattr(S, "_learned", lambda key: {})
    pref = S.Preferences(accuracy=.1, order=2)
    rates = {k: S.Rate(k, "cpu", t, .01, None, "test") for k, t in (("rssa_cpu", 500), ("split_cpu", 2000))}
    prof = dict(key="audit", N=63, values=64, grid=3)
    p = next(p for p in S.plan(prof, rates, pref, 100000) if p.approx)
    assert p.n_check == S._n_check(pref, 100000, 192) > S._n_check(pref, 100000, 189)
    assert S._n_check(pref, 100000, 192, approx_n=50000) > p.n_check
    pref.check_stages = 2
    staged = next(p for p in S.plan(prof, rates, pref, 100000) if p.approx)
    assert staged.n_check > p.n_check
    assert staged.check_time_s == pytest.approx(sum(S._schedule([rates["rssa_cpu"]], n)[0]
                                                   for n in ((staged.n_check + 1) // 2, staged.n_check // 2)))
    assert 0 < staged.check_energy_j < staged.energy_j


def test_equivalence_budget_models_all_requested_comparisons():
    from scipy.stats import norm
    p = S.Preferences(order=2, accuracy=.2, check_power=.8)
    n = 8192
    thr = S._check_threshold(6)
    margin = norm.isf(.2 / 12)
    want = int(np.ceil(1 / ((.2 / (thr + margin)) ** 2 / 2 - 1 / n)))
    assert S._n_check(p, n, 3) == want > S._n_check(S.Preferences(order=2, accuracy=.2), n, 3)
    assert S._n_check(p, n, 3, approx_n=100) == n
    p.order = 4
    assert S._n_check(p, n, 3) == n


def test_windowed_lanes_cannot_validate_each_other(monkeypatch):
    monkeypatch.setattr(S, "_learned", lambda key: {})
    rates = {k: S.Rate(k, d, t, .01, None, "test") for k, d, t in
             [("rssa_cpu", "cpu", 50), ("lane_c", "cpu", 500), ("board", "board", 5000)]}
    prof = dict(key="audit", windowed=["lane_c", "board"])
    plans = S.plan(prof, rates, S.Preferences(accuracy=.1), 100000)
    assert any(p.approx == "board" for p in plans)
    assert all(p.check == "rssa_cpu" or "rssa_cpu" in p.engines for p in plans)
    assert [p.engines for p in S.plan(prof, rates, S.Preferences(), 100000)] == [["rssa_cpu"]]


def batches(x):
    return [Moments.from_samples(part) for part in np.array_split(x, 32)]


def check(a, x, order=2, times=()):
    result = S._bias_check(batches(a), batches(x), S.Preferences(accuracy=.1, order=order), "test", times)
    json.dumps(result, allow_nan=False)
    return result


def test_collapsed_distribution_fails_even_at_matching_mean():
    x = np.random.default_rng(1220).poisson(10, 16384)
    for k in (10, 50):
        b = check(np.full_like(x, k), x)
        assert not b["pass"] and b["status"] == "fail"
        assert "var" in b["failed"] and "var" not in b["verified"]
        assert b["tested_species"] == 1


def test_constants_and_sparse_outputs_cannot_pass_vacuously():
    x = np.ones(16384)
    assert check(x + 1, x)["failed"] == ["mean"]
    same = check(x, x)
    assert not same["pass"] and same["verified"] == []
    a = x.copy()
    a[0] += 1
    assert check(a, x)["status"] == "unresolved"


def test_three_way_decision_per_grid_value():
    rng = np.random.default_rng(23)
    x = rng.normal(size=(65536, 3))
    a = rng.normal(size=x.shape) + [0., .1, .4]
    b = check(a, x, 1, (1., 2., 3.))
    assert b["decisions"]["mean"] == ["pass", "unresolved", "fail"]
    assert check(a[:, 0], x[:, 0], 1)["verified"] == ["mean"]
    mid = check(a[:, 1], x[:, 1], 1)
    assert mid["status"] == "unresolved" and not mid["pass"]


def test_missing_uncertainty_is_unresolved():
    x = np.random.default_rng(7).normal(size=8192)
    sample = [Moments.from_samples(x)]
    b = S._bias_check(sample, sample, S.Preferences(accuracy=.1), "test")
    assert not b["pass"] and "skew" in b["unresolved"]
    json.dumps(b, allow_nan=False)


def test_requested_values_predeclared_before_pilots():
    from types import SimpleNamespace
    p = SimpleNamespace(values=["a", "b", "obs"], times=(.5, 1.))
    for invalid in ((), ("a", "a"), ("unknown",), "obs"):
        with pytest.raises(ValueError):
            S._outputs(p, S.Preferences(outputs=invalid))
    names, idx = S._outputs(p, S.Preferences(outputs=("obs", "a")))
    assert (names, idx) == (["obs", "a"], [2, 0, 5, 3])


@pytest.mark.parametrize("gap, status, fallback", [(0., "pass", False), (2., "fail", True), (.3, "unresolved", False)])
def test_two_stage_validation_and_projection(monkeypatch, gap, status, fallback):
    from types import SimpleNamespace
    from ssafpga import engines as E
    # Independent dispatch calls return batches with known means and nonzero uncertainty.
    p = SimpleNamespace(values=["x", "y"], times=(.5, 1.), name="test", M=1, N=2, features=set(), ir=None)
    rates = {x: S.Rate(x, "cpu", t, .01, None, "test") for x, t in [("rssa_cpu", 500), ("split_cpu", 2000)]}
    prof = dict(key="audit", values=1, grid=2, eligible=rates, excluded={}, features=[])
    monkeypatch.setattr(E, "Problem", lambda *a: p)
    monkeypatch.setattr(E, "ALL", [E.RssaCpu, E.SplitCpu])
    monkeypatch.setattr(S, "analyze", lambda *a: (prof, rates, {}))
    monkeypatch.setattr(S, "_learned", lambda k: {})
    monkeypatch.setattr(S, "_log", lambda *a: None)
    monkeypatch.setattr(S, "_Meter", lambda: SimpleNamespace(start=lambda: None, stop=lambda: {}))
    for eng in E.ALL:
        monkeypatch.setattr(eng, "prepare", lambda *a: None)
    calls = []

    def execute(p, plan, rates, engines, prefs, seed, streams, n, names):
        calls.append(n)
        x = np.random.default_rng(len(calls)).normal(size=(n, 4))
        x -= x.mean(axis=0)
        x += [20., 1., 30., 2.]
        if names == ["split_cpu"]:
            x[:, 1] += gap
            x[:, 0] += 1000  # excluded coordinate must not influence the decision
        return [E.Chunk(names[0], n, seed, None, batches(x), n, .01)]

    monkeypatch.setattr(S, "_execute", execute)
    pref = S.Preferences(n=4000, order=1, accuracy=.3, check_stages=2, outputs=("y",),
                         fallback_exact=fallback, fallback_max=10)
    r = S.run(None, 1., pref, verbose=False, force="split_cpu, then check on rssa_cpu")
    b = r.bias_check
    assert b["status"] == status and b["alpha_per_look"] == .005
    assert b["looks"][0]["threshold_z"] == pytest.approx(S._check_threshold(4))
    assert r.n == 4000 and r.species == ["y"] and r.at()["stats"]["mean"] == pytest.approx([2.])
    assert r.at(.5)["stats"]["mean"] == pytest.approx([1. if fallback else 1. + gap])
    assert b["budget"] == 1000 and b["added_exact_n"] == (1000 if status == "unresolved" else 500)
    assert calls == [4000, 500] + ([3500] if fallback else [500] if status == "unresolved" else [])
    assert set(r.provenance["engines"]) == ({"rssa_cpu"} if fallback else {"split_cpu"})
    assert "reference cost" in r.report()
