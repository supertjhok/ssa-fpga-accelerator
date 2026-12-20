"""Regression cases from the W6 review. No hardware required."""
import json

import numpy as np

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
