"""Numerical and stream checks for the conditional MFK / SSA CPU solver."""
import math
import subprocess

import numpy as np
import pytest

from ssafpga import Model, mfk_hybrid as H
from ssafpga.engines import Problem
from ssafpga.ir_engine import simulate
from ssafpga.moments import Moments

import bngnet


def problem(x0, channels, times=(1.,)):
    names = list("ABC"[:len(x0)])
    rs = [bngnet.Reaction(r, s, k, k, str(k)) for r, s, k in channels]
    nw = bngnet.Network("test", names, x0, rs, {})
    return Problem(Model(nw, None), times[-1], times=times)


def test_conditional_flow_conserves_covariance_and_factorial_moments():
    # A -> B, one molecule ends in exactly one species.
    g = np.zeros((4, 4))
    g[:2, 0] = [-1., 1.]
    P, b = H._flow(g, math.log(2))
    mu, cov = H._moments(P, b, np.array([100., 0.]))
    np.testing.assert_allclose(mu, [50., 50.])
    np.testing.assert_allclose(cov, [[25., -25.], [-25., 25.]])
    p = problem([100, 0], [({0: 1, 1: 1}, {}, 1.), ({0: 2}, {}, 1.)])
    np.testing.assert_allclose(H.MFK(p.model).prop(mu, cov), [2475., 1237.5])


def test_birth_death_from_nonzero_grid_against_exact_moments():
    times = (0., .5, .5, 1.)
    p = problem([250], [({}, {0: 1}, 200.), ({0: 1}, {}, 1.)], times)
    n = 2048
    parts, work, info = H.run(p, n, 37)
    assert work == info["mfk_steps"] == 2 * n
    assert info["max_fast_channels"] == 2
    assert info["ssa_events"] == info["mixed_steps"] == 0
    m = Moments.merge_all(parts)
    survival = np.exp(-np.array(times))
    mu = 250 * survival + 200 * (1 - survival)
    var = 250 * survival * (1 - survival) + 200 * (1 - survival)
    assert np.all(abs(m.mean - mu) <= 4 * np.sqrt(var / n))
    np.testing.assert_allclose(m.var, var, rtol=.12)
    assert m.mean[1] == m.mean[2] and m.M4[1] == m.M4[2]


def test_mixed_conversion_dimerization_against_independent_direct_method():
    p = problem([128, 0, 0], [({0: 1}, {1: 1}, 1.), ({0: 2}, {2: 1}, .001)], (.4, 1.))
    n = 512
    parts, work, info = H.run(p, n, 23)
    assert work == info["mfk_steps"] + info["ssa_events"]
    assert info["mixed_steps"] and info["repartitions"] and info["ssa_only_windows"]
    assert info["step_halvings"] and info["numerical_fallbacks"] == 0
    m = Moments.merge_all(parts)
    ref, _ = simulate(p.ir.to_json(), p.times, n, 49)
    se = np.sqrt((m.var + ref.var(axis=0, ddof=1)) / n)
    assert np.max(abs(m.mean - ref.mean(axis=0)) / se) < 4
    np.testing.assert_allclose(m.var, ref.var(axis=0, ddof=1), rtol=.30)
    for part in parts:
        np.testing.assert_allclose(part.mean.reshape(-1, 3) @ [1, 1, 2], 128)


def test_stream_offsets_and_lattice_invariants():
    p = problem([100, 0], [({0: 1}, {1: 1}, 1.), ({1: 1}, {0: 1}, .5)], (.1, .3))
    whole = H.run(p, 28, 18, 7)[0]
    split = H.run(p, 13, 18, 7)[0] + H.run(p, 15, 18, 20)[0]
    for a, b in zip(whole, split):
        assert a.n == b.n == 1
        np.testing.assert_array_equal(a.mean, b.mean)
        assert np.all((a.mean >= 0) & (a.mean == np.floor(a.mean)))
        np.testing.assert_array_equal(a.mean.reshape(-1, 2).sum(axis=1), [100, 100])


def test_low_counts_and_failed_flow_use_direct_method(monkeypatch):
    p = problem([12], [({0: 1}, {}, 1.)])
    _, work, info = H.run(p, 12, 19)
    assert work == info["ssa_events"] > 0 and not info["mfk_steps"]
    p = problem([100], [({0: 1}, {}, 1.)])
    monkeypatch.setattr(H, "expm", lambda g: np.full_like(g, np.nan))
    parts, _, info = H.run(p, 12, 19)
    assert info["numerical_fallbacks"] and not info["mfk_steps"]
    assert abs(Moments.merge_all(parts).mean[0] - 100 / math.e) < 6


def test_guards_and_timeout():
    p = problem([100], [({0: 1}, {}, 1.)])
    with pytest.raises(subprocess.TimeoutExpired):
        H.run(p, 1000, 5, timeout=0)
    assert H.eligible(Problem(p.model.with_growth(.1), 1.))
    assert H.eligible(problem([100], [({0: 2}, {}, 1.)]))
    assert H.eligible(problem([100], [({0: 1}, {}, -1.)]))
    with pytest.raises(ValueError, match="positive"):
        H.run(p, 0, 0)
