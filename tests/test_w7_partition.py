"""Advisory MFK partitioning and the cost of cross-block messages."""
from types import SimpleNamespace

import numpy as np
import pytest

from study import w7_partition as P
from study.mfk import MFK
from bngnet import Network, Reaction


def rx(lhs, rhs):
    return Reaction(lhs, rhs, 1, 1, "1")


def model(*channels):
    return SimpleNamespace(network=Network("demo", list("abcd"), [9, 5, 6, 2], list(channels), {}))


def test_jacobian_matches_full():
    m = model(rx({}, {1: 1}), rx({0: 1}, {}), rx({1: 1, 0: 1}, {2: 1}),
              rx({2: 2}, {3: 1}), rx({2: 1, 3: 1}, {2: 1}))
    mfk = MFK(m)
    mu = np.array([6.7, 2.4, .3, 0.])
    np.testing.assert_allclose(mfk.jac_diag(mu), mfk.jac(mu).diagonal())
    activity = mfk.prop(mu, np.ones(4))
    diagonal = mfk.noise(activity, True)
    assert mfk.oi is None
    np.testing.assert_allclose(diagonal, mfk.noise(activity, False).diagonal())
    assert np.isfinite(mfk.rhs("diag")(0, np.r_[mu, np.ones(4)])).all()


def test_multicast_cost():
    # Two consumers in the same remote block need just one notification.
    readers = [[0, 1, 2, 3], []]
    counts = P.traffic([0, 1, 1, 2], readers, [(0, 0, 4), (2, 0, 3), (0, 1, 5)])
    assert counts == dict(messages=14, remote_updates=18, updates=28)


def test_partition_preserves_capacity_and_locality():
    m = model(rx({}, {0: 1}), rx({}, {1: 1}), rx({0: 1}, {}), rx({1: 1}, {}))
    report, layouts = P.plan(m, .1, 2)
    assert report["pilot"]["mode"] == "diag"
    costs = report["predicted_cost"]["repairs"]
    assert costs[report["chosen"]] == 0 < costs["input"]
    assert layouts == P.plan(m, .1, 2)[1]
    for layout in layouts.values():
        assert sorted(layout) == [0, 0, 1, 1]
    report, layouts = P.plan(m, .1, 4, "populations", species_limit=1)
    assert report["max_species"] == 1 and report["blocks"] == 2
    assert report["chosen"] == report["choices"]["populations"]
    assert "first_fit" in layouts
    for layout in layouts.values():
        assert len(layout) == 4 and set(layout) == set(range(max(layout)+1))
        assert set(layout[::2]).isdisjoint(layout[1::2])
    with pytest.raises(ValueError, match="4096"):
        P.plan(m, .1, 0)


def test_high_order_fallback_and_catalyst_footprint():
    m = model(rx({0: 2, 1: 1}, {1: 1}), rx({0: 1}, {}))
    report, layouts = P.plan(m, .1, 2)
    assert report["pilot"]["mode"] == "topology"
    assert report["chosen"] == "input" and report["max_species"] == 2
    assert set(layouts) == {"input", "topology", "topology_density"}
    with pytest.raises(ValueError, match="species limit"):
        P.plan(m, .1, 2, species_limit=1)


@pytest.mark.parametrize("extended", [False, True])
def test_layout_prefix_is_independent_of_address_width(extended):
    m = model(rx({0: 1}, {1: 1}), rx({1: 1}, {0: 1}))
    report, layouts = P.plan(m, 1e5, 1, extended_ddr=extended)
    p = report["pilot"]["prefix"]
    assert p["stop"] == "steps" and p["steps"] == p["limit"] == 64
    assert 0 < p["through"] < p["horizon"] == 1e5
    assert 0 < p["evaluations"] <= p["evaluation_limit"] == 512
    # The total propensity stays 14, including beyond the short prefix.
    assert report["pilot"]["expected_events"] == pytest.approx(14e5)
    assert sorted(layouts[report["chosen"]]) == [0, 1]


def test_layout_finishes_short_horizon():
    m = model(rx({0: 1}, {}))
    report, _ = P.plan(m, .01, 1)
    p = report["pilot"]["prefix"]
    assert p["stop"] == "horizon" and p["through"] == .01
    assert p["steps"] < p["limit"]


@pytest.mark.parametrize("limit, mode", [(3, "topology"), (11, "diag")])
def test_layout_bounds_incomplete_steps(monkeypatch, limit, mode):
    m = model(rx({0: 1}, {}))
    monkeypatch.setattr(P, "PILOT_EVALUATIONS", limit)
    report, _ = P.plan(m, 100., 1)
    pilot = report["pilot"]
    p = pilot["prefix"]
    assert p["evaluations"] == limit and p["stop"] == "evaluations"
    assert pilot["mode"] == mode
    if mode == "diag":
        assert p["steps"] == 1 and 0 < p["through"] < 100.
        assert np.isfinite(pilot["expected_events"])
    else:
        assert p["steps"] == p["through"] == 0
        assert "no accepted" in pilot["reason"]
