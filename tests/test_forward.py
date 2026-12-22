"""Fixed-design forward simulation and nonlinear least-squares recovery."""
import numpy as np
import pytest

from ssafpga import Model, engines as E
from ssafpga.forward import ForwardModel


@pytest.fixture
def decay(tmp_path):
    path = tmp_path / "decay.net"
    path.write_text("""begin parameters
1 k 0.25
2 N 20
3 half k/2
4 unused 42
end parameters
begin species
1 A N
2 B 0
end species
begin reactions
1 1 2 2*half
end reactions
begin groups
1 total 1,2
2 contrast 1,-2*2
end groups
""")
    return path


def test_isolated_derived_rates_and_group_order(decay):
    m = Model.load(decay)
    sim = ForwardModel(m, ["k"], [0, .5, 1.123456789], ["B", "A", "contrast", "total"], n=32)
    m.network.params["k"] = 2.
    decay.write_text("")
    p = sim.model_at([.7])
    assert p.network.params["half"] == .35
    assert p.network.reactions[0].c == p.ir.reactions[0].prop.c == .7
    assert m.network.reactions[0].c == m.ir.reactions[0].prop.c == .25
    np.testing.assert_array_equal(sim.x0, [.25])
    pred = sim([.7])
    np.testing.assert_allclose(pred[0], [0, 20, 20, 20])
    np.testing.assert_allclose(pred[:, 2], pred[:, 1] - 2 * pred[:, 0])
    np.testing.assert_allclose(pred[:, 3], 20)
    np.testing.assert_allclose(sim([0])[:, 1], 20)
    np.testing.assert_array_equal(pred, sim([.7]))


def test_named_and_canonical_rates(decay):
    text = decay.read_text().replace("1 1 2 2*half", "1 1,1 2 half\n2 2 1 k\n3 1 0 0.1")
    decay.write_text(text)
    sim = ForwardModel(decay, ["k", 2], [1.], ["A"])
    np.testing.assert_array_equal(sim.x0, [.25, .1])
    net = sim.model_at([.6, .2]).network
    assert [r.c for r in net.reactions] == [.6, .6, .2]
    assert [r.k_bng for r in net.reactions] == [.3, .6, .2]
    sim = ForwardModel(decay, [0], [1.], ["A"])
    net = sim.model_at([.8]).network
    assert net.reactions[0].k_bng == .4
    assert net.reactions[1].c == .25


@pytest.mark.parametrize("parameters", [["N"], [1], [-1], ["k", 0], ["k", "half"], ["missing"],
                                       ["unused"], ["k", "k"], []])
def test_invalid_parameter_choices(decay, parameters):
    with pytest.raises(ValueError):
        ForwardModel(decay, parameters, [1.], ["A"])


def test_invalid_design_and_data(decay):
    with pytest.raises(ValueError, match="times"):
        ForwardModel(decay, ["k"], [2., 1.], ["A"])
    with pytest.raises(ValueError, match="unknown"):
        ForwardModel(decay, ["k"], [1.], ["Z"])
    with pytest.raises(ValueError, match="mass-action"):
        ForwardModel(Model.load(decay).with_growth(.1), [0], [1.], ["A"])
    sim = ForwardModel(decay, ["k"], [1., 2.], ["A"], n=8)
    for bad in [[np.inf], [np.nan], [-1], [1, 2]]:
        with pytest.raises(ValueError, match="rate"):
            sim(bad)
    with pytest.raises(ValueError, match="observed"):
        sim.fit([1.])
    with pytest.raises(ValueError, match="sigma"):
        sim.fit([1., 2.], sigma=0.)
    with pytest.raises(ValueError, match="bounds"):
        sim.fit([1., 2.], bounds=(1., 2.))


def test_reference_weighted_residuals(decay):
    sim = ForwardModel(decay, [0], [0., 1.], ["A", "B"], n=8, seed=42, engine="ir_ref")
    y = sim([.5]) - [[1., 2.], [3., 4.]]
    np.testing.assert_array_equal(sim.residuals([.5], y, [1., 2.]), [1., 1., 3., 2.])


@pytest.mark.skipif(not (E.STUDY / E.RssaCpu.exe).exists(), reason="build study/hybrid.exe")
def test_decay_rate_recovery_and_new_seed(decay):
    times = np.array([0., .25, .5, 1., 2.])
    observed = 20 * np.exp(-.7 * times)
    sim = ForwardModel(decay, ["k"], times, ["A"], n=1024, seed=11, engine="rssa_cpu")
    result = sim.fit(observed, sigma=.2, bounds=(.05, 1.5))
    assert result.success and abs(result.x[0] - .7) < .03
    assert result.fun == pytest.approx(np.sum(sim.residuals(result.x, observed, .2)**2))
    check = ForwardModel(decay, ["k"], times, ["A"], n=2048, seed=27, engine="rssa_cpu")
    np.testing.assert_allclose(check(result.x)[:, 0], observed, atol=.3)
