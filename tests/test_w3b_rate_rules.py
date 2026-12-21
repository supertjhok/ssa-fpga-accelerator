"""Continuous state, stochastic feedback and SBML import for W3b."""
import json
import math
import os
from pathlib import Path

import numpy as np
import pytest

from ssafpga import Model, config
from ssafpga.ir_engine import simulate, why_not
from compiler.tests.test_ir import sbml
import ir as I


def test_coupled_rates_and_units(tmp_path):
    # dS/dt = k in concentration units, dk/dt = -k, O observes the amount.
    path = sbml(tmp_path, [("c", 3, True)], [("S", "c", 0.125, False), ("O", "c", 0, True)],
                [("k", 0.5, False)], [], [("rate", "S", "k"), ("rate", "k", "-k"),
                                          ("assignment", "O", "S * c")])
    model = Model.load(path)
    m = model.ir
    assert m.features == {"rate_rule", "observables"} and why_not(m) is None
    assert model.x0 == {"S": 0.125} and not m.plain
    d = json.loads(m.dumps())
    assert d["version"] == 3 and I.ModelIR.from_json(d) == m
    with pytest.raises(ValueError, match="IR version"):
        I.ModelIR.from_json({**d, "version": 2})
    with pytest.raises(ValueError, match="rate rule"):
        I.to_text(m, [1.0])
    with pytest.raises(ValueError, match="rate rule"):
        model.on_lattice([2], {})
    times = np.array([0.0, 0.125, 0.5, 2.0])
    samples, events = simulate(d, times, 1, 10)
    assert events == 0
    expected = 0.125 + 1.5 * (1 - np.exp(-times))
    np.testing.assert_allclose(samples.reshape(-1, 2), np.column_stack([expected, expected]), rtol=1e-9)


def test_feedback_and_first_firing(tmp_path):
    # S' = X. With X initially 1, the first firing time is sqrt(2 Exp(1)).
    # The jump extinguishes X and hence also freezes the ODE at that time.
    path = sbml(tmp_path, [("c", 1, True)], [("S", "c", 0, True), ("X", "c", 1, True)],
                [], [("stop", {"X": 1}, {}, "X * S", False)], [("rate", "S", "X")])
    m = Model.load(path).ir
    assert isinstance(m.reactions[0].prop, I.Program)
    times = np.array([0.0, 0.25, 0.7, 1.3, 2.0])
    tau = np.array([math.sqrt(2 * np.random.default_rng([31, i]).exponential()) for i in range(16)])
    assert 0 < sum(tau < times[-1]) < len(tau)
    samples, events = simulate(m.to_json(), times, len(tau), 31)
    assert events == sum(tau < times[-1])
    np.testing.assert_allclose(samples[:, ::2], np.minimum(tau[:, None], times), atol=1e-10)
    np.testing.assert_array_equal(samples[:, 1::2], tau[:, None] > times)
    tail, _ = simulate(m.to_json(), [times[-1]], 3, 31, first=13)
    np.testing.assert_array_equal(samples[13:, -2:], tail)


def test_parameter_driven_competing_channels(tmp_path):
    # k' = k. Two birth channels with rates k and 2k have cumulative hazard 3(exp(t)-1).
    path = sbml(tmp_path, [("c", 1, True)], [("X", "c", 0, True), ("Y", "c", 0, True)],
                [("k", 1, False)], [("x", {}, {"X": 1}, "k", False), ("y", {}, {"Y": 1}, "2*k", False)],
                [("rate", "k", "k")])
    m = Model.load(path).ir
    assert m.features == {"rate_rule", "mass_action", "parameter_scales"}
    times = [0.1, 0.5, 1.0]
    samples, events = simulate(m.to_json(), times, 8, 77)
    expected = np.zeros((8, len(times), 2))
    for i in range(len(samples)):
        rng = np.random.default_rng([77, i])
        h = rng.exponential()
        while h < 3 * math.expm1(times[-1]):
            channel = int(rng.random() >= 1 / 3)
            expected[i, 3 * np.expm1(times) > h, channel] += 1
            h += rng.exponential()
    np.testing.assert_array_equal(samples, expected.reshape(samples.shape))
    assert events == expected[:, -1].sum()


def test_boundary_rate_rule_species_is_never_consumed(tmp_path):
    path = sbml(tmp_path, [("c", 1, True)], [("S", "c", 1.25, True), ("X", "c", 0, True)],
                [], [("make", {"S": 1}, {"X": 1}, "S^2", False)], [("rate", "S", "1")])
    path.write_text(path.read_text().replace('boundaryCondition="false"', 'boundaryCondition="true"', 1))
    m = Model.load(path).ir
    assert why_not(m) is None and m.reactions[0].net == {1: 1}
    assert m.propensity(0, m.x0) == 1.25**2


def test_discrete_stoichiometry_survives_continuous_modulation(tmp_path):
    path = sbml(tmp_path, [("c", 1, True)], [("S", "c", 0.5, True), ("X", "c", 3, True)],
                [], [("consume", {"X": 2}, {}, "S * X^2", False)], [("rate", "S", "-S")])
    m = Model.load(path).ir
    assert m.propensity(0, m.x0) == 0.5 * 3 * 2
    assert m.propensity(0, [0.5, 1]) == 0
    literal = Model.load(path, convention="literal").ir
    assert literal.propensity(0, m.x0) == 0.5 * 3**2


def test_parameter_assignment_is_never_frozen_as_a_clock(tmp_path):
    path = sbml(tmp_path, [("c", 1, True)], [("X", "c", 0, True)],
                [("k", 0.5, False), ("a", 0, False)], [],
                [("rate", "k", "a"), ("assignment", "a", "2 * time"), ("rate", "X", "k")])
    m = Model.load(path).ir
    assert len(m.rate_rules) == 2
    samples, _ = simulate(m.to_json(), [0, 1, 2], 1, 3)
    np.testing.assert_allclose(samples[0], [0, 0.5 + 1 / 3, 1 + 8 / 3], atol=1e-10)


def test_negative_state_and_solver_failure_are_not_silent():
    m = I.ModelIR("m", ["S"], [0.1], [], rate_rules=[I.RateRule("species", "0", [["c", -1]])])
    with pytest.raises(ValueError, match="negative continuous species"):
        simulate(m.to_json(), [1.0], 1, 1)
    m.reactions.append(I.Reaction("invalid", {}, I.MassAction(-1, {})))
    with pytest.raises(ValueError, match="invalid stochastic propensity"):
        simulate(m.to_json(), [1.0], 1, 1)


@pytest.mark.parametrize("conflict,reason", [
    ("event", "fixed volumes"), ("division", "fixed volumes"), ("jump", "changes"),
    ("piecewise", "smooth"), ("duplicate", "duplicate"), ("invalid_target", "unknown"),
    ("reactant", "integer reactant"),
])
def test_reject_unsafe_combinations(conflict, reason):
    rule = I.RateRule("species", "0", [["c", 1]])
    m = I.ModelIR("m", ["S"], [0.2], [], compartments=[I.Compartment("c", 1)], rate_rules=[rule])
    if conflict == "event":
        m.events.append(I.Event("e", {"time": 1}, []))
    elif conflict == "division":
        m.compartments[0].division = I.Division(2, 1)
    elif conflict == "jump":
        m.reactions.append(I.Reaction("r", {0: 1}, I.MassAction(1, {})))
    elif conflict == "piecewise":
        rule.code = [["t"], ["floor"]]
    elif conflict == "duplicate":
        m.rate_rules.append(rule)
    elif conflict == "invalid_target":
        rule.id = "5"
    elif conflict == "reactant":
        m.reactions.append(I.Reaction("r", {}, I.MassAction(1, {0: 2})))
    assert reason in why_not(m)
    with pytest.raises(ValueError, match=reason):
        simulate(m.to_json(), [1.0], 1, 1)


@pytest.mark.parametrize("case", ["00031", "00032"])
def test_sbml_semantic_species_rules(case):
    """Analytic SBML Test Suite cases. The external data are not redistributed."""
    default = config.ROOT / "paper" / "external" / "sbml-test-suite" / "cases" / "semantic"
    folder = Path(os.getenv("SSA_SBML_SEMANTIC", default)) / case
    if not folder.is_dir():
        pytest.skip("set SSA_SBML_SEMANTIC to the SBML Test Suite cases/semantic directory")
    m = Model.load(folder / f"{case}-sbml-l3v2.xml", substance_units="mole").ir
    ref = np.genfromtxt(folder / f"{case}-results.csv", delimiter=",", names=True)
    samples, events = simulate(m.to_json(), ref["time"], 1, 31)
    assert events == 0 and m.features == {"rate_rule"}
    expected = np.column_stack([ref[s] for s in m.species])
    np.testing.assert_allclose(samples.reshape(expected.shape) / m.substance_factor, expected,
                               rtol=1e-8, atol=1e-12)
    from ssafpga import engines as E
    for binary, engine in ((E.STUDY / "hybrid.exe", E.OdeCpu()), (E.GPU_ODE_EXE, E.OdeGpu())):
        if not binary.exists():
            continue
        p = E.Problem(Model(None, folder / f"{case}-sbml-l3v2.xml", m), ref["time"][-1], times=tuple(ref["time"]))
        c = engine.run(p, 1, 31, threads=1)
        assert c.work == 0
        np.testing.assert_allclose(c.mom.mean.reshape(expected.shape) / m.substance_factor, expected,
                                   rtol=1e-8, atol=1e-12)
