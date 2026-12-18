"""Model IR v2 tests (docs/work_plan.md W1).

1. Constant mass-action models: the IR's channels are identical to the lane importer's (no change
   for any model that ran before), for the DSMTS files and every benchmark .net through SBML.
2. Law fidelity: for every reaction, the IR propensities (mass action with scales, or a program)
   equal the SBML law at random counts, volumes, parameter values and times.
3. Growth and division: rate rules and assignment rules on compartment size; division events on
   amount and concentration species; the volume exponents of each reaction order.
4. Events: time and state triggers, assignments converted to counts, parameter changes.
5. The SBML Test Suite's stochastic cases 1-39 (DSMTS) import with nothing unsupported.
6. with_growth on a .net model, and the JSON round trip.
"""
from __future__ import annotations

import math
import random
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "compiler"), str(ROOT / "stage0")]
import bngnet  # noqa: E402
import libsbml  # noqa: E402
from ir import MassAction, ModelIR, Program, from_network, run, with_growth  # noqa: E402
from sbml_export import export  # noqa: E402
from sbml_import import T, import_sbml  # noqa: E402
from sbml_ir import import_ir  # noqa: E402

DSMTS = ROOT / "third_party" / "RSSALib" / "test-models"
NETS = sorted((ROOT / "third_party" / "converted" / "tests").glob("*.net")) + \
    sorted((ROOT / "third_party" / "catalyst_models").glob("*.net")) + [ROOT / "stage0" / "models" / "vilar_oscillator.net"]
SUITE = ROOT / "paper" / "external" / "sbml-test-suite" / "cases" / "stochastic"
SMALL = [p for p in NETS if p.stem not in ("BCR", "fceri_gamma2", "egfr_net", "multisite2")]


def _math(f: str) -> str:
    x = libsbml.writeMathMLToString(libsbml.parseL3Formula(f))
    return x[x.index("<math"):]


def sbml(tmp_path, comps, species, params, reactions, rules=(), events=(), name="m") -> Path:
    """comps: [(id, size, constant)]; species: [(id, comp, initial, only_substance)];
    params: [(id, value, constant)]; reactions: [(id, {reac: n}, {prod: n}, law, reversible)];
    rules: [("rate"|"assignment", var, formula)]; events: [(id, trigger, [(var, formula)])]."""
    side = lambda tag, d: (f"<{tag}>" + "".join(f'<speciesReference species="{s}" stoichiometry="{n}" constant="true"/>'
                                               for s, n in d.items()) + f"</{tag}>") if d else ""
    c = "".join(f'<compartment id="{i}" size="{v}" spatialDimensions="3" constant="{str(k).lower()}"/>' for i, v, k in comps)
    s = "".join(f'<species id="{i}" compartment="{cp}" initialAmount="{x}" hasOnlySubstanceUnits="{str(o).lower()}" '
                f'boundaryCondition="false" constant="false"/>' for i, cp, x, o in species)
    p = "".join(f'<parameter id="{i}" value="{v}" constant="{str(k).lower()}"/>' for i, v, k in params)
    r = "".join(f'<reaction id="{i}" reversible="{str(rev).lower()}">{side("listOfReactants", a)}'
                f'{side("listOfProducts", b)}<kineticLaw>{_math(law)}</kineticLaw></reaction>'
                for i, a, b, law, rev in reactions)
    ru = "".join((f'<rateRule variable="{v}">' if k == "rate" else f'<assignmentRule variable="{v}">') + _math(f)
                 + ("</rateRule>" if k == "rate" else "</assignmentRule>") for k, v, f in rules)
    ev = "".join(f'<event id="{i}" useValuesFromTriggerTime="true"><trigger initialValue="false" persistent="true">'
                 f'{_math(tr)}</trigger><listOfEventAssignments>'
                 + "".join(f'<eventAssignment variable="{v}">{_math(f)}</eventAssignment>' for v, f in asg)
                 + "</listOfEventAssignments></event>" for i, tr, asg in events)
    f = tmp_path / f"{name}.xml"
    f.write_text(f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
 <model id="{name}" substanceUnits="item" timeUnits="second" extentUnits="item">
  <listOfCompartments>{c}</listOfCompartments><listOfSpecies>{s}</listOfSpecies>
  {"<listOfParameters>" + p + "</listOfParameters>" if p else ""}
  {"<listOfRules>" + ru + "</listOfRules>" if ru else ""}
  <listOfReactions>{r}</listOfReactions>
  {"<listOfEvents>" + ev + "</listOfEvents>" if ev else ""}
 </model>
</sbml>""")
    return f


def ir_channels(ir):
    return sorted((r.id.removesuffix("_rev") if r.id.endswith("_rev") else r.id.split("_")[0] if r.id[-2:-1] == "_" else r.id,
                   tuple(sorted(r.prop.pattern.items())), round(r.prop.c, 12), tuple(sorted(r.net.items())))
                  for r in ir.reactions)


def legacy_channels(im):
    return sorted((c.source.removesuffix("_rev"), tuple(sorted(c.reactants.items())), round(c.c, 12),
                   tuple(sorted(c.net.items()))) for c in im.channels)


def law_fidelity(ir, trials=25, seed=1):
    """max relative error between the IR's propensities and the SBML law, per reaction."""
    cs, par_of, vol_of = ir.symbols
    rng = random.Random(seed)
    worst = 0.0
    for _ in range(trials):
        x = [rng.randint(0, 60) for _ in ir.species]
        vol = {c.id: c.size * rng.uniform(0.7, 2.5) for c in ir.compartments}
        par = {p: v * rng.uniform(0.5, 2.0) for p, v in ir.parameters.items()}
        t = rng.uniform(0, 30)
        sub = {s: x[i] for s, i in cs.items()}
        sub.update({sp.Symbol(f"P_{p}"): par[p] for p in par})
        sub.update({sp.Symbol(f"V_{c}", positive=True): vol[c] for c in vol_of.values()})
        sub[T] = t
        for rid, law in ir.laws.items():
            want = float(law.subs(sub))
            got = 0.0
            for j, r in enumerate(ir.reactions):
                if r.id == rid or r.id.startswith(rid + "_"):
                    a = ir.propensity(j, x, t, vol, par)
                    got += -a if r.id.startswith(rid + "_rev") else a
            worst = max(worst, abs(got - want) / max(1e-12, abs(want)))
    return worst


# ---- 1. no change for constant mass-action models ---------------------------------------------
@pytest.mark.parametrize("f", sorted(DSMTS.glob("*.xml")) if DSMTS.exists() else [], ids=lambda p: p.stem)
def test_dsmts_same_channels(f):
    im, ir = import_sbml(f, substance_units="item"), import_ir(f, substance_units="item")
    if im.lane_ready:
        assert ir_channels(ir) == legacy_channels(im) and ir.x0 == im.x0


@pytest.mark.parametrize("net", SMALL, ids=lambda p: p.stem)
@pytest.mark.parametrize("style", ["stochastic", "deterministic"])
def test_benchmarks_same_channels(net, style, tmp_path):
    n = bngnet.read_net(net)
    f = tmp_path / "m.xml"
    f.write_text(export(n, style=style))
    im, ir = import_sbml(f), import_ir(f)
    assert ir.plain and ir_channels(ir) == legacy_channels(im)
    ref = from_network(n)
    assert [round(r.prop.c, 9) for r in ref.reactions] == [round(c.c, 9) for c in n.reactions]


# ---- 2/3. growth, division, rational and time laws --------------------------------------------
def growth_model(tmp_path, only=True, rule=("rate", "V", "g * V"), division=True):
    # halving the amounts: A := A / 2 for amounts; for concentrations V halves, so A := A keeps the
    # concentration and halves the count (A := A / 2 would quarter it)
    h = "/ 2" if only else ""
    ev = [("div", "V >= 2", [("V", "1"), ("A", f"A {h}"), ("B", f"B {h}"), ("C", f"C {h}")])] if division else []
    return sbml(tmp_path, [("V", 1, False)],
                [("A", "V", 20, only), ("B", "V", 10, only), ("C", "V", 0, only)],
                [("g", 0.0231, True), ("k0", 5, True), ("k1", 0.1, True), ("k2", 0.002, True)],
                [("prod", {}, {"A": 1}, "k0 * V", False),          # laws are amounts / time in both cases
                 ("deg", {"A": 1}, {}, "k1 * A" if only else "k1 * A * V", False),
                 ("bind", {"A": 1, "B": 1}, {"C": 1}, "k2 * A * B / V" if only else "k2 * A * B * V", False)],
                rules=[rule], events=ev)


@pytest.mark.parametrize("only", [True, False], ids=["amounts", "concentrations"])
def test_growth_with_division(tmp_path, only):
    ir = import_ir(growth_model(tmp_path, only), substance_units="item")
    c = ir.compartment("V")
    assert c.law.kind == "exponential" and c.law.rate == pytest.approx(0.0231)
    assert c.division and c.division.at == 2 and c.division.reset == 1 and c.division.partition == "binomial"
    assert not ir.events and not ir.unsupported
    exps = {r.id: r.prop.scales.get("V:V", 0.0) for r in ir.reactions}
    assert exps == {"prod": 1.0, "deg": 0.0, "bind": -1.0}        # V^(1 - order)
    assert {"volume_exponential", "division"} <= ir.features
    assert law_fidelity(ir) < 1e-12


def test_quartering_concentrations_is_not_division(tmp_path):
    f = sbml(tmp_path, [("V", 1, False)], [("A", "V", 20, False)], [("g", 0.02, True)],
             [("deg", {"A": 1}, {}, "0.1 * A * V", False)], rules=[("rate", "V", "g * V")],
             events=[("div", "V >= 2", [("V", "1"), ("A", "A / 2")])])
    assert import_ir(f).compartment("V").division is None


def test_halving_only_some_species_is_not_division(tmp_path):
    f = sbml(tmp_path, [("V", 1, False)], [("A", "V", 20, True), ("B", "V", 3, True)], [("g", 0.02, True)],
             [("deg", {"A": 1}, {}, "0.1 * A", False)], rules=[("rate", "V", "g * V")],
             events=[("div", "V >= 2", [("V", "1"), ("A", "A / 2")])])
    ir = import_ir(f)
    assert ir.compartment("V").division is None and len(ir.events) == 1 and "state" in ir.events[0].trigger


@pytest.mark.parametrize("rule, kind", [
    (("rate", "V", "0.05"), "linear"),
    (("assignment", "V", "exp(0.03 * time)"), "exponential"),
    (("assignment", "V", "1 + 0.2 * time"), "linear"),
    (("assignment", "V", "1 + 0.1 * sin(time)"), "program"),
])
def test_volume_laws(tmp_path, rule, kind):
    ir = import_ir(growth_model(tmp_path, True, rule, division=False))
    assert ir.compartment("V").law.kind == kind and not ir.unsupported
    assert law_fidelity(ir) < 1e-12
    if kind == "program":
        assert ir.volume("V", 0, 2.0) == pytest.approx(1 + 0.1 * math.sin(2.0))


def test_unsupported_volume_rule_is_listed(tmp_path):
    ir = import_ir(growth_model(tmp_path, True, ("rate", "V", "0.1 * A"), division=False))
    assert any("compartment V" in u.what for u in ir.unsupported)


@pytest.mark.parametrize("law, kind", [
    ("Vm * A / (Km + A)", "rational"),
    ("Vm * A^2 / (Km^2 + A^2)", "rational"),
    ("Vm * B^4 / (Km^4 + B^4) + 0.1 * A", "rational"),
    ("Vm * A^1.5", "general"),
    ("Vm * A * (1 + sin(time))", "time"),
    ("piecewise(Vm * A, time < 10, 0.5 * Vm * A)", "time"),
])
def test_program_laws(tmp_path, law, kind):
    f = sbml(tmp_path, [("c", 1, True)], [("A", "c", 30, True), ("B", "c", 5, True)],
             [("Vm", 2.0, True), ("Km", 15, True)], [("X", {"A": 1}, {"B": 1}, law, False)])
    ir = import_ir(f)
    assert isinstance(ir.reactions[0].prop, Program) and ir.reactions[0].prop.kind == kind
    assert law_fidelity(ir) < 1e-9


def test_rational_law_in_growing_volume(tmp_path):
    f = sbml(tmp_path, [("V", 1, False)], [("A", "V", 30, False), ("E", "V", 5, False)],
             [("kc", 3.0, True), ("Km", 0.4, True), ("g", 0.01, True)],
             [("mm", {"A": 1}, {}, "kc * E * A / (Km + A) * V", False)], rules=[("rate", "V", "g * V")])
    ir = import_ir(f)
    assert ir.reactions[0].prop.kind == "rational" and any(op[0] == "V" for op in ir.reactions[0].prop.code)
    assert law_fidelity(ir) < 1e-9


def test_order3_and_negative_terms(tmp_path):
    f = sbml(tmp_path, [("c", 1, True)], [("A", "c", 30, True), ("B", "c", 5, True)], [],
             [("tri", {"A": 3}, {"B": 1}, "0.001 * A * (A - 1) * (A - 2) / 6", False),
              ("neg", {}, {"B": 1}, "5 - 0.1 * B", False)])
    ir = import_ir(f)
    assert isinstance(ir.reactions[0].prop, MassAction) and ir.reactions[0].prop.order() == 3
    assert ir.reactions[1].prop.kind == "negative-terms" and "order3" in ir.features
    assert law_fidelity(ir) < 1e-9


# ---- 4. events --------------------------------------------------------------------------------
def test_time_event_changes_parameter_and_species(tmp_path):
    f = sbml(tmp_path, [("c", 2, True)], [("A", "c", 10, True), ("B", "c", 0, False)],
             [("k", 0.5, False), ("kd", 0.1, True)],
             [("make", {}, {"A": 1}, "k * c", False), ("conv", {"A": 1}, {"B": 1}, "kd * A", False)],
             events=[("dose", "time >= 25", [("k", "2 * k"), ("A", "A + 50"), ("B", "3")])])
    ir = import_ir(f)
    assert ir.parameters == {"k": 0.5}
    assert ir.reactions[0].prop.scales == {"P:k": 1.0}               # k stays live, not frozen at 0.5
    e, = ir.events
    assert e.trigger == {"time": 25.0}
    got = {(a.target, a.id): run(a.code, [10, 4], 25.0, {"c": 2.0}, {"k": 0.5}) for a in e.assignments}
    assert got == {("parameter", "k"): 1.0, ("species", "0"): 60.0, ("species", "1"): 6.0}   # B: 3 per volume x 2
    assert law_fidelity(ir) < 1e-12


def test_state_event(tmp_path):
    f = sbml(tmp_path, [("c", 1, True)], [("P", "c", 100, True), ("P2", "c", 0, True)], [],
             [("d", {"P": 2}, {"P2": 1}, "0.001 * P * (P - 1) / 2", False)],
             events=[("reset", "P2 > 30", [("P", "100"), ("P2", "0")])])
    e, = import_ir(f).events
    assert run(e.trigger["state"], [40, 31], 0, {}, {}) == 1.0 and run(e.trigger["state"], [40, 30], 0, {}, {}) == 0.0


# ---- 5. the SBML Test Suite, stochastic cases 1-39 (DSMTS) --------------------------------------
CASES = sorted(SUITE.iterdir())[:39] if SUITE.exists() else []


@pytest.mark.parametrize("case", CASES, ids=lambda p: p.name)
def test_suite_case_imports(case):
    f = case / f"{case.name}-sbml-l3v2.xml"
    ir = import_ir(f, substance_units="item")
    assert not ir.unsupported and ir.species
    tags = (case / f"{case.name}-model.m").read_text()
    if "EventNoDelay" in tags:
        assert ir.events
    if "AssignmentRule" in tags:
        assert ir.observables
    assert law_fidelity(ir, trials=5) < 1e-9


# ---- 6. .net growth and serialisation ---------------------------------------------------------
def test_with_growth_on_a_net_model():
    n = bngnet.read_net(ROOT / "stage0" / "models" / "vilar_oscillator.net")
    base = from_network(n, size=1.0)
    g = with_growth(base, 0.01)
    x = [3] * len(base.species)
    for j in range(len(base.reactions)):          # at V0 the propensities are unchanged
        assert g.propensity(j, x) == pytest.approx(base.propensity(j, x))
    for j, r in enumerate(g.reactions):            # at 2 V0: x 2^(1 - order)
        o = r.prop.order()
        assert g.propensity(j, x, vol={"cell": 2.0}) == pytest.approx(base.propensity(j, x) * 2.0 ** (1 - o))
    assert g.compartments[0].division.at == 2.0 and "division" in g.features and base.plain


def test_json_round_trip(tmp_path):
    ir = import_ir(growth_model(tmp_path, False), substance_units="item")
    back = ModelIR.from_json(ir.to_json())
    assert back.to_json() == ir.to_json()
    x = [7, 9, 2]
    for j in range(len(ir.reactions)):
        assert back.propensity(j, x, 0.0, {"V": 1.3}) == ir.propensity(j, x, 0.0, {"V": 1.3})
