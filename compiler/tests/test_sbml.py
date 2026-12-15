"""SBML importer tests.

1. DSMTS models (independent SBML, stochastic convention): the imported tables.
2. Round trip of every benchmark .net through both SBML styles: the compiled lane tables (17-bit
   mantissas, exponents, reactant patterns, stoichiometry, initial counts) must be identical to
   the .net path. Self-consistency of export and import, so it checks the unit and homodimer
   arithmetic, not agreement with other tools (that needs COPASI or BioNetGen output).
3. Classification of constructs the lanes cannot run yet: nothing is refused, each is reported.
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "compiler"), str(ROOT / "stage1"), str(ROOT / "stage0")]
import bngnet  # noqa: E402
from sbml_export import export  # noqa: E402
from sbml_import import import_sbml  # noqa: E402
from ssa_model.lane_a import CompiledModel, LaneConfig  # noqa: E402

DSMTS = ROOT / "third_party" / "RSSALib" / "test-models"
NETS = sorted((ROOT / "third_party" / "converted" / "tests").glob("*.net")) + \
    sorted((ROOT / "third_party" / "catalyst_models").glob("*.net")) + [ROOT / "stage0" / "models" / "vilar_oscillator.net"]


def chans(im):
    return sorted((c.source, tuple(sorted(c.reactants.items())), round(c.c, 12), tuple(sorted(c.net.items())))
                  for c in im.channels)


def test_dsmts_dimerisation():
    im = import_sbml(DSMTS / "dsmts-003-sbml-l3v1.xml")
    assert im.lane_ready and im.species == ["P", "P2"] and im.x0 == [100, 0]
    # k1 * P * (P - 1) / 2 is the canonical C(P, 2) with c = k1 = 0.001
    assert chans(im) == [("Dimerisation", ((0, 2),), 0.001, ((0, -2), (1, 1))),
                         ("Disassociation", ((1, 1),), 0.01, ((0, 2), (1, -1)))]


def test_dsmts_batch_immigration():
    im = import_sbml(DSMTS / "dsmts-004-sbml-l3v1.xml")
    imm = [c for c in im.channels if c.source == "Immigration"][0]
    assert imm.reactants == {} and imm.net == {0: 10}


LARGE = {"BCR", "egfr_net", "fceri_gamma2", "multisite2"}       # Design B sizes: about 20 min in all


@pytest.mark.parametrize("net", NETS, ids=lambda p: p.stem)
@pytest.mark.parametrize("style", ["stochastic", "deterministic"])
def test_round_trip(net, style, tmp_path):
    if net.stem in LARGE and not os.environ.get("SSA_SLOW"):
        pytest.skip("large network: set SSA_SLOW=1")
    nw = bngnet.read_net(net)
    f = tmp_path / "m.xml"
    f.write_text(export(nw, style))
    im = import_sbml(f)
    assert im.lane_ready or all(r.kind == "mass action, order 3+" for r in im.report if r.engine != "lane"), im.summary()
    assert im.x0 == nw.x0
    want = [(f"R{j}", r) for j, r in enumerate(nw.reactions) if r.c > 0 and r.order() <= 2]
    got = {c.source: c for c in im.channels}
    assert len(got) == len(want)
    for rid, r in want:
        c = got[rid]
        assert c.reactants == r.reactants and c.net == r.net(), rid
        assert math.isclose(c.c, r.c, rel_tol=1e-12), (rid, c.c, r.c)
    if all(r.order() <= 2 and r.c > 0 for r in nw.reactions):       # Design A models: compiled tables too
        a = CompiledModel.from_network(nw, LaneConfig.Mc)
        b = CompiledModel.from_network(im.lane_network(), LaneConfig.Mc)
        assert (b.x0, b.reac, b.net, b.ce, b.C) == (a.x0, a.reac, a.net, a.ce, a.C)   # 17-bit mantissas, bit for bit


LAWS = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
 <model id="laws" substanceUnits="item" timeUnits="second" extentUnits="item">
  <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
  <listOfSpecies>
   <species id="A" compartment="c" initialAmount="50" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
   <species id="B" compartment="c" initialAmount="20" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
   <species id="E" compartment="c" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
  </listOfSpecies>
  <listOfParameters>
   <parameter id="k" value="0.5" constant="true"/><parameter id="Km" value="10" constant="true"/>
   <parameter id="kr" value="0.25" constant="true"/>
  </listOfParameters>
  <listOfReactions>
   %s
  </listOfReactions>
 </model>
</sbml>"""


def reaction(rid, reac, prod, formula, rev=False):
    import libsbml
    mathml = libsbml.writeMathMLToString(libsbml.parseL3Formula(formula))
    mathml = mathml[mathml.index("<math"):]                      # drop the XML declaration
    side = lambda tag, d: (f"<{tag}>" + "".join(f'<speciesReference species="{s}" stoichiometry="{n}" constant="true"/>'
                                               for s, n in d.items()) + f"</{tag}>") if d else ""
    return (f'<reaction id="{rid}" reversible="{str(rev).lower()}">{side("listOfReactants", reac)}'
            f'{side("listOfProducts", prod)}<kineticLaw>{mathml}</kineticLaw></reaction>')


def one(tmp_path, *rx, **kw):
    f = tmp_path / "laws.xml"
    f.write_text(LAWS % "".join(reaction(*r) for r in rx))
    return import_sbml(f, **kw)


def test_reversible_split(tmp_path):
    im = one(tmp_path, ("R", {"A": 1}, {"B": 1}, "k * A - kr * B", True))
    assert chans(im) == [("R", ((0, 1),), 0.5, ((0, -1), (1, 1))), ("R_rev", ((1, 1),), 0.25, ((0, 1), (1, -1)))]


def test_deterministic_homodimer_read_as_mass_action(tmp_path):
    im = one(tmp_path, ("D", {"A": 2}, {"B": 1}, "k * A^2"))
    assert chans(im) == [("D", ((0, 2),), 1.0, ((0, -2), (1, 1)))]     # c = 2k
    assert any("deterministic form" in w for w in im.warnings)


def test_literal_homodimer_splits(tmp_path):
    im = one(tmp_path, ("D", {"A": 2}, {"B": 1}, "k * A^2"), literal=True)
    # k A^2 = 2k C(A,2) + k A: two channels with the same stoichiometry
    assert chans(im) == [("D", ((0, 1),), 0.5, ((0, -2), (1, 1))), ("D", ((0, 2),), 1.0, ((0, -2), (1, 1)))]


def test_boundary_species_folds_into_rate(tmp_path):
    im = one(tmp_path, ("cat", {"A": 1}, {"B": 1}, "k * E * A"))
    assert chans(im) == [("cat", ((0, 1),), 2.5, ((0, -1), (1, 1)))] and im.species == ["A", "B"]


@pytest.mark.parametrize("formula, kind", [
    ("k * E * A / (Km + A)", "rational"),
    ("k * A^2 / (Km^2 + A^2)", "rational"),
    ("k * A^1.5", "general"),
    ("k * A * (1 + sin(time))", "time"),
    ("k * A * B * A", "order 3"),
    ("k * A - kr * B", "negative"),
])
def test_slow_path_classified(tmp_path, formula, kind):
    im = one(tmp_path, ("X", {"A": 1}, {"B": 1}, formula))
    assert not im.lane_ready and len(im.slow) == 1
    assert kind in im.slow[0].kind or kind in im.report[0].kind
    assert im.report[0].engine == "ARM"
    with pytest.raises(ValueError):
        im.lane_network()


@pytest.mark.parametrize("law, conv, want", [
    ("k * A^2", "default", {(2,): 1.0}),            # c for pattern {A: 2}: k * 2!
    ("k * A^2", "copasi", {(2,): 1.0}),             # COPASI: A^2 * (A-1)/A = A(A-1)
    ("k * A * (A - 1)", "default", {(2,): 1.0}),
    ("k * A * (A - 1)", "copasi", {(2,): 1.0, (1,): -0.5, (0,): 0.5}),   # k (A-1)^2: slow path
])
def test_conventions(law, conv, want, tmp_path):
    f = tmp_path / "dd.xml"
    f.write_text(_dimer_decay(law))
    im = import_sbml(f, convention=conv)
    if any(v < 0 for v in want.values()):
        assert not im.lane_ready and im.slow[0].kind == "polynomial with negative terms"
    else:
        assert [(tuple(c.reactants.values()), round(c.c, 12)) for c in im.channels] == [((2,), 1.0)]


def _dimer_decay(law):
    sys.path.insert(0, str(ROOT / "compiler"))
    import libsbml
    mathml = libsbml.writeMathMLToString(libsbml.parseL3Formula(law))
    mathml = mathml[mathml.index("<math"):]
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
 <model id="dd" substanceUnits="item" timeUnits="second" extentUnits="item">
  <listOfCompartments><compartment id="c" size="1" constant="true" spatialDimensions="3"/></listOfCompartments>
  <listOfSpecies><species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
  <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
  <listOfReactions><reaction id="R" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
   <kineticLaw>{mathml}</kineticLaw></reaction></listOfReactions>
 </model>
</sbml>"""
