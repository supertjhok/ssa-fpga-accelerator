#!/usr/bin/env python3
"""Write a stage-0 Network (canonical c_j, a_j = c_j prod C(x_i, n_ij)) as SBML Level 3, in one of
two styles, for round-trip tests of the importer and for handing models to other tools:

  stochastic     amounts in items (hasOnlySubstanceUnits), laws written as the propensity:
                 c * A * (A - 1) / 2 * B ...   (the DSMTS convention)
  deterministic  amounts in moles, concentrations in a compartment of volume V, laws written as
                 deterministic mass action k * [A]^2 * [B] * V, with k = c / prod n! * (N_A V)^(order-1)
                 (how BioNetGen and COPASI export ODE models)

Usage: python compiler/sbml_export.py MODEL.net OUT.xml [--style stochastic|deterministic] [--volume 1e-15]
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import libsbml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage0"))
import bngnet  # noqa: E402

N_A = 6.02214076e23


def _check(rc: int, what: str) -> None:
    if rc != libsbml.LIBSBML_OPERATION_SUCCESS:
        raise RuntimeError(f"libsbml: {what} failed ({rc})")


def export(nw: bngnet.Network, style: str = "stochastic", volume: float = 1e-15) -> str:
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    m.setId("".join(ch if ch.isalnum() else "_" for ch in nw.name) or "model")
    det = style == "deterministic"
    m.setSubstanceUnits("mole" if det else "item")
    m.setTimeUnits("second")
    m.setVolumeUnits("litre")
    m.setExtentUnits("mole" if det else "item")
    comp = m.createCompartment()
    comp.setId("cell")
    comp.setConstant(True)
    comp.setSpatialDimensions(3)
    comp.setSize(volume if det else 1.0)
    sid = [f"S{i}" for i in range(len(nw.species))]
    for i, n0 in enumerate(nw.x0):
        s = m.createSpecies()
        s.setId(sid[i])
        s.setName(str(nw.species[i]))
        s.setCompartment("cell")
        s.setHasOnlySubstanceUnits(not det)
        s.setBoundaryCondition(False)
        s.setConstant(False)
        if det:
            s.setInitialConcentration(n0 / (N_A * volume))
        else:
            s.setInitialAmount(float(n0))
    for j, r in enumerate(nw.reactions):
        rx = m.createReaction()
        rx.setId(f"R{j}")
        rx.setReversible(False)
        for side, d in ((rx.createReactant, r.reactants), (rx.createProduct, r.products)):
            for i, n in d.items():
                ref = side()
                ref.setSpecies(sid[i])
                ref.setStoichiometry(float(n))
                ref.setConstant(True)
        order = r.order()
        if det:
            k = r.c / math.prod(math.factorial(n) for n in r.reactants.values()) * (N_A * volume) ** (order - 1)
            factors = [f"{sid[i]}^{n}" if n > 1 else sid[i] for i, n in r.reactants.items()]
            formula = " * ".join([f"k{j}", *factors, "cell"])
        else:
            k = r.c
            factors = []
            for i, n in r.reactants.items():
                factors += [sid[i] if q == 0 else f"({sid[i]} - {q})" for q in range(n)]
                if n > 1:
                    factors.append(f"1/{math.factorial(n)}")
            formula = " * ".join([f"k{j}", *factors])
        p = m.createParameter()
        p.setId(f"k{j}")
        p.setValue(k)
        p.setConstant(True)
        kl = rx.createKineticLaw()
        ast = libsbml.parseL3Formula(formula)
        if ast is None:
            raise RuntimeError(f"cannot parse {formula!r}: {libsbml.getLastParseL3Error()}")
        _check(kl.setMath(ast), "setMath")
    return libsbml.writeSBMLToString(doc)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("net")
    ap.add_argument("out", type=Path)
    ap.add_argument("--style", choices=("stochastic", "deterministic"), default="stochastic")
    ap.add_argument("--volume", type=float, default=1e-15)
    a = ap.parse_args()
    a.out.write_text(export(bngnet.read_net(Path(a.net)), a.style, a.volume))
    return 0


if __name__ == "__main__":
    sys.exit(main())
