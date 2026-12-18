#!/usr/bin/env python3
"""SBML -> engine-neutral model IR -> lane channels (docs/model_interface.md §2-4).

Semantics. A kinetic law is a rate in model substance units per time unit, with species symbols
standing for amounts (hasOnlySubstanceUnits) or concentrations (amount / compartment size). The
stochastic propensity is that law evaluated at the molecule counts n_i and converted to molecules
per time: a(n) = F * law(n), with F = molecules per substance unit (1 for `item`, N_A for `mole`).
This is the law taken literally, as the DSMTS test suite writes it (k*P*(P-1)/2).

Classification of a(n), per reaction:
  - a polynomial in the counts is rewritten in the falling-factorial basis,
        a(n) = sum_k c_k * prod_i C(n_i, k_i),
    and every term with c_k > 0 and total order <= 2 becomes one lane channel, firing the
    reaction's stoichiometry (negative terms of a reversible reaction fire the reverse);
  - exception, the deterministic form: a single monomial a * prod n_i^e_i whose exponents equal the
    reactant stoichiometry (k*A^2 for 2A -> ...) is read as mass action, a * prod n_i(n_i-1)..., the
    form the modeller meant for the chemical master equation. Warned; --literal turns it off;
  - --convention copasi instead reproduces COPASI's stochastic methods (measured with
    compiler/copasi_check.py): every law, whatever its form, is multiplied by
    prod_i (n_i-1)...(n_i-m_i+1) / n_i^(m_i-1) for a substrate of stoichiometry m_i. That agrees
    with the default on k*A^2 but reads a DSMTS-style k*A*(A-1) as k*(A-1)^2;
  - everything else is kept, classified and handed to the slow path (ARM): order 3+, polynomials
    with negative terms, rational laws (Michaelis-Menten, Hill), general expressions, explicit time
    dependence, rules and events. Nothing is refused; the report says where each reaction goes.

Usage:
    python compiler/sbml_import.py MODEL.xml [--substance-units item|mole|declared]
                                             [--literal | --convention default|literal|copasi]
                                             [--json OUT.json]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import libsbml
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage0"))
import bngnet  # noqa: E402

N_A = 6.02214076e23
T = sp.Symbol("t", nonnegative=True)        # SBML csymbol time


# ---- IR ---------------------------------------------------------------------------------------
@dataclass
class Channel:
    """One lane channel: propensity c * prod_i C(n_i, k_i), firing stoichiometry `net`."""
    source: str
    reactants: dict[int, int]       # species -> k_i (propensity pattern; need not be consumed)
    c: float
    net: dict[int, int]

    def order(self) -> int:
        return sum(self.reactants.values())


@dataclass
class SlowReaction:
    """A reaction the lanes cannot run as it stands: kept with its propensity for the slow path."""
    source: str
    kind: str
    propensity: str                 # sympy expression in the count symbols n_<species> and t
    net: dict[int, int]


@dataclass
class ReactionReport:
    id: str
    kind: str
    engine: str
    channels: int
    note: str = ""


@dataclass
class ImportedModel:
    name: str
    species: list[str]
    x0: list[int]
    channels: list[Channel]
    slow: list[SlowReaction]
    model_features: list[str]       # rules, events, ... that need more than lanes
    report: list[ReactionReport]
    warnings: list[str]
    substance_factor: float

    @property
    def lane_ready(self) -> bool:
        return not self.slow and not self.model_features

    def lane_network(self) -> bngnet.Network:
        """The lane part as a stage-0 Network (canonical c_j), for CompiledModel.from_network."""
        if not self.lane_ready:
            raise ValueError(f"{self.name}: {len(self.slow)} reactions and {len(self.model_features)} model "
                             "features need the slow path, which is not built yet:\n" + self.summary())
        rx = []
        for ch in self.channels:
            prod = dict(ch.reactants)
            for s, d in ch.net.items():
                prod[s] = prod.get(s, 0) + d
            prod = {s: n for s, n in prod.items() if n}
            if any(n < 0 for n in prod.values()):
                raise ValueError(f"{ch.source}: consumes a species its propensity does not depend on")
            rx.append(bngnet.Reaction(dict(ch.reactants), prod, ch.c, ch.c, "sbml", ch.source))
        return bngnet.Network(self.name, list(self.species), list(self.x0), rx, {})

    def summary(self) -> str:
        L = [f"model {self.name}: {len(self.species)} species, {len(self.report)} reactions -> "
             f"{len(self.channels)} lane channels, {len(self.slow)} slow-path reactions"]
        width = max([len(r.id) for r in self.report] + [8])
        for r in self.report:
            L.append(f"  {r.id:<{width}}  {r.kind:<32} {r.engine:<5} {r.channels:>2} ch  {r.note}")
        L += [f"  model feature: {f}" for f in self.model_features]
        L += [f"  warning: {w}" for w in self.warnings]
        return "\n".join(L)

    def to_json(self) -> dict:
        return {"name": self.name, "species": self.species, "x0": self.x0,
                "channels": [vars(c) for c in self.channels], "slow": [vars(s) for s in self.slow],
                "model_features": self.model_features, "report": [vars(r) for r in self.report],
                "warnings": self.warnings, "substance_factor": self.substance_factor}


# ---- MathML AST -> sympy ----------------------------------------------------------------------
_FUN = {libsbml.AST_FUNCTION_EXP: sp.exp, libsbml.AST_FUNCTION_LN: sp.log, libsbml.AST_FUNCTION_ABS: sp.Abs,
        libsbml.AST_FUNCTION_SIN: sp.sin, libsbml.AST_FUNCTION_COS: sp.cos, libsbml.AST_FUNCTION_TAN: sp.tan,
        libsbml.AST_FUNCTION_FLOOR: sp.floor, libsbml.AST_FUNCTION_CEILING: sp.ceiling,
        libsbml.AST_FUNCTION_TANH: sp.tanh}
_REL = {libsbml.AST_RELATIONAL_EQ: sp.Eq, libsbml.AST_RELATIONAL_NEQ: sp.Ne, libsbml.AST_RELATIONAL_LT: sp.Lt,
        libsbml.AST_RELATIONAL_LEQ: sp.Le, libsbml.AST_RELATIONAL_GT: sp.Gt, libsbml.AST_RELATIONAL_GEQ: sp.Ge}


_DRAW = {getattr(libsbml, f"AST_DISTRIB_FUNCTION_{d.upper()}"): d for d in
         ("normal", "uniform", "exponential", "gamma", "poisson", "cauchy", "chisquare", "rayleigh", "bernoulli",
          "laplace", "lognormal", "binomial") if hasattr(libsbml, f"AST_DISTRIB_FUNCTION_{d.upper()}")}


def ast_to_sympy(node: libsbml.ASTNode, names: dict[str, sp.Expr], draws: bool = False) -> sp.Expr:
    """MathML -> sympy. With draws, SBML distrib calls become undefined functions draw_<family>(args)
    (compiler/ir.py DISTS); elsewhere they are refused."""
    t = node.getType()
    kids = [ast_to_sympy(node.getChild(i), names, draws) for i in range(node.getNumChildren())]
    if t in _DRAW:
        if not draws:
            raise NotImplementedError(f"random draw {_DRAW[t]}() outside an event assignment")
        return sp.Function("draw_" + _DRAW[t])(*kids)
    if t in (libsbml.AST_INTEGER,):
        return sp.Integer(node.getInteger())
    if t in (libsbml.AST_REAL, libsbml.AST_REAL_E):
        v = node.getReal()
        if math.isinf(v):
            return sp.oo if v > 0 else -sp.oo
        if math.isnan(v):
            return sp.nan
        return sp.Rational(v).limit_denominator(10**12) if float(v).is_integer() else sp.Float(v, 17)
    if t == libsbml.AST_RATIONAL:
        return sp.Rational(node.getNumerator(), node.getDenominator())
    if t == libsbml.AST_NAME:
        n = node.getName()
        if n not in names:
            raise KeyError(f"unknown identifier {n!r}")
        return names[n]
    if t == libsbml.AST_NAME_TIME:
        return T
    if t == libsbml.AST_NAME_AVOGADRO:
        return sp.Float(N_A, 17)
    if t == libsbml.AST_CONSTANT_PI:
        return sp.pi
    if t == libsbml.AST_CONSTANT_E:
        return sp.E
    if t == libsbml.AST_CONSTANT_TRUE:
        return sp.true
    if t == libsbml.AST_CONSTANT_FALSE:
        return sp.false
    if t == libsbml.AST_PLUS:
        return sp.Add(*kids) if kids else sp.Integer(0)
    if t == libsbml.AST_TIMES:
        return sp.Mul(*kids) if kids else sp.Integer(1)
    if t == libsbml.AST_MINUS:
        return -kids[0] if len(kids) == 1 else kids[0] - kids[1]
    if t == libsbml.AST_DIVIDE:
        return kids[0] / kids[1]
    if t in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER):
        return kids[0] ** kids[1]
    if t == libsbml.AST_FUNCTION_ROOT:
        return kids[1] ** (1 / kids[0]) if len(kids) == 2 else sp.sqrt(kids[0])
    if t == libsbml.AST_FUNCTION_LOG:
        return sp.log(kids[1], kids[0]) if len(kids) == 2 else sp.log(kids[0], 10)
    if t in _FUN:
        return _FUN[t](*kids)
    if t in _REL:
        return _REL[t](*kids)
    if t == libsbml.AST_LOGICAL_AND:
        return sp.And(*kids)
    if t == libsbml.AST_LOGICAL_OR:
        return sp.Or(*kids)
    if t == libsbml.AST_LOGICAL_NOT:
        return sp.Not(kids[0])
    if t == libsbml.AST_FUNCTION_PIECEWISE:
        pieces, i = [], 0
        while i + 1 < len(kids):
            pieces.append((kids[i], kids[i + 1]))
            i += 2
        if i < len(kids):
            pieces.append((kids[i], True))
        return sp.Piecewise(*pieces)
    raise NotImplementedError(f"MathML construct {node.getName() or t} (type {t})")


# ---- units ------------------------------------------------------------------------------------
def _substance_factor(doc: libsbml.SBMLDocument, mode: str, warnings: list[str]) -> float:
    """Molecules per model substance unit."""
    if mode == "item":
        return 1.0
    if mode == "mole":
        return N_A
    m = doc.getModel()
    uid = m.getSubstanceUnits() if doc.getLevel() >= 3 else "substance"
    if doc.getLevel() >= 3 and not uid:
        warnings.append("substance units undeclared (SBML L3 leaves them undefined); assuming items. "
                        "Override with --substance-units mole if amounts are moles")
        return 1.0
    ud = m.getUnitDefinition(uid) if uid else None
    if ud is None:
        if uid == "item":
            return 1.0
        if uid in ("mole", "substance"):
            if uid == "substance":
                warnings.append("SBML L2 with no substance unit declared: the specification default is "
                                "mole, so counts are amount x N_A. If this model counts molecules, use "
                                "--substance-units item")
            return N_A
        if uid == "dimensionless":
            warnings.append("substance unit 'dimensionless': treating amounts as molecule counts")
            return 1.0
        raise ValueError(f"unknown substance unit {uid!r}")
    if ud.getNumUnits() != 1:
        raise ValueError(f"substance unit {uid!r} has {ud.getNumUnits()} components")
    u = ud.getUnit(0)
    kind = libsbml.UnitKind_toString(u.getKind())
    base = {"mole": N_A, "item": 1.0, "dimensionless": 1.0}.get(kind)
    if base is None:
        raise ValueError(f"substance unit of kind {kind!r}")
    return base * (u.getMultiplier() * 10.0 ** u.getScale()) ** u.getExponent()


# ---- polynomial -> falling-factorial channels --------------------------------------------------
def _stirling2(e: int) -> list[int]:
    """x^e = sum_k S(e, k) x^(k falling); returns S(e, 0..e)."""
    S = [[0] * (e + 1) for _ in range(e + 1)]
    S[0][0] = 1
    for n in range(1, e + 1):
        for k in range(1, n + 1):
            S[n][k] = k * S[n - 1][k] + S[n - 1][k - 1]
    return S[e]


def _falling_terms(poly: sp.Poly) -> dict[tuple[int, ...], float]:
    """Coefficients b_k of prod_i x_i^(k_i falling) for a polynomial given in the power basis."""
    out: dict[tuple[int, ...], float] = defaultdict(float)
    for exps, coef in poly.terms():
        parts = [[(k, s) for k, s in enumerate(_stirling2(e)) if s] for e in exps]
        def rec(i: int, ks: tuple[int, ...], w: int) -> None:
            if i == len(parts):
                out[ks] += float(coef) * w
                return
            for k, s in parts[i]:
                rec(i + 1, ks + (k,), w * s)
        rec(0, (), 1)
    return {k: v for k, v in out.items() if v != 0.0}


# ---- the importer -----------------------------------------------------------------------------
CONVENTIONS = ("default", "literal", "copasi")


def import_sbml(path: str | Path, substance_units: str = "declared", literal: bool = False,
                convention: str = "default") -> ImportedModel:
    if convention not in CONVENTIONS:
        raise ValueError(f"convention must be one of {CONVENTIONS}")
    if literal:
        convention = "literal"
    literal = convention != "default"
    doc = libsbml.readSBMLFromFile(str(path))
    errs = [doc.getError(i) for i in range(doc.getNumErrors())
            if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
    if errs:
        raise ValueError(f"{path}: " + "; ".join(e.getMessage().strip() for e in errs[:5]))
    for conv in ("expandFunctionDefinitions", "expandInitialAssignments"):
        props = libsbml.ConversionProperties()
        props.addOption(conv, True)
        if doc.convert(props) != libsbml.LIBSBML_OPERATION_SUCCESS:
            raise ValueError(f"libsbml conversion {conv} failed")
    m = doc.getModel()
    name = m.getId() or m.getName() or Path(path).stem
    warnings: list[str] = []
    features: list[str] = []
    F = _substance_factor(doc, substance_units, warnings)

    # identifiers whose value changes during a run, and how
    rule_of: dict[str, libsbml.Rule] = {r.getVariable(): r for r in m.getListOfRules() if r.getVariable()}
    for r in m.getListOfRules():
        if r.isAlgebraic():
            features.append("algebraic rule (DAE): slow path")
    event_targets = {a.getVariable() for e in m.getListOfEvents() for a in e.getListOfEventAssignments()}
    if m.getNumEvents():
        features.append(f"{m.getNumEvents()} event(s) changing {sorted(event_targets)}: "
                        "time-triggered ones become lane breakpoints, state-triggered ones go to the ARM")

    comps = {c.getId(): c for c in m.getListOfCompartments()}
    vol: dict[str, sp.Expr] = {}
    for cid, c in comps.items():
        if cid in rule_of or cid in event_targets or not c.getConstant():
            features.append(f"compartment {cid} varies in size: slow path")
        size = c.getSize() if c.isSetSize() else 1.0
        if not c.isSetSize():
            warnings.append(f"compartment {cid} has no size; using 1")
        vol[cid] = sp.Float(size, 17)
    if len(comps) > 1:
        warnings.append(f"{len(comps)} compartments: volumes enter the conversion of each law")

    # species: dynamic ones get count symbols; constant/boundary ones are folded in as numbers
    species, x0, nsym, index = [], [], {}, {}
    names: dict[str, sp.Expr] = {}
    for s in m.getListOfSpecies():
        sid, cid = s.getId(), s.getCompartment()
        V = vol[cid]
        if s.isSetInitialAmount():
            amount = s.getInitialAmount()
        elif s.isSetInitialConcentration():
            amount = s.getInitialConcentration() * float(V)
        else:
            amount = 0.0
            warnings.append(f"species {sid} has no initial value; using 0")
        count = amount * F
        n0 = int(round(count))
        if abs(count - n0) > 1e-6 * max(1.0, abs(count)):
            warnings.append(f"species {sid}: initial {count:.6g} molecules, rounded to {n0}")
        scale = 1 / sp.Float(F, 17) if s.getHasOnlySubstanceUnits() else 1 / (sp.Float(F, 17) * V)
        fixed = s.getConstant() or (s.getBoundaryCondition() and sid not in rule_of and sid not in event_targets)
        if sid in rule_of:
            r = rule_of[sid]
            features.append(f"species {sid} is set by a{' rate' if r.isRate() else 'n assignment'} rule: "
                            + ("hybrid ODE part on the ARM" if r.isRate() else "evaluated in the propensity"))
        if fixed:
            names[sid] = sp.Float(n0, 17) * scale          # a constant: folds into the rate constants
            continue
        sym = sp.Symbol(f"n_{sid}", nonnegative=True, integer=True)
        index[sid] = len(species)
        species.append(sid)
        x0.append(n0)
        nsym[sid] = sym
        names[sid] = sym * scale

    for cid, V in vol.items():
        names[cid] = V
    for p in m.getListOfParameters():
        names[p.getId()] = sp.Float(p.getValue(), 17) if p.isSetValue() else sp.nan
        if p.getId() in event_targets:
            pass                                             # reported with the events
    # assignment rules on parameters are substituted (they may bring in species or time)
    for var, r in rule_of.items():
        if r.isAssignment() and var not in index:
            try:
                names[var] = ast_to_sympy(r.getMath(), names)
            except (KeyError, NotImplementedError) as e:
                features.append(f"assignment rule for {var}: {e}")
        elif r.isRate() and var not in index:
            features.append(f"rate rule for {var}: hybrid ODE part on the ARM")

    channels: list[Channel] = []
    slow: list[SlowReaction] = []
    report: list[ReactionReport] = []
    syms = list(nsym.values())
    for r in m.getListOfReactions():
        rid = r.getId()
        net: dict[int, int] = defaultdict(int)
        stoich_ok, react_st = True, {}
        for sign, lst in ((-1, r.getListOfReactants()), (1, r.getListOfProducts())):
            for ref in lst:
                sid = ref.getSpecies()
                if doc.getLevel() < 3 and ref.isSetStoichiometryMath():
                    stoich_ok = False
                    continue
                st = ref.getStoichiometry() if ref.isSetStoichiometry() else 1.0
                if ref.getId() and ref.getId() in rule_of:
                    stoich_ok = False
                if not float(st).is_integer():
                    stoich_ok = False
                    continue
                if sign < 0:
                    react_st[sid] = react_st.get(sid, 0) + int(st)
                if sid in index:
                    net[index[sid]] += sign * int(st)
        net = {k: v for k, v in net.items() if v}
        kl = r.getKineticLaw()
        if kl is None:
            report.append(ReactionReport(rid, "no kinetic law", "-", 0, "ignored: no rate"))
            warnings.append(f"reaction {rid} has no kinetic law; it never fires")
            continue
        local = dict(names)
        for p in (kl.getListOfLocalParameters() if doc.getLevel() >= 3 else kl.getListOfParameters()):
            local[p.getId()] = sp.Float(p.getValue(), 17)
        try:
            law = ast_to_sympy(kl.getMath(), local)
        except (KeyError, NotImplementedError) as e:
            slow.append(SlowReaction(rid, "unsupported math", libsbml.formulaToL3String(kl.getMath()), net))
            report.append(ReactionReport(rid, "unsupported math", "ARM", 0, str(e)))
            continue
        a = sp.expand(law * sp.Float(F, 17))
        if convention == "copasi" and stoich_ok:
            # COPASI: law x prod (n-1)...(n-m+1)/n^(m-1) per substrate of multiplicity m
            corr = sp.Integer(1)
            for sid, m_ in react_st.items():
                if m_ >= 2 and sid in index:
                    n_ = syms[index[sid]]
                    corr *= sp.Mul(*[(n_ - j) / n_ for j in range(1, m_)])
            if corr != 1:
                a = sp.expand(sp.cancel(a * corr))
        kind, engine, note = None, "lane", ""
        if not stoich_ok:
            kind, engine = "variable or non-integer stoichiometry", "ARM"
        elif a.has(T):
            kind, engine = "explicit time dependence", "ARM"
            note = "breakpoints if piecewise constant, thinning otherwise"
        elif a.has(sp.Piecewise):
            kind, engine = "piecewise in state", "ARM"
        elif a.free_symbols - set(syms):
            kind, engine = "undefined symbols", "ARM"
            note = ", ".join(sorted(str(s) for s in a.free_symbols - set(syms)))
        else:
            used = [s for s in syms if a.has(s)]
            poly = None
            if a.is_polynomial(*used) if used else True:
                poly = sp.Poly(a, *used) if used else None
            if poly is None and not used:
                # order 0: a constant
                val = float(a)
                terms = {(): val}
            elif poly is not None:
                exps = None
                if len(poly.terms()) == 1 and not literal:
                    (e1, coef), = poly.terms()
                    want = tuple(react_st.get(str(s)[2:], 0) for s in used)
                    if e1 == want and any(e >= 2 for e in e1):
                        exps = e1
                        terms = {e1: float(coef)}
                        note = (f"deterministic form {sp.sstr(sp.Poly(sp.Integer(1) * coef, *used).as_expr())}"
                                f"*{'*'.join(f'{s}^{e}' for s, e in zip(used, e1) if e)} read as mass action "
                                "(falling factorial); --literal keeps the extra lower-order terms")
                        warnings.append(f"reaction {rid}: {note}")
                if exps is None:
                    terms = _falling_terms(poly)
            else:
                num, den = sp.fraction(sp.together(a))
                if den.free_symbols & set(syms) and num.is_polynomial(*used) and den.is_polynomial(*used):
                    kind, engine = "rational (e.g. Michaelis-Menten, Hill)", "ARM"
                    note = "propensity program: polynomial x reciprocal"
                else:
                    kind, engine = "general expression", "ARM"
                terms = None
            if kind is None:
                pos = {k: v for k, v in terms.items() if v > 0}
                neg = {k: v for k, v in terms.items() if v < 0}
                if neg and not r.getReversible():
                    kind, engine = "polynomial with negative terms", "ARM"
                    note = "propensity could go negative"
                elif max((sum(k) for k in terms), default=0) > 2:
                    kind, engine = "mass action, order 3+", "ARM"
                    note = "lanes need one more multiplier stage"
                elif any(sum(1 for e in k if e) > 2 for k in terms):
                    kind, engine = "more than two reactant species", "ARM"
                else:
                    new = []
                    for sign, part in ((1, pos), (-1, neg)):
                        for ks, b in part.items():
                            pat = {index[str(s)[2:]]: k for s, k in zip(used, ks) if k}
                            c = abs(b) * math.prod(math.factorial(k) for k in pat.values())
                            new.append(Channel(rid if sign > 0 else rid + "_rev", pat, c,
                                               {i: sign * d for i, d in net.items()}))
                    channels.extend(new)
                    if neg:
                        kind = "reversible, split"
                    elif len(new) > 1:
                        kind = "polynomial, split"
                    elif note:
                        kind = "mass action (deterministic form)"
                    else:
                        kind = "mass action"
                    report.append(ReactionReport(rid, kind, "lane", len(new), note))
                    continue
        slow.append(SlowReaction(rid, kind, sp.sstr(a), net))
        report.append(ReactionReport(rid, kind, engine, 0, note))

    for c in channels:
        if c.order() == 0 and not c.net:
            warnings.append(f"channel {c.source} changes nothing")
    return ImportedModel(name, species, x0, channels, slow, features, report, warnings, F)


def load_lane_network(path: str | Path, **kw) -> bngnet.Network:
    """SBML file -> Network of lane channels (raises with the report if anything needs the slow path)."""
    im = import_sbml(path, **kw)
    for w in im.warnings:
        print(f"[sbml] warning: {w}", file=sys.stderr)
    return im.lane_network()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sbml")
    ap.add_argument("--substance-units", choices=("declared", "item", "mole"), default="declared")
    ap.add_argument("--literal", action="store_true", help="take deterministic-form laws literally")
    ap.add_argument("--convention", choices=CONVENTIONS, default="default",
                    help="how a law maps to a propensity: default (literal, k*A^2 as mass action), "
                         "literal, or copasi (COPASI's multiplicity correction on every law)")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    im = import_sbml(a.sbml, a.substance_units, a.literal, a.convention)
    print(im.summary())
    if a.json:
        a.json.write_text(json.dumps(im.to_json(), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
