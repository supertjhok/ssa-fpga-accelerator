#!/usr/bin/env python3
"""SBML -> model IR (compiler/ir.py; docs/work_plan.md W1, W3b).

Same semantics as sbml_import.py (a law is a rate in substance units, species stand for amounts or
concentrations, the propensity is the law at the molecule counts times F molecules per substance
unit), extended to what sbml_import.py could only classify:

- compartments whose size is set by a rate rule (dV/dt = g V: exponential; dV/dt = r: linear) or an
  assignment rule V = f(t) (exponential or linear when f is, otherwise a program in t);
- an event that resets such a compartment when it reaches a threshold and halves its species is read
  as cell division, with exact binomial partitioning instead of SBML's deterministic halving (warned);
- laws that depend on a varying volume or on a parameter that events change keep that dependence as
  a scale (MassAction.scales), so c is never frozen at the initial value;
- rational laws (Michaelis-Menten, Hill), explicit time dependence and general expressions become
  stack programs;
- time-triggered and state-triggered events, with their assignments converted to molecule counts;
- assignment rules on species become observables;
- rate rules on species or parameters become continuous derivatives, with constant-rate
  parameters kept on the existing clock path.

Whatever no engine can run yet (algebraic rules, delays, non-integer or
variable stoichiometry) is listed in ModelIR.unsupported with the reason, never dropped silently.

Usage: python compiler/sbml_ir.py MODEL.xml [--substance-units item|mole|declared]
                                            [--convention default|literal|copasi] [--json OUT.json]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import libsbml
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ir import (Assignment, Compartment, Division, Event, MassAction, ModelIR, Observable, Program,  # noqa: E402
                RateRule, Reaction, Unsupported, VolumeLaw, compile_expr)
from sbml_import import CONVENTIONS, T, _stirling2, _substance_factor, ast_to_sympy  # noqa: E402


def _read(path) -> libsbml.SBMLDocument:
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
    return doc


def _const(e) -> float | None:
    try:
        v = float(e)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _monomial(coef, scales: set) -> tuple[float, dict] | None:
    """coef = number * prod s^e over scale symbols s, or None."""
    num, rest = sp.Mul(coef).as_coeff_Mul()
    pw = {}
    for b, e in rest.as_powers_dict().items():
        if b == 1:
            continue
        if b not in scales or _const(e) is None:
            return None
        pw[b] = float(e)
    n = _const(num)
    return None if n is None else (n, pw)


def _time_trigger(trig) -> float | None:
    """t >= t0 (or t > t0, or t0 <= t) -> t0."""
    if isinstance(trig, (sp.GreaterThan, sp.StrictGreaterThan)) and trig.lhs == T:
        return _const(trig.rhs)
    if isinstance(trig, (sp.LessThan, sp.StrictLessThan)) and trig.rhs == T:
        return _const(trig.lhs)
    return None


def _volume_law(expr, vsym, kind: str, warnings) -> tuple[VolumeLaw, float | None] | None:
    """Rate rule dV/dt = expr, or assignment rule V = expr(t). Returns (law, V0 from the rule)."""
    if kind == "rate":
        if expr.free_symbols <= {vsym}:
            g = _const(sp.simplify(expr / vsym))
            if g is not None:
                return VolumeLaw("exponential", g), None
            r = _const(expr)
            if r is not None:
                return VolumeLaw("linear", r), None
        return None
    if not expr.free_symbols <= {T}:
        return None
    v0 = _const(expr.subs(T, 0))
    g = _const(sp.simplify(sp.diff(expr, T) / expr))
    if g is not None and v0:
        return VolumeLaw("exponential", g), v0
    r = _const(sp.diff(expr, T))
    if r is not None:
        return VolumeLaw("linear", r), v0
    return VolumeLaw("program", 0.0, compile_expr(expr, {}, {}, {}, T)), v0


def import_ir(path: str | Path, substance_units: str = "declared", convention: str = "default") -> ModelIR:
    if convention not in CONVENTIONS:
        raise ValueError(f"convention must be one of {CONVENTIONS}")
    literal = convention != "default"
    doc = _read(path)
    m = doc.getModel()
    name = m.getId() or m.getName() or Path(path).stem
    warnings: list[str] = []
    unsupported: list[Unsupported] = []
    F = _substance_factor(doc, substance_units, warnings)
    Ff = sp.Float(F, 17)

    rule_of = {}
    for r in m.getListOfRules():
        if r.isAlgebraic():
            unsupported.append(Unsupported("algebraic rule", "a DAE; no engine solves algebraic constraints"))
        elif r.getVariable():
            if r.getVariable() in rule_of:
                unsupported.append(Unsupported(f"rule for {r.getVariable()}", "multiple rules for one target"))
            rule_of[r.getVariable()] = r
    ev_targets = {a.getVariable() for e in m.getListOfEvents() for a in e.getListOfEventAssignments()}

    # compartments: varying ones get a volume symbol
    comps: dict[str, Compartment] = {}
    vsym: dict[str, sp.Symbol] = {}
    names: dict[str, sp.Expr] = {}
    for c in m.getListOfCompartments():
        cid = c.getId()
        size = c.getSize() if c.isSetSize() else 1.0
        if not c.isSetSize():
            warnings.append(f"compartment {cid} has no size; using 1")
        comps[cid] = Compartment(cid, size)
        if cid in rule_of or cid in ev_targets or not c.getConstant():
            vsym[cid] = sp.Symbol(f"V_{cid}", positive=True)
            names[cid] = vsym[cid]
        else:
            names[cid] = sp.Float(size, 17)
    vol_of = {s: cid for cid, s in vsym.items()}

    # parameters: those events or rate rules change stay symbolic
    params: dict[str, float] = {}
    psym: dict[str, sp.Symbol] = {}
    for p in m.getListOfParameters():
        pid = p.getId()
        val = p.getValue() if p.isSetValue() else float("nan")
        if pid in ev_targets or (pid in rule_of and rule_of[pid].isRate()):
            psym[pid] = sp.Symbol(f"P_{pid}")
            names[pid] = psym[pid]
            params[pid] = val
        else:
            names[pid] = sp.Float(val, 17)
    # clocks: a parameter whose rate rule is a constant r is p = q + r t, q changed only by events
    # (p := e becomes q := e - r t). Never fold an assignment rule's initial value as a constant.
    clock: dict[str, sp.Expr] = {}
    clock_names = {k: v for k, v in names.items() if k not in rule_of or not rule_of[k].isAssignment()}
    for pid in list(psym):
        r = rule_of.get(pid)
        if r is None or not r.isRate():
            continue
        if m.getParameter(pid).getConstant() or not math.isfinite(params[pid]):
            unsupported.append(Unsupported(f"rate rule for parameter {pid}", "needs a mutable, initialized parameter"))
        try:
            rate = ast_to_sympy(r.getMath(), clock_names)
        except (KeyError, NotImplementedError):
            rate = None
        if rate is not None and rate.is_Number and rate.is_finite:
            clock[pid] = rate
            names[pid] = psym[pid] + rate * T
            warnings.append(f"parameter {pid}: rate rule d{pid}/dt = {rate} read as a clock")
    par_of = {s: pid for pid, s in psym.items()}
    ode_targets = {var for var, r in rule_of.items() if r.isRate() and var not in clock and var not in comps}

    # species
    species, x0, scomp, index, count_sym, sinfo = [], [], [], {}, {}, {}
    observable_rules = []
    continuous = set()
    for s in m.getListOfSpecies():
        sid, cid = s.getId(), s.getCompartment()
        V = names[cid]
        V0 = comps[cid].size
        if s.isSetInitialAmount():
            amount = s.getInitialAmount()
        elif s.isSetInitialConcentration():
            amount = s.getInitialConcentration() * V0
        else:
            amount = 0.0
            warnings.append(f"species {sid} has no initial value; using 0")
        count = amount * F
        r = rule_of.get(sid)
        driven = sid in ode_targets
        fixed = s.getConstant() or (s.getBoundaryCondition() and sid not in ev_targets and r is None)
        n0 = count if driven or (ode_targets and fixed) else int(round(count))
        if abs(count - n0) > 1e-6 * max(1.0, abs(count)):
            warnings.append(f"species {sid}: initial {count:.6g} molecules, rounded to {n0}")
        only = s.getHasOnlySubstanceUnits()
        scale = 1 / Ff if only else 1 / (Ff * V)
        sinfo[sid] = (only, cid)
        if r is not None and r.isAssignment():
            observable_rules.append((sid, r))
            continue
        if driven:
            continuous.add(sid)
            if s.getConstant() or not (s.isSetInitialAmount() or s.isSetInitialConcentration()):
                unsupported.append(Unsupported(f"rate rule for species {sid}", "needs a mutable, initialized species"))
        elif fixed:
            names[sid] = sp.Float(n0, 17) * scale
            continue
        sym = sp.Symbol(f"n_{sid}", nonnegative=True, integer=None if driven else True)
        index[sid] = len(species)
        count_sym[sym] = len(species)
        species.append(sid)
        x0.append(n0)
        scomp.append(cid)
        names[sid] = sym * scale

    # assignment rules on parameters (substituted), then on species (observables, substituted too)
    assigned = {var: r for var, r in rule_of.items() if r.isAssignment() and m.getParameter(var) is not None}
    # A forward reference must never substitute a parameter's initial value for its live expression.
    for var in assigned:
        del names[var]
    for var, r in assigned.items():
        try:
            names[var] = ast_to_sympy(r.getMath(), names)
        except (KeyError, NotImplementedError) as e:
            unsupported.append(Unsupported(f"assignment rule for {var}", str(e)))
    observables = []
    for sid, r in observable_rules:
        only, cid = sinfo[sid]
        try:
            val = ast_to_sympy(r.getMath(), names)
        except (KeyError, NotImplementedError) as e:
            unsupported.append(Unsupported(f"assignment rule for species {sid}", str(e)))
            continue
        names[sid] = val
        cnt = val * Ff if only else val * Ff * names[cid]
        observables.append(Observable(sid, compile_expr(sp.expand(cnt), count_sym, par_of, vol_of, T)))

    # volume laws
    for cid, vs in vsym.items():
        r = rule_of.get(cid)
        if r is None:
            if cid not in ev_targets:
                warnings.append(f"compartment {cid} is declared non-constant but nothing changes it")
            continue
        expr = ast_to_sympy(r.getMath(), names)
        got = _volume_law(expr, vs, "rate" if r.isRate() else "assignment", warnings)
        if got is None:
            unsupported.append(Unsupported(f"compartment {cid} size rule",
                                           f"{'rate' if r.isRate() else 'assignment'} rule {sp.sstr(expr)}: "
                                           "only exponential, linear or a function of time"))
            continue
        comps[cid].law, v0 = got
        if v0 is not None and abs(v0 - comps[cid].size) > 1e-9 * max(1.0, v0):
            warnings.append(f"compartment {cid}: size {comps[cid].size:g} replaced by the rule's V(0) = {v0:g}")
            comps[cid].size = v0

    # Simultaneous derivatives read the same state. At fixed V a rule in concentration units
    # gives dN/dt = F V dC/dt. Changing volumes need a dilution term, so refuse that combination.
    rate_rules: list[RateRule] = []
    for var, r in rule_of.items():
        if var not in ode_targets:
            continue
        if var in continuous:
            only, cid = sinfo[var]
            if not only and comps[cid].varies:
                unsupported.append(Unsupported(f"rate rule for species {var}", "concentration in a varying volume"))
            target, key, factor = "species", str(index[var]), Ff if only else Ff * names[cid]
        elif var in psym:
            target, key, factor = "parameter", var, 1
        else:
            unsupported.append(Unsupported(f"rate rule for {var}", "unknown or unsupported target"))
            continue
        try:
            expr = factor * ast_to_sympy(r.getMath(), names)
            code = compile_expr(expr, count_sym, par_of, vol_of, T)
        except (KeyError, NotImplementedError) as e:
            unsupported.append(Unsupported(f"rate rule for {target} {var}", str(e)))
            continue
        rate_rules.append(RateRule(target, key, code))

    # reactions
    continuous_symbols = {sym for sym, i in count_sym.items() if species[i] in continuous}
    scale_syms = set(vsym.values()) | set(psym.values())
    skey = lambda s: f"V:{vol_of[s]}" if s in vol_of else f"P:{par_of[s]}"
    reactions: list[Reaction] = []
    laws: dict[str, sp.Expr] = {}
    for r in m.getListOfReactions():
        rid = r.getId()
        net: dict[int, int] = defaultdict(int)
        stoich_ok, react_st = True, {}
        for sign, lst in ((-1, r.getListOfReactants()), (1, r.getListOfProducts())):
            for ref in lst:
                sid = ref.getSpecies()
                if sid in continuous:
                    if not m.getSpecies(sid).getBoundaryCondition():
                        unsupported.append(Unsupported(f"reaction {rid}", f"non-boundary rate rule species {sid}"))
                    continue                     # boundary species are read by the law but never jump
                st = ref.getStoichiometry() if ref.isSetStoichiometry() else 1.0
                if (doc.getLevel() < 3 and ref.isSetStoichiometryMath()) or (ref.getId() and ref.getId() in rule_of) \
                        or not float(st).is_integer():
                    stoich_ok = False
                    continue
                if sign < 0:
                    react_st[sid] = react_st.get(sid, 0) + int(st)
                if sid in index:
                    net[index[sid]] += sign * int(st)
        net = {k: v for k, v in net.items() if v}
        if r.isSetCompartment():
            rcomp = r.getCompartment()
        else:
            refs = list(r.getListOfReactants()) + list(r.getListOfProducts())
            rcomp = sinfo[refs[0].getSpecies()][1] if refs else next(iter(comps))
        if not stoich_ok:
            unsupported.append(Unsupported(f"reaction {rid}", "variable or non-integer stoichiometry"))
            continue
        kl = r.getKineticLaw()
        if kl is None:
            warnings.append(f"reaction {rid} has no kinetic law; it never fires")
            continue
        local = dict(names)
        for p in (kl.getListOfLocalParameters() if doc.getLevel() >= 3 else kl.getListOfParameters()):
            local[p.getId()] = sp.Float(p.getValue(), 17)
        try:
            law = ast_to_sympy(kl.getMath(), local)
        except (KeyError, NotImplementedError) as e:
            unsupported.append(Unsupported(f"reaction {rid}", f"rate law: {e}"))
            continue
        a = sp.expand(law * Ff)
        if convention == "copasi":
            corr = sp.Integer(1)
            for sid, m_ in react_st.items():
                if m_ >= 2 and sid in index:
                    n_ = next(s for s, i in count_sym.items() if i == index[sid])
                    corr *= sp.Mul(*[(n_ - j) / n_ for j in range(1, m_)])
            if corr != 1:
                a = sp.expand(sp.cancel(a * corr))
        laws[rid] = a
        stray = a.free_symbols - set(count_sym) - scale_syms - {T}
        if stray:
            unsupported.append(Unsupported(f"reaction {rid}", "undefined symbols " + ", ".join(sorted(map(str, stray)))))
            continue

        def program(kind: str, note: str = "") -> None:
            try:
                code = compile_expr(a, count_sym, par_of, vol_of, T)
            except NotImplementedError as e:
                unsupported.append(Unsupported(f"reaction {rid}", f"rate law: {e}"))
                return
            reactions.append(Reaction(rid, net, Program(kind, code), rcomp, note))

        if a.free_symbols & continuous_symbols:
            # A fractional state is never an integer argument of C(n,k).
            # Preserve the usual falling-factorial correction on discrete reactants only.
            discrete = [s for s in count_sym if s not in continuous_symbols and a.has(s)]
            if not literal and discrete and a.is_polynomial(*discrete):
                monomials = sp.Poly(a, *discrete).terms()
                powers = tuple(react_st.get(species[count_sym[s]], 0) for s in discrete)
                if len(monomials) == 1 and monomials[0][0] == powers and max(powers) >= 2:
                    a = monomials[0][1] * sp.Mul(*(sp.ff(s, k) for s, k in zip(discrete, powers)))
                    warnings.append(f"reaction {rid}: deterministic form read as mass action (falling factorial)")
            program("time" if a.has(T) else "general", "reads a continuous rate rule species")
            continue
        if a.has(T):
            program("time")
            continue
        used = sorted((s for s in count_sym if a.has(s)), key=lambda s: count_sym[s])
        poly = None
        if a.is_polynomial(*used) if used else True:
            poly = sp.Poly(a, *used) if used else None
        if poly is None and used:
            num, den = sp.fraction(sp.together(a))
            rational = bool(den.free_symbols & set(used)) and num.is_polynomial(*used) and den.is_polynomial(*used)
            program("rational" if rational else "general")
            continue
        raw = poly.terms() if poly is not None else [((), a)]
        terms: dict[tuple, float] = defaultdict(float)     # (falling exps, scale monomial) -> coefficient
        ok = True
        det = None
        if poly is not None and len(raw) == 1 and not literal:
            (e1, _), = raw
            want = tuple(react_st.get(str(s)[2:], 0) for s in used)
            if e1 == want and any(e >= 2 for e in e1):
                det = e1
        for exps, coef in raw:
            mono = _monomial(coef, scale_syms)
            if mono is None:
                ok = False
                break
            c0, pw = mono
            key_sc = tuple(sorted((skey(s), e) for s, e in pw.items()))
            if det is not None:
                terms[(tuple(exps), key_sc)] += c0
                continue
            parts = [[(k, s) for k, s in enumerate(_stirling2(e)) if s] for e in exps]

            def rec(i, ks, w):
                if i == len(parts):
                    terms[(ks, key_sc)] += c0 * w
                    return
                for k, s in parts[i]:
                    rec(i + 1, ks + (k,), w * s)
            rec(0, (), 1)
        if not ok:
            program("general", "coefficients are not products of volume and parameter powers")
            continue
        # the power -> falling-factorial conversion leaves float residues (A(A-1)(A-2)/6 in floats gives
        # ~1e-20 lower-order terms); drop terms below 1e-12 of the largest so they cannot turn a law
        # into one "with negative terms"
        big = max((abs(v) for v in terms.values()), default=0.0)
        terms = {k: v for k, v in terms.items() if abs(v) > 1e-12 * big}
        neg = any(v < 0 for v in terms.values())
        if neg and not r.getReversible():
            program("negative-terms", "the propensity can go negative")
            continue
        if det is not None:
            warnings.append(f"reaction {rid}: deterministic form read as mass action (falling factorial)")
        n_ch = 0
        for (ks, sc), b in sorted(terms.items(), key=lambda kv: (kv[1] < 0, kv[0])):
            pat = {count_sym[s]: k for s, k in zip(used, ks) if k}
            c = abs(b) * math.prod(math.factorial(k) for k in pat.values())
            sign = 1 if b > 0 else -1
            n_ch += 1
            rid_j = rid if (sign > 0 and n_ch == 1) else (rid + "_rev" if sign < 0 else f"{rid}_{n_ch}")
            if sign < 0 and any(x.id == rid_j for x in reactions):
                rid_j = f"{rid}_rev{n_ch}"
            reactions.append(Reaction(rid_j, {i: sign * d for i, d in net.items()},
                                      MassAction(c, pat, dict(sc)), rcomp))

    # events
    events: list[Event] = []
    for e in m.getListOfEvents():
        eid = e.getId() or f"event{len(events) + 1}"
        if e.isSetDelay():
            unsupported.append(Unsupported(f"event {eid}", "delayed events"))
            continue
        if e.isSetPriority():
            warnings.append(f"event {eid}: priority ignored (simultaneous events fire in document order)")
        trig_el = e.getTrigger()
        try:
            trig = ast_to_sympy(trig_el.getMath(), names)
        except (KeyError, NotImplementedError) as err:
            unsupported.append(Unsupported(f"event {eid}", f"trigger: {err}"))
            continue
        persistent = trig_el.getPersistent() if doc.getLevel() >= 3 else True
        initial = trig_el.getInitialValue() if doc.getLevel() >= 3 else True
        asg_math = {}
        try:
            for a_ in e.getListOfEventAssignments():
                asg_math[a_.getVariable()] = ast_to_sympy(a_.getMath(), names, draws=True)
        except (KeyError, NotImplementedError) as err:
            unsupported.append(Unsupported(f"event {eid}", f"assignment: {err}"))
            continue
        # cell division: V_c >= threshold resets V_c and halves the compartment's species
        div = _division(trig, asg_math, vsym, names, index, scomp, sinfo)
        if div is not None:
            cid, at, reset = div
            comps[cid].division = Division(at, reset, note=f"from event {eid}: SBML's deterministic halving "
                                                           "replaced by exact binomial partitioning")
            warnings.append(f"event {eid} read as division of {cid} at V = {at:g} (binomial partitioning)")
            continue
        assigns = []
        bad = None
        for var, val in asg_math.items():
            if var in index:
                only, cid = sinfo[var]
                cnt = val * Ff if only else val * Ff * names[cid]
                assigns.append(Assignment("species", str(index[var]),
                                          compile_expr(sp.expand(cnt), count_sym, par_of, vol_of, T)))
            elif var in psym:
                if var in clock:
                    val = val - clock[var] * T
                assigns.append(Assignment("parameter", var, compile_expr(val, count_sym, par_of, vol_of, T)))
            elif var in vsym:
                assigns.append(Assignment("compartment", var, compile_expr(val, count_sym, par_of, vol_of, T)))
            else:
                bad = var
        if bad is not None:
            unsupported.append(Unsupported(f"event {eid}", f"assigns {bad}, which is neither a species, a "
                                                            "parameter nor a compartment"))
            continue
        t0 = _time_trigger(trig)
        trigger = {"time": t0} if t0 is not None else \
            {"state": compile_expr(trig, count_sym, par_of, vol_of, T)}
        events.append(Event(eid, trigger, assigns, persistent, initial))

    ir = ModelIR(name, species, x0, reactions, scomp, list(comps.values()), params, events, observables,
                 unsupported, warnings, F, rate_rules=rate_rules)
    # for checks only (not serialised): each reaction's propensity as sympy, and its symbols
    ir.laws, ir.symbols = laws, (count_sym, par_of, vol_of)
    return ir


def _division(trig, asg, vsym, names, index, scomp, sinfo):
    """(compartment, V at division, V after) if the event is a division, else None."""
    if not isinstance(trig, (sp.GreaterThan, sp.StrictGreaterThan)):
        return None
    lhs, rhs = trig.lhs, trig.rhs
    cid = next((c for c, s in vsym.items() if lhs == s), None)
    at = _const(rhs)
    if cid is None or at is None or cid not in asg:
        return None
    reset = _const(asg[cid])
    if reset is None or not 0 < reset < at:
        return None
    inside = [sid for sid in index if scomp[index[sid]] == cid]
    if set(asg) - {cid} != set(inside) or not inside:
        return None
    for sid in inside:
        cur = names[sid]
        val = asg[sid]
        if isinstance(val, (sp.floor, sp.ceiling)):
            val = val.args[0]
        # the count after the event over the count before must be 1/2. Amounts: val / cur. Concentrations:
        # count = [X] F V, so the ratio is (val / cur) * reset / V_old, with V_old = at at the trigger.
        q = sp.simplify(val / cur)
        if not sinfo[sid][0]:
            q = sp.simplify(q * reset / vsym[cid]).subs(vsym[cid], at)
        qv = _const(q)
        if qv is None or abs(qv - 0.5) > 1e-12:
            return None
    return cid, at, reset


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sbml")
    ap.add_argument("--substance-units", choices=("declared", "item", "mole"), default="declared")
    ap.add_argument("--convention", choices=CONVENTIONS, default="default")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    ir = import_ir(a.sbml, a.substance_units, a.convention)
    print(ir.summary())
    for w in ir.warnings:
        print(f"  warning: {w}")
    if a.json:
        a.json.write_text(json.dumps(ir.to_json(), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
