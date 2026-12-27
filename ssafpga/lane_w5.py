"""Model IR v2 -> a lane in timeline mode (docs/board_tier1.md §2): rate constants per window, the
window schedule, the grid and the ARM's actions at pauses.

    cm, tl, grid = compile_tl(ir, T, times)       # or refuse(ir, times) -> reason or None

What it covers (anything else is refused, with the reason):
- mass action of order <= 2 with at most two reactant species, scaled by compartment volumes and
  by parameters that time events change;
- volume laws constant, exponential or linear, divisions at a volume threshold (deterministic
  times, so every slot shares the schedule);
- time events assigning parameters (values that do not read species: folded into the windows)
  and species (an ARM action, whitelist codes; parameters, volumes and t folded in as constants).
- grid observables of counts, fixed parameters and constant volumes.
- one nonnegative affine-in-time source and one count threshold with species assignments.
- with `tables` > 0 (an image whose lanes have that many rate-table slots, docs/rational_lane.md): as many
  reactions whose law is a function of ONE species count (Hill, Michaelis-Menten, ...) and of constants.
  They become reactions 0, 1, ... of the lane. Counts that never change are constants. Every table is checked
  against its law at all 2^17 counts, and a reaction may only consume what its law reads (else a count could
  pass zero).
- with `sums` too (an image of revision 5): laws of the form F g(a x + b y), F a constant, a constant times a
  count, or a second table, also when a changing volume or parameter scales them (ssafpga/table_laws.py).

Windows end at every division and time event and split each growth segment into steps of at most
`eps` relative volume change. A window's constant for reaction j is c_j times the window average
of its volume factor (8-point Gauss-Legendre) times its parameter factor. Times follow hybrid.c:
divisions, then time events, then the grid record at one time; a division exactly at T is not
applied; time events at T are; the grid point at 0 is the initial state (before events at 0, which
are applied to the initial counts here).
"""
from __future__ import annotations

import json
import math
import sys
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np

from . import config

for _p in (config.ROOT / "stage1", config.ROOT / "compiler"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import ir as I  # noqa: E402
from ssa_model.arm_w5 import OP, Assign, Divide, evaluate, to_count  # noqa: E402
from ssa_model.lane_a import NEVER, STATE_PAUSE, CompiledModel, LaneConfig, Timeline  # noqa: E402

WMAX = 512                     # windows per lane (the table depth)
OK_FEATURES = {"mass_action", "parameter_scales", "volume_exponential", "volume_linear", "division", "time_event",
               "observables", "state_event", "time_dependent"}
TABLES, TABLE_LAWS = 6, frozenset({"rational", "general_law"})   # rate tables per lane of a 55A4 image; what they hold
TABLE_TOL = 1e-5               # largest relative error of a table at any count (an ordinary constant is rounded by up to 7.6e-6)
_GL_X, _GL_W = np.polynomial.legendre.leggauss(8)
_WHITE = {"+": OP["+"], "-": OP["-"], "*": OP["*"], "/": OP["/"], "neg": OP["neg"], "abs": OP["abs"],
          "floor": OP["floor"], "ceil": OP["ceil"], "<": OP["<"], "<=": OP["<="], ">": OP[">"], ">=": OP[">="],
          "==": OP["=="], "!=": OP["!="], "not": OP["not"]}


class Refused(ValueError):
    pass


@dataclass
class Grid:
    """How the problem's output grid maps onto the lane: `zero` if it starts at t = 0 (that point is
    the initial state, filled in on the PC), `inner` grid points strictly inside (0, T) on the lane,
    then T (the FINAL record)."""
    zero: bool
    inner: int
    initial_obs: tuple[float, ...] = ()


def ft_of(T: float, cfg: LaneConfig) -> int:
    return cfg.Ft if cfg.Ft is not None else 62 - max(1, math.ceil(math.log2(T + 1)))


# ---- volumes ------------------------------------------------------------------------------------
def _tau_c(c: I.Compartment, v: float) -> float:
    if c.law.kind == "exponential":
        return math.log(v / c.size) / c.law.rate
    return (v - c.size) / c.law.rate


def _vol(c: I.Compartment, tau: float) -> float:
    if c.law.kind == "exponential":
        return c.size * math.exp(c.law.rate * tau)
    if c.law.kind == "linear":
        return c.size + c.law.rate * tau
    return c.size


def _cycles(c: I.Compartment, T: float) -> list[tuple[float, float, float]]:
    """(start, end, time base) of each growth segment of c in [0, T]: V = law(t - base)."""
    if c.law.kind == "constant" or c.law.rate == 0:
        return [(0.0, T, 0.0)]
    if c.division is None or c.division.at <= 0:
        return [(0.0, T, 0.0)]
    out, base, start = [], 0.0, 0.0
    while True:
        td = base + _tau_c(c, c.division.at)
        if td <= start:
            raise Refused(f"compartment {c.id} divides at once (its volume starts at the threshold)")
        if td >= T:                                   # a division at exactly T is not applied (hybrid.c)
            out.append((start, T, base))
            return out
        out.append((start, td, base))
        base, start = td - _tau_c(c, c.division.reset), td
        if len(out) > 100000:
            raise Refused("too many divisions")


def _seg_at(segs, t: float):
    """The segment holding t (the later one at a boundary: after a division)."""
    for s in reversed(segs):
        if t >= s[0]:
            return s
    return segs[0]


# ---- codes --------------------------------------------------------------------------------------
def _fold(code: list, t: float, vol: dict, par: dict) -> list[tuple[int, float]]:
    """An IR stack program -> a whitelist code: parameters, volumes and t become constants, and any
    part that reads no species (even through exp, log, ^ ...) is evaluated here."""
    st: list = []                                   # ("k", value) or ("c", ops)
    for op in code:
        o = op[0]
        if o == "n":
            st.append(("c", [(OP["count"], float(op[1]))]))
        elif o in ("c", "p", "V", "t"):
            v = op[1] if o == "c" else par[op[1]] if o == "p" else vol[op[1]] if o == "V" else t
            st.append(("k", float(v)))
        elif o in I._BIN:
            b, a = st.pop(), st.pop()
            if a[0] == "k" and b[0] == "k":
                st.append(("k", float(I._BIN[o](a[1], b[1]))))
            elif o in _WHITE:
                st.append(("c", _ops(a) + _ops(b) + [(_WHITE[o], 0.0)]))
            elif o == "^" and b[0] == "k" and b[1] in (2.0, 3.0, 4.0):
                st.append(("c", _ops(a) * int(b[1]) + [(OP["*"], 0.0)] * (int(b[1]) - 1)))
            else:
                raise Refused(f"an event assignment applies {o} to counts (the ARM's evaluator takes basic operations)")
        elif o in I._UN:
            a = st.pop()
            if a[0] == "k":
                st.append(("k", float(I._UN[o](a[1]))))
            elif o in _WHITE:
                st.append(("c", _ops(a) + [(_WHITE[o], 0.0)]))
            else:
                raise Refused(f"an event assignment applies {o} to counts")
        elif o in ("and", "or", "pw"):
            k = op[1]
            n = k if o != "pw" else 2 * k + 1
            args = st[-n:]
            del st[-n:]
            if all(a[0] == "k" for a in args):
                st.append(("k", float(I.run([["c", a[1]] for a in args] + [op], [], t, vol, par))))
            else:
                ops = [x for a in args for x in _ops(a)]
                st.append(("c", ops + [(OP[o], float(k))]))
        else:
            raise Refused(f"an event assignment uses {o}")
    if len(st) != 1:
        raise Refused("malformed event assignment")
    return _ops(st[0])


def _ops(e) -> list:
    return [(OP["const"], e[1])] if e[0] == "k" else e[1]


def _static_codes(ir, expressions, label):
    """ARM programs shared across time. Fold only invariants."""
    changing = {a.id for e in ir.events for a in e.assignments if a.target == "parameter"}
    fixed = {c.id: c.size for c in ir.compartments if c.law.kind == "constant"}
    codes = []
    for o in expressions:
        rd = I.reads(o.code)
        if rd["t"] or rd["V"] - fixed.keys() or rd["p"] & changing or rd["draw"]:
            raise Refused(f"{label} {o.id} requires time, draws or changing parameters or volumes")
        try:
            code = _fold(o.code, 0.0, fixed, ir.parameters)
        except (ArithmeticError, ValueError, KeyError, IndexError, TypeError) as exc:
            raise Refused(f"{label} {o.id}: {exc}") from exc
        depth = 0
        for op, arg in code:
            if not math.isfinite(arg) or (op == OP["count"] and not (arg.is_integer() and 0 <= arg < len(ir.species))):
                raise Refused(f"{label} {o.id} has an invalid argument")
            if op in (OP["const"], OP["count"]):
                depth += 1
            elif op in (OP["and"], OP["or"], OP["pw"]):
                if arg < 1 or not arg.is_integer():
                    raise Refused(f"{label} {o.id} has an invalid arity")
                depth -= 2 * int(arg) if op == OP["pw"] else int(arg) - 1
            elif 2 <= op <= 5 or 10 <= op <= 15:
                depth -= 1
            if not 1 <= depth <= 64:
                raise Refused(f"{label} {o.id} exceeds the ARM stack or has missing operands")
        if depth != 1:
            raise Refused(f"{label} {o.id} has an invalid final stack depth")
        codes.append(code)
    return codes


def _affine(code):
    """Prove an affine rate by propagating (intercept, slope) on the IR stack."""
    st = []
    for op in code:
        k = op[0]
        if k == "t":
            st.append((0., 1.))
        elif k == "c":
            st.append((float(op[1]), 0.))
        elif k == "neg":
            a, b = st.pop()
            st.append((-a, -b))
        elif k in ("+", "-", "*", "/"):
            (c, d), (a, b) = st.pop(), st.pop()
            if k == "+":
                st.append((a+c, b+d))
            elif k == "-":
                st.append((a-c, b-d))
            elif k == "*" and not (b and d):
                st.append((a*c, a*d+b*c))
            elif k == "/" and not d and c:
                st.append((a/c, b/c))
            else:
                raise Refused("forcing must be affine in time")
        else:
            raise Refused("forcing requires an affine source with literal coefficients")
    if len(st) != 1:
        raise Refused("invalid forcing expression")
    return st[0]


def _constant_species(ir) -> dict[int, float]:
    """Species whose count never changes: no reaction, event or division touches them."""
    moved = {i for r in ir.reactions for i, d in r.net.items() if d}
    moved |= {int(a.id) for e in ir.events for a in e.assignments if a.target == "species"}
    for c in ir.compartments:
        if c.division:
            moved |= {i for i, s in enumerate(ir.species_compartment) if s == c.id and i not in c.division.keep}
    return {i: float(x) for i, x in enumerate(ir.x0) if i not in moved}


def _shape_states(ir, T: float, r) -> list:
    """(volumes, parameters) that reaction r's law can see in [0, T]: at the start and end of every growth
    segment and after every time event. Values in between lie between these."""
    rd = I.reads(r.prop.code)
    comps = {c.id: c for c in ir.compartments}
    segs = {c: _cycles(comps[c], T) for c in comps}
    par, steps = dict(ir.parameters), [(0.0, dict(ir.parameters))]
    for e in sorted((e for e in ir.events if "time" in e.trigger), key=lambda e: e.trigger["time"]):
        te = float(e.trigger["time"])
        if te > T:
            continue
        vol = {c: _vol(comps[c], te - _seg_at(segs[c], te)[2]) for c in comps}
        new = {a.id: float(I.run(a.code, [], te, vol, par)) for a in e.assignments if a.target == "parameter"}
        if new:
            par.update(new)
            steps = [(0.0, dict(par))] if te <= 0 else [*steps, (te, dict(par))]
    times = {0.0, T, *(t for t, _ in steps)}
    for c in rd["V"]:
        times |= {t for a, b, _ in segs[c] for t in (a, b)}
    out = []
    for t in sorted(times):
        p = [q for u, q in steps if u <= t][-1]
        for side in (0, 1):                              # a division: just before and just after
            v = {}
            for c in sorted(rd["V"]):
                ss = segs[c]
                s = next((s for s in ss if s[0] < t <= s[1]), ss[0]) if side else _seg_at(ss, t)
                v[c] = _vol(comps[c], t - s[2])
            s = [v, {k: p[k] for k in sorted(rd["p"])}]
            if s not in out:
                out.append(s)
    return out


class _One:
    """A law of one count whose shape never changes, as revision 4's lanes read it."""
    def __init__(self, i):
        from ssa_model.rate_table import Arg
        self.args = [Arg(i)]

    def window(self, state):
        from ssa_model.rate_table import W_ONE
        return 1.0, [(W_ONE, 0)]


def _general_law(ir, r, T):
    """The law on tables of revision 5 (table_laws.Law); Refused with the reason."""
    from . import table_laws
    rd, still = I.reads(r.prop.code), _constant_species(ir)
    who = f"reaction {r.id}: its rate law "
    if rd["t"] or rd["draw"]:
        raise Refused(who + "reads the time or a random draw besides counts")
    if rd["p"] - ir.parameters.keys():
        raise Refused(who + "reads an unknown parameter")
    code = [["c", still[o[1]]] if o[0] == "n" and o[1] in still else list(o) for o in r.prop.code]
    free = sorted(rd["n"] - still.keys())
    if not free:
        raise Refused(who + "reads no changing count, but a volume or parameter that changes")
    try:
        return table_laws.law(code, free, {s: -d for s, d in r.net.items() if d < 0}, _shape_states(ir, T, r))
    except table_laws.NoForm as e:
        raise Refused(who + str(e)) from None


def _one_count_law(ir, r):
    """(species, code) of a law of one changing count, everything else folded into constants; species is None
    when the law is a constant. Refused, with the reason, if a table cannot hold it."""
    rd = I.reads(r.prop.code)
    fixed = {c.id: c.size for c in ir.compartments if not c.varies}
    changing = {a.id for e in ir.events for a in e.assignments if a.target == "parameter"}
    still = _constant_species(ir)
    free = sorted(rd["n"] - still.keys())
    who = f"reaction {r.id}: its rate law "
    if rd["t"] or rd["draw"]:
        raise Refused(who + "reads the time or a random draw besides counts")
    if rd["V"] - fixed.keys():
        raise Refused(who + "reads a volume that changes")
    if rd["p"] & changing or rd["p"] - ir.parameters.keys():
        raise Refused(who + "reads a parameter that an event changes")
    if len(free) > 1:
        raise Refused(who + "reads several changing counts (" + ", ".join(ir.species[i] for i in free)
                      + "); a rate table holds a law of one")
    code = [["c", still[o[1]]] if o[0] == "n" and o[1] in still else ["c", float(fixed[o[1]])] if o[0] == "V"
            else ["c", float(ir.parameters[o[1]])] if o[0] == "p" else ["n", 0] if o[0] == "n" else list(o)
            for o in r.prop.code]
    return (free[0] if free else None), code


_NP = {"+": np.add, "-": np.subtract, "*": np.multiply, "/": np.divide, "^": np.power, "<": np.less, "<=": np.less_equal,
       ">": np.greater, ">=": np.greater_equal, "==": np.equal, "!=": np.not_equal, "neg": np.negative, "exp": np.exp,
       "log": np.log, "sin": np.sin, "cos": np.cos, "tan": np.tan, "tanh": np.tanh, "abs": np.abs, "floor": np.floor,
       "ceil": np.ceil, "not": lambda a: a == 0}


def _all_counts(code) -> np.ndarray:
    """The law at every count a lane can hold (ir.run, vectorized)."""
    x, st = np.arange(1 << 17, dtype=float), []
    with np.errstate(all="ignore"):
        for op in code:
            o = op[0]
            if o in ("n", "c"):
                st.append(x if o == "n" else np.float64(op[1]))
            elif o in ("and", "or"):
                a = [st.pop() != 0 for _ in range(op[1])]
                st.append(np.asarray((np.logical_and if o == "and" else np.logical_or).reduce(np.broadcast_arrays(*a)), float))
            elif o == "pw":
                v = st[-(2 * op[1] + 1):]
                del st[-(2 * op[1] + 1):]
                out = v[-1]
                for k in reversed(range(op[1])):
                    out = np.where(v[2 * k + 1] != 0, v[2 * k], out)
                st.append(out)
            elif o in I._BIN:
                b = st.pop()
                st.append(np.asarray(_NP[o](st.pop(), b), float))
            else:
                st.append(np.asarray(_NP[o](st.pop()), float))
    return np.broadcast_to(st[0], x.shape)


@lru_cache(maxsize=256)
def _fitted(code_json: str):
    """(rate table, its largest relative error over every count, the law at counts 0 to 127), or the reason why not."""
    from ssa_model import rate_table
    code = json.loads(code_json)
    try:
        tab = rate_table.fit(lambda n: I.run(code, [n], 0.0, {}, {}))
    except (ValueError, ArithmeticError, TypeError) as e:
        return str(e)
    # fit() looks at a few counts of each segment: a jump or a spike between them must not pass unseen
    want, got = _all_counts(code), tab.values()
    err = np.abs(got - want)
    ok = err <= np.maximum(TABLE_TOL * want, 1e-30 * want.max())        # false for NaN
    if not ok.all():
        return f"a rate table does not follow the law near count {int(np.argmin(ok))}"
    live = want > 1e-30 * want.max()
    return tab, float((err[live] / want[live]).max()), want[:128].copy()


def split_tables(ir, tables: int, T: float | None = None):
    """(the IR with its tabulated reactions first, as unit-rate first-order placeholders; their tables; per
    reaction with tables its law and state, or None for the placeholder behind a law of two tables).
    T: the end time, for a lane whose tables read weighted sums; None: tables of one count only."""
    if not tables:
        return ir, [], []
    hit, tabs, rest, laws = [], [], [], []
    for r in ir.reactions:
        if isinstance(r.prop, I.MassAction) or r.prop.kind == "time":
            rest.append(r)
            continue
        try:
            one = _one_table(ir, r)
        except Refused as first:
            if T is None:
                raise
            try:
                law = _general_law(ir, r, T)
            except Refused as e:                          # a law of one fixed count: the first reason says more
                raise (e if _several(ir, r) else first) from None
            for k, (g, tab) in enumerate(zip(law.args, law.tables)):
                hit.append(replace(r, id=r.id if k == 0 else f"{r.id} (second table)",
                                   prop=I.MassAction(1.0 if k == 0 else 0.0, {g.a: 1}), net=r.net if k == 0 else {}))
                tabs.append(tab)
                laws.append((law, r) if k == 0 else None)
            continue
        if one[0] is None:
            rest.append(one[1])
        else:
            hit.append(one[1])
            tabs.append(one[0])
            laws.append((_One(next(iter(one[1].prop.pattern))), r))
    if len(hit) > tables:
        raise Refused(f"{len(hit)} rate tables are needed for the nonlinear rate laws: the lane has {tables}")
    return replace(ir, reactions=hit + rest), tabs, laws


def _several(ir, r) -> bool:
    """Does the law read something other than one count and constants?"""
    try:
        _one_count_law(ir, r)
    except Refused:
        return True
    return False


def _one_table(ir, r):
    """(table, the reaction as a placeholder) of a law of one count; (None, a mass-action reaction) if it is constant."""
    i, code = _one_count_law(ir, r)
    eats = {s: -d for s, d in r.net.items() if d < 0}
    for s in eats:
        if s != i:                                    # nothing would stop its count at zero
            raise Refused(f"reaction {r.id} consumes {ir.species[s]}, which its rate law does not read")
    if i is None:
        c = float(I.run(code, [], 0.0, {}, {}))
        if not (math.isfinite(c) and c >= 0):
            raise Refused(f"reaction {r.id}: its rate is negative or not finite")
        return None, replace(r, prop=I.MassAction(c, {}))
    fit = _fitted(json.dumps(code))
    if isinstance(fit, str):
        raise Refused(f"reaction {r.id}: {fit}")
    tab, _, low = fit
    for x in range(min(eats.get(i, 0), 128)):
        if low[x] != 0:
            raise Refused(f"reaction {r.id} consumes {ir.species[i]} at count {x or 'zero'}")
    return tab, replace(r, prop=I.MassAction(1.0, {i: 1}))


def table_error(ir, T: float | None = None) -> float:
    """The largest relative error of the model's rate tables over all arguments."""
    out = 0.0
    for r in ir.reactions:
        if isinstance(r.prop, I.MassAction) or r.prop.kind == "time":
            continue
        try:
            i, code = _one_count_law(ir, r)
            out = max(out, 0.0 if i is None else _fitted(json.dumps(code))[1])
        except Refused:
            if T is None:
                raise
            out = max(out, _general_law(ir, r, T).error)
    return out


def lane_reactions(ir, T):
    """Lower a + bt to a constant channel and a thinned zero-based ramp.
    The optional extra channel counts against the physical reaction capacity."""
    reactions, ramp = list(ir.reactions), None
    for j, r in enumerate(ir.reactions):
        if isinstance(r.prop, I.MassAction):
            continue
        if r.prop.kind != "time" or ramp is not None:
            raise Refused("the lane accepts one affine time-dependent source")
        if any(d < 0 for d in r.net.values()):
            raise Refused("a time-only source cannot consume species")
        try:
            a, b = _affine(r.prop.code)
        except (IndexError, TypeError, OverflowError) as exc:
            raise Refused("invalid forcing program") from exc
        end = a + b*T
        if not all(map(math.isfinite, (a, end))) or min(a, end) < 0 or T <= 0:
            raise Refused("forcing must be finite and nonnegative over a positive horizon")
        base = min(a, end)
        if a == end:
            reactions[j] = replace(r, prop=I.MassAction(base, {}))
            continue
        ramp = (j, b < 0)
        reactions[j] = replace(r, prop=I.MassAction(abs(end-a), {}))
        if base > 0:
            reactions.append(replace(r, prop=I.MassAction(base, {})))
    return reactions, ramp


def _count_cut(ir, code):
    """Prove monotonicity, then find the first integer where the trigger changes.

    SBML may convert counts to concentrations or substance units before
    comparison. Evaluating the original predicate preserves floating-point
    rounding at an integer boundary, including strict versus inclusive cuts.
    """
    counts = [op[1] for op in code if op[0] == "n"]
    fixed = {c.id: c.size for c in ir.compartments if not c.varies}
    rd = I.reads(code)
    if (len(counts) != 1 or code[-1][0] not in ("<", "<=", ">", ">=") or rd["t"]
            or rd["V"] - fixed.keys() or rd["p"] - ir.parameters.keys()):
        raise Refused("a state threshold must compare one count with a constant")
    i = counts[0]
    if not 0 <= i < len(ir.species):
        raise Refused("invalid state threshold")
    # A single occurrence of the count in affine arithmetic is monotone.
    # No other events or parameter assignments are allowed on this path.
    expr = [["t"] if o[0] == "n" else ["c", fixed[o[1]]] if o[0] == "V" else
            ["c", ir.parameters[o[1]]] if o[0] == "p" else o for o in code[:-1]]
    try:
        a, b = _affine(expr + [["-"]])
    except (Refused, IndexError, TypeError, OverflowError) as exc:
        raise Refused("a state threshold must be affine in one count") from exc
    if not (math.isfinite(a) and math.isfinite(b) and b):
        raise Refused("invalid state threshold")

    def predicate(x):
        return bool(I.run(code, {i: x}, 0., fixed, ir.parameters))

    lo, hi = 0, 2**17 - 1
    below = predicate(lo)
    if predicate(hi) == below:
        raise Refused("threshold cut does not fit the 17-bit lane")
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if predicate(mid) == below:
            lo = mid
        else:
            hi = mid
    return i, hi, below


def _threshold(ir):
    events = [e for e in ir.events if "state" in e.trigger]
    if not events:
        return None, None
    if len(ir.events) != 1 or any(c.division for c in ir.compartments):
        raise Refused("one state threshold without other events or division is supported")
    e = events[0]
    trigger = _count_cut(ir, e.trigger["state"])
    if not e.assignments or any(a.target != "species" for a in e.assignments):
        raise Refused("a threshold action must assign species")
    targets = [int(a.id) for a in e.assignments]
    if len(set(targets)) != len(targets) or any(not 0 <= s < len(ir.species) for s in targets):
        raise Refused("invalid or repeated threshold assignment target")
    action = Assign(targets, _static_codes(ir, e.assignments, "threshold assignment"))
    return trigger, action


# ---- the compiler -------------------------------------------------------------------------------
def refuse(ir: I.ModelIR, times, max_size=(32, 16), tables: int = 0, sums: bool = True) -> str | None:
    try:
        ir, _, _ = split_tables(ir, tables, times[-1] if sums else None)
        _check(ir, times, max_size)
    except Refused as e:
        return str(e)
    return None


def _check(ir: I.ModelIR, times, max_size):
    miss = set(ir.features) - OK_FEATURES
    if miss:
        raise Refused("the lane does not run " + ", ".join(sorted(miss)))
    reactions, ramp = lane_reactions(ir, times[-1])
    trigger, action = _threshold(ir)
    if len(reactions) > max_size[0] or len(ir.species) > max_size[1]:
        raise Refused(f"{len(reactions)} reactions x {len(ir.species)} species: the largest lane is "
                      f"{max_size[0]} x {max_size[1]}")
    for r in reactions:
        if len(r.prop.pattern) > 2 or r.prop.order() > 2:
            raise Refused(f"reaction {r.id}: the lane takes mass action of order <= 2")
        for key in r.prop.scales:
            if key.startswith("P:") and key[2:] not in ir.parameters:
                raise Refused(f"reaction {r.id} scales by an unknown parameter {key[2:]}")
    free = ir.free_species()
    for e in ir.events:
        for a in e.assignments:
            if a.target == "compartment":
                raise Refused("an event assigns a compartment")
            if a.target == "parameter" and I.reads(a.code)["n"]:
                raise Refused(f"event {e.id} sets parameter {a.id} from counts (the lane's constants are tables)")
            if a.target == "species" and int(a.id) in free:
                raise Refused(f"event {e.id} sets species {ir.species[int(a.id)]}, which no reaction uses "
                              "(a real value; the lane holds counts)")
    inner = [t for t in times if 0 < t < times[-1]]
    if len(inner) > 1:
        d = np.diff(inner)
        if np.max(np.abs(d - d[0])) > 1e-9 * max(1.0, times[-1]):
            raise Refused("the output grid is not uniform (the lane steps one interval)")
    if len(inner) > 65535:
        raise Refused("more than 65535 grid times")
    codes = _static_codes(ir, ir.observables, "observable")
    initial = tuple(evaluate(c, ir.x0) for c in codes) if times[0] == 0 else ()
    if not all(map(math.isfinite, initial)):
        raise Refused("nonfinite observable at time zero")
    return codes, initial, reactions, ramp, trigger, action


def compile_tl(ir: I.ModelIR, T: float, times=None, eps: float = 0.01, cfg: LaneConfig | None = None,
               dseed: int = 0, max_size=(32, 16), barriers=None, tables: int = 0, sums: bool = True,
               laws_out: list | None = None) -> tuple[CompiledModel, Timeline, Grid]:
    """barriers (the voxel-slot lane, ssafpga/lane_vx.py): times in (0, T] where every slot must pause with
    no ARM action (the lane's diffusion runs there), plus a pause at 0: window 0 then has length 0.
    laws_out: a list that receives the text of the laws that the windows average (window_error.py; None if there are none)."""
    cfg = cfg or LaneConfig(count_bits=17)
    times = tuple(times or (T,))
    source = ir
    ir, tabs, laws = split_tables(ir, tables, T if sums else None)
    general = any(q and not isinstance(q[0], _One) for q in laws)        # needs weights: a lane of revision 5
    codes, initial, reactions, ramp, trigger, action = _check(ir, times, max_size)
    if (ramp or trigger) and barriers is not None:
        raise Refused("forcing and state events require a direct timeline lane")
    if ramp and cfg.Wsel != 48:
        raise Refused("linear thinning requires Wsel=48")
    if codes and barriers is not None:
        raise Refused("observables on a voxel lane")
    Ft = ft_of(T, cfg)
    one = 1 << Ft
    T_int = int(round(T * one))
    comps = {c.id: c for c in ir.compartments}
    segs = {c.id: _cycles(c, T) for c in ir.compartments}

    # parameters over time (time events with deterministic values) and pause actions
    tev = sorted([e for e in ir.events if "time" in e.trigger], key=lambda e: e.trigger["time"])   # stable
    par = dict(ir.parameters)
    x0 = list(ir.x0)
    cmax = (1 << cfg.count_bits) - 1
    if trigger:
        i, cut, below = trigger
        if cut > cmax:
            raise Refused("threshold exceeds the count precision")
        if not ir.events[0].initial_value and (x0[i] < cut) == below:
            vals = [to_count(evaluate(c, x0), cmax) for c in action.codes]
            for target, val in zip(action.targets, vals):
                x0[target] = val
    par_steps: list[tuple[float, dict]] = [(0.0, dict(par))]
    ev_at: dict[float, list] = {}

    def vols_at(t):
        return {cid: _vol(comps[cid], t - _seg_at(segs[cid], t)[2]) for cid in comps}

    for e in tev:
        te = float(e.trigger["time"])
        if te > T:
            continue
        vol = vols_at(te)
        vals = []
        for a in e.assignments:                          # values first, then assigned (hybrid.c fire)
            if a.target == "parameter":
                vals.append(("p", a.id, I.run(a.code, [], te, vol, par)))
            else:
                vals.append(("s", int(a.id), _fold(a.code, te, vol, par)))
        sp = [(s, c) for k, s, c in vals if k == "s"]
        if te <= 0:                                      # at t = 0: applied to the initial counts
            if sp:
                new = [to_count(evaluate(c, x0), cmax) for _, c in sp]
                for (s, _), v in zip(sp, new):
                    x0[s] = v
        elif sp:
            ev_at.setdefault(te, []).append(Assign([s for s, _ in sp], [c for _, c in sp]))
        for k, pid, v in vals:
            if k == "p":
                par[pid] = float(v)
        if any(k == "p" for k, _, _ in vals):
            if te <= 0:
                par_steps[0] = (0.0, dict(par))
            else:
                par_steps.append((te, dict(par)))

    # boundaries: divisions, time events, volume steps
    def fix(t):
        return min(int(round(t * one)), T_int)

    div_at: dict[int, list] = {}
    bset: set[int] = set()
    for cid, ss in segs.items():
        c = comps[cid]
        for (a, b, base) in ss:
            if c.law.kind != "constant" and c.law.rate != 0:
                va, vb = _vol(c, a - base), _vol(c, b - base)
                n = max(1, math.ceil(abs(math.log(vb / va)) / math.log1p(eps)) if c.law.kind == "exponential"
                        else math.ceil(abs(vb - va) / (min(va, vb) * eps)))
                for i in range(1, n):
                    bset.add(fix(a + (b - a) * i / n))
            if b < T:                                    # a division at b
                bset.add(fix(b))
                kept = set(c.division.keep)
                sp = [i for i, s in enumerate(ir.species_compartment) if s == cid and i not in kept]
                div_at.setdefault(fix(b), []).append(Divide(sp))
    for t in list(ev_at):
        bset.add(fix(t))
    for t, _ in par_steps[1:]:
        bset.add(fix(t))
    bar_int = {fix(t) for t in (barriers or ())}
    bset |= bar_int

    # grid on the lane: G0 + k DG for the points strictly inside (0, T); boundaries snapped onto it
    inner = [t for t in times if 0 < t < T]
    G0 = fix(inner[0]) if inner else NEVER
    DG = int(round((inner[-1] - inner[0]) * one / (len(inner) - 1))) if len(inner) > 1 else 0
    gpts = [G0 + k * DG for k in range(len(inner))]
    slack = len(inner) + 2
    snap = {}
    for b in bset:
        for g in gpts:
            if abs(b - g) <= slack and b != g:
                snap[b] = g
    if snap:
        bset = {snap.get(b, b) for b in bset}
        div_at = {snap.get(b, b): v for b, v in div_at.items()}
        bar_int = {snap.get(b, b) for b in bar_int}
    ev_int: dict[int, list] = {}
    for t, acts in ev_at.items():
        ev_int.setdefault(snap.get(fix(t), fix(t)), []).extend(acts)

    bounds = sorted(b for b in bset if 0 < b <= T_int)
    edges = [0] + bounds                                 # window w = [edges[w], edges[w+1])
    if barriers is not None:
        edges = [0] + edges                              # window 0: length 0, pauses (the barrier at t = 0)
    NW = len(edges)
    if NW > WMAX:
        if eps < 0.05:
            return compile_tl(source, T, times, min(0.05, eps * 2), cfg, dseed, max_size, barriers, tables, sums, laws_out)
        raise Refused(f"{NW} windows (divisions, events and volume steps) exceed the lane's {WMAX}")

    psteps = [(0 if ts <= 0 else snap.get(fix(ts), fix(ts)), p) for ts, p in par_steps]

    def par_at(t_int):
        cur = psteps[0][1]
        for ts, p in psteps:
            if t_int >= ts:
                cur = p
        return cur

    def factor(r: I.Reaction, a: float, b: float, a_int: int) -> float:
        p = par_at(a_int)
        f = 1.0
        for key, e in r.prop.scales.items():
            if key.startswith("P:"):
                f *= p[key[2:]] ** e
        vkeys = [(key[2:], e) for key, e in r.prop.scales.items() if key.startswith("V:")]
        if vkeys:
            if b <= a:
                ts = [a]
                wts = [1.0]
            else:
                ts = list(0.5 * (b - a) * _GL_X + 0.5 * (a + b))
                wts = list(0.5 * _GL_W)
            acc = 0.0
            for t, wt in zip(ts, wts):
                v = 1.0
                for cid, e in vkeys:
                    v *= _vol(comps[cid], t - _seg_at(segs[cid], 0.5 * (a + b))[2]) ** e
                acc += wt * v
            f *= acc
        return f

    def shape(law, r: I.Reaction, a: float, b: float, a_int: int):
        """The law's constant and weights at the window's mean volumes and its parameters."""
        rd, p = I.reads(r.prop.code), par_at(a_int)
        vol = {}
        for cid in sorted(rd["V"]):
            base = _seg_at(segs[cid], 0.5 * (a + b))[2]
            vol[cid] = float(sum(0.5 * k * _vol(comps[cid], 0.5 * (b - a) * x + 0.5 * (a + b) - base) for x, k in zip(_GL_X, _GL_W)))
        key = (r.id, *vol.values(), *(p[k] for k in sorted(rd["p"])))
        if key not in seen:
            state = (vol, {k: p[k] for k in rd["p"]})
            try:
                seen[key] = law.window(state)
                if not isinstance(law, _One):
                    check(law, {s: -d for s, d in r.net.items() if d < 0}, state, *seen[key])
            except NoForm as e:
                raise Refused(f"reaction {r.id}: its rate law {e}") from None
        return seen[key]

    if general:
        from .table_laws import NoForm, check
    seen: dict = {}
    Cw, cew, wt, D, pause, acts = [], [], [], [], [], {}
    for w in range(NW):
        a = edges[w] / one
        b = (edges[w + 1] if w + 1 < NW else T_int) / one
        C, ce, row = [], [], []
        for j, r in enumerate(reactions):
            c, bias = r.prop.c * factor(r, a, max(a, b), edges[w]), 0
            if j < len(tabs):
                bias = tabs[j].bias
                if general and laws[j]:
                    k, ws = shape(*laws[j], a, max(a, b), edges[w])
                    c, row = c * k, row + ws
                    if laws[j][0].args[0].mode == 2:            # the constant is 1, and the lane leaves it out
                        bias += tabs[j + 1].bias - (cfg.Mc - 1)
            Cj, ej = _mantissa(c, cfg.Mc)
            if j < len(tabs):
                ej -= bias
                if Cj and not -512 <= ej <= 511:
                    raise Refused(f"reaction {r.id}: rate exponent out of range")
            C.append(Cj)
            ce.append(ej)
        Cw.append(C)
        cew.append(ce)
        wt.append(row)
        D.append(edges[w + 1] - edges[w] if w + 1 < NW else NEVER)
        end = edges[w + 1] if w + 1 < NW else None
        al = (div_at.get(end, []) + ev_int.get(end, [])) if end is not None else []
        if barriers is not None and any(not isinstance(x, Divide) for x in al):
            raise Refused("species assignments by events on a voxel lane (its pauses are its barriers)")
        pause.append(bool(al) or (barriers is not None and end is not None and (w == 0 or end in bar_int)))
        if al:
            acts[w] = al

    if trigger:
        acts[STATE_PAUSE] = [action]
    reac = [tuple(sorted(r.prop.pattern.items())) for r in reactions]
    net = [sorted((i, d) for i, d in r.net.items() if d) for r in reactions]
    if laws_out is not None:
        real = {j: q[1] for j, q in enumerate(laws) if q}           # tabulated: the reaction as the model has it
        spans = [(edges[w] / one, (edges[w + 1] if w + 1 < NW else T_int) / one, par_at(edges[w])) for w in range(NW)]
        laws_out.append(_volume_laws([(j, real.get(j, r)) for j, r in enumerate(reactions) if j >= len(laws) or laws[j]], comps, segs, spans))
    cm = CompiledModel(ir.name, list(ir.species), x0, Cw[0], cew[0], reac, net, [0.0] * len(reactions), tabs,
                       [g for q in laws if q for g in q[0].args] if general else [])
    tl = Timeline(Cw, cew, D, pause, [False] * NW, G0=G0, DG=DG, GN=len(inner), WRAP0=0, actions=acts,
                  dseed=dseed, observables=codes, trigger=trigger, ramp=ramp, wt=wt if general else [])
    return cm, tl, Grid(bool(times) and times[0] <= 0, len(inner), initial)


def volume_reactions(ir) -> list[int]:
    """The reactions whose rate reads a volume that changes in time: the lane averages them over windows."""
    moving = {c.id for c in ir.compartments if c.varies}
    return [j for j, r in enumerate(ir.reactions) if moving & (
        {k[2:] for k, e in r.prop.scales.items() if k.startswith("V:") and e} if isinstance(r.prop, I.MassAction)
        else I.reads(r.prop.code)["V"])]


_LAW_OPS = ["n", "c", "p", "V", "+", "-", "*", "/", "^", "neg", "exp", "log", "sin", "cos", "tan", "tanh"]


def _volume_laws(reactions, comps, segs, spans) -> str | None:
    """LAWS.txt of lane_a.c's mode weigh: volumes and parameters of each window, then the laws that read a volume."""
    moving = {cid for cid, c in comps.items() if c.varies}
    codes = []
    for j, r in reactions:
        if isinstance(r.prop, I.MassAction):
            code = [["c", r.prop.c]]
            for i, k in r.prop.pattern.items():
                code += [["n", i], ["*"]] if k == 1 else [["n", i], ["*"], ["n", i], ["c", 1.0], ["-"], ["*"], ["c", 0.5], ["*"]]
            for key, e in r.prop.scales.items():
                code += [["V" if key[0] == "V" else "p", key[2:]], ["c", float(e)], ["^"], ["*"]]
        else:
            code = r.prop.code
        if I.reads(code)["V"] & moving:
            codes.append((j, code))
    if not codes:
        return None
    cs = sorted(set().union(*(I.reads(c)["V"] for _, c in codes)))
    ps = sorted(set().union(*(I.reads(c)["p"] for _, c in codes)))
    out = [f"{len(cs)} {len(ps)} {len(codes)} {len(spans)}"]
    for a, b, par in spans:
        row = []
        for cid in cs:
            c, base = comps[cid], _seg_at(segs[cid], 0.5 * (a + b))[2]
            row += [1, _vol(c, a - base), c.law.rate] if c.law.kind == "exponential" else \
                [0, _vol(c, a - base), c.law.rate if c.law.kind == "linear" else 0]
        out.append(" ".join(float(v).hex() for v in [*row, *(par[k] for k in ps)]))
    where = {"n": lambda v: v, "c": lambda v: v, "p": ps.index, "V": cs.index}
    for j, code in codes:
        ops = [f"{_LAW_OPS.index(o[0])} {float(where[o[0]](o[1]) if len(o) > 1 else 0).hex()}" for o in code]
        out.append(f"{j} {len(code)} " + " ".join(ops))
    return "\n".join(out) + "\n"


def _mantissa(c: float, Mc: int) -> tuple[int, int]:
    if c <= 0:
        return 0, 0
    m, e = math.frexp(c)
    Cj, ej = int(round(m * (1 << Mc))), e - Mc
    if Cj == 1 << Mc:
        Cj, ej = Cj >> 1, ej + 1
    return Cj, ej
