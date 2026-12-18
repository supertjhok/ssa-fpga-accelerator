"""Model IR v2 (docs/work_plan.md W1): what every engine is given.

A model is species with initial counts, compartments whose volume may change with time (growth,
division), reactions, events and observables. Nothing the importer reads is dropped: what no engine
can run yet is listed in `unsupported` with the reason.

Propensities come in two forms.

- MassAction: a(x) = c * prod_i C(x_i, k_i) * prod_s value(s)^e_s. The scales s are the volumes of
  compartments that change (key "V:<id>") and parameters that events change ("P:<id>"); c is the
  coefficient with every scale at 1, so for a constant model c is the canonical constant of
  stage0/bngnet.py and the tables are identical to before. Every reaction of one compartment and
  one volume exponent shares a factor: the per-(compartment, order) scale register of
  docs/supervisor_scope.md §5.
- Program: a(x, t) as a stack program (below), for rational laws (Michaelis-Menten, Hill), explicit
  time dependence, mass action of irreversible laws with negative terms, and anything else.

Stack programs. A list of ops, each a list: ["n", i] count of species i; ["c", v] constant;
["p", id] current value of a parameter; ["V", id] current volume of a compartment; ["t"] time;
binary ["+"], ["-"], ["*"], ["/"], ["^"] (pop b, pop a, push a op b); unary ["neg"], ["exp"],
["log"], ["sin"], ["cos"], ["tan"], ["tanh"], ["abs"], ["floor"], ["ceil"], ["not"];
relations ["<"], ["<="], [">"], [">="], ["=="], ["!="] and ["and", k], ["or", k] (k operands)
push 1.0 or 0.0; ["pw", k]: k (value, condition) pairs then an otherwise value, pushed in that
order, pops them all and pushes the first value whose condition is true. `run` is the reference
evaluator; the C and CUDA engines (W3, W4) and the lane's propensity programs (W5) implement it.

Volume laws give V(tau) for the time tau since the compartment's last division (or since t = 0):
constant; exponential V0 e^(g tau); linear V0 + r tau; or a program in ["t"] (absolute time, no
division). Division: when V reaches `at`, every species in the compartment is partitioned
binomially (one daughter followed) and V is set to `reset`.
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field

IR_VERSION = 2


# ---- propensities -----------------------------------------------------------------------------
@dataclass
class MassAction:
    c: float
    pattern: dict[int, int]                     # species -> k_i in C(x_i, k_i)
    scales: dict[str, float] = field(default_factory=dict)   # "V:<comp>" / "P:<param>" -> exponent
    form = "mass_action"

    def order(self) -> int:
        return sum(self.pattern.values())


@dataclass
class Program:
    kind: str                                   # rational | time | general | negative-terms
    code: list
    form = "program"


@dataclass
class Reaction:
    id: str
    net: dict[int, int]
    prop: MassAction | Program
    compartment: str = ""
    note: str = ""


@dataclass
class VolumeLaw:
    kind: str = "constant"                      # constant | exponential | linear | program
    rate: float = 0.0                           # g (1/time) or r (volume/time)
    code: list | None = None                    # kind == "program": V(t), absolute time


@dataclass
class Division:
    at: float                                   # divide when V reaches this volume
    reset: float                                # volume after division
    partition: str = "binomial"
    follow: str = "lineage"                     # one daughter per trajectory
    note: str = ""


@dataclass
class Compartment:
    id: str
    size: float
    law: VolumeLaw = field(default_factory=VolumeLaw)
    division: Division | None = None

    @property
    def varies(self) -> bool:
        return self.law.kind != "constant"


@dataclass
class Assignment:
    target: str                                 # "species" | "parameter" | "compartment"
    id: str                                     # species index (as str) or id
    code: list                                  # new value: count, parameter value, or volume


@dataclass
class Event:
    id: str
    trigger: dict                               # {"time": t0} or {"state": code}
    assignments: list[Assignment]
    persistent: bool = True
    initial_value: bool = True
    note: str = ""


@dataclass
class Observable:
    id: str
    code: list                                  # in molecule counts


@dataclass
class Unsupported:
    what: str
    why: str


@dataclass
class ModelIR:
    name: str
    species: list[str]
    x0: list[int]
    reactions: list[Reaction]
    species_compartment: list[str] = field(default_factory=list)
    compartments: list[Compartment] = field(default_factory=list)
    parameters: dict[str, float] = field(default_factory=dict)   # only those events or rules change
    events: list[Event] = field(default_factory=list)
    observables: list[Observable] = field(default_factory=list)
    unsupported: list[Unsupported] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    substance_factor: float = 1.0
    version: int = IR_VERSION

    # ---- what the model needs from an engine (work_plan.md R1-R9) ----
    @property
    def features(self) -> set[str]:
        f = set()
        for r in self.reactions:
            if isinstance(r.prop, MassAction):
                f.add("mass_action")
                if r.prop.order() > 2:
                    f.add("order3")
                if any(k.startswith("P:") for k in r.prop.scales):
                    f.add("parameter_scales")
            else:
                f.add({"rational": "rational", "time": "time_dependent"}.get(r.prop.kind, "general_law"))
        for c in self.compartments:
            if c.varies:
                f.add("volume_" + c.law.kind)
            if c.division:
                f.add("division")
        for e in self.events:
            f.add("time_event" if "time" in e.trigger else "state_event")
        if self.observables:
            f.add("observables")
        if self.unsupported:
            f.add("unsupported")
        return f

    @property
    def plain(self) -> bool:
        """Constant volumes, mass action only, no events: what every engine has always run."""
        return self.features <= {"mass_action", "order3"}

    def max_order(self) -> int:
        return max((r.prop.order() for r in self.reactions if isinstance(r.prop, MassAction)), default=0)

    def compartment(self, cid: str) -> Compartment:
        return next(c for c in self.compartments if c.id == cid)

    # ---- reference evaluation ----
    def volume(self, cid: str, tau: float, t: float | None = None) -> float:
        c = self.compartment(cid)
        L = c.law
        if L.kind == "constant":
            return c.size
        if L.kind == "exponential":
            return c.size * math.exp(L.rate * tau)
        if L.kind == "linear":
            return c.size + L.rate * tau
        return run(L.code, [], t if t is not None else tau, {}, self.parameters)

    def propensity(self, j: int, x, t: float = 0.0, vol: dict | None = None, par: dict | None = None) -> float:
        vol = vol or {c.id: c.size for c in self.compartments}
        par = {**self.parameters, **(par or {})}
        p = self.reactions[j].prop
        if isinstance(p, MassAction):
            a = p.c
            for i, k in p.pattern.items():
                a *= math.comb(int(x[i]), k)
            for s, e in p.scales.items():
                kind, sid = s.split(":", 1)
                a *= (vol[sid] if kind == "V" else par[sid]) ** e
            return a
        return run(p.code, x, t, vol, par)

    # ---- serialisation ----
    def to_json(self) -> dict:
        d = asdict(self)
        for r, rd in zip(self.reactions, d["reactions"]):
            rd["prop"]["form"] = r.prop.form
        return d

    def dumps(self) -> str:
        return json.dumps(self.to_json())

    @classmethod
    def from_json(cls, d: dict) -> "ModelIR":
        if d.get("version") != IR_VERSION:
            raise ValueError(f"IR version {d.get('version')}, expected {IR_VERSION}")
        ikey = lambda m: {int(k): v for k, v in m.items()}
        rx = []
        for r in d["reactions"]:
            p = dict(r["prop"])
            form = p.pop("form")
            prop = MassAction(p["c"], ikey(p["pattern"]), p.get("scales", {})) if form == "mass_action" \
                else Program(p["kind"], p["code"])
            rx.append(Reaction(r["id"], ikey(r["net"]), prop, r.get("compartment", ""), r.get("note", "")))
        comps = [Compartment(c["id"], c["size"], VolumeLaw(**c["law"]),
                             Division(**c["division"]) if c.get("division") else None) for c in d["compartments"]]
        evs = [Event(e["id"], e["trigger"], [Assignment(**a) for a in e["assignments"]], e.get("persistent", True),
                     e.get("initial_value", True), e.get("note", "")) for e in d["events"]]
        return cls(d["name"], d["species"], d["x0"], rx, d["species_compartment"], comps, d["parameters"], evs,
                   [Observable(**o) for o in d["observables"]], [Unsupported(**u) for u in d["unsupported"]],
                   d["warnings"], d["substance_factor"])

    def summary(self) -> str:
        L = [f"IR v{self.version} {self.name}: {len(self.species)} species, {len(self.reactions)} reactions, "
             f"{len(self.compartments)} compartments, {len(self.events)} events; features: "
             + ", ".join(sorted(self.features))]
        for c in self.compartments:
            if c.varies or c.division:
                law = c.law.kind + (f" (rate {c.law.rate:g})" if c.law.kind in ("exponential", "linear") else "")
                div = f"; divides at V = {c.division.at:g} to {c.division.reset:g} ({c.division.partition})" \
                    if c.division else ""
                L.append(f"  compartment {c.id}: V0 = {c.size:g}, {law}{div}")
        for r in self.reactions:
            if isinstance(r.prop, Program):
                L.append(f"  reaction {r.id}: {r.prop.kind} law (program of {len(r.prop.code)} ops)")
            elif r.prop.scales:
                L.append(f"  reaction {r.id}: mass action x " + " ".join(f"{s}^{e:g}" for s, e in r.prop.scales.items()))
        for e in self.events:
            trig = f"t >= {e.trigger['time']:g}" if "time" in e.trigger else "state condition"
            L.append(f"  event {e.id}: {trig}, sets " + ", ".join(
                (self.species[int(a.id)] if a.target == "species" else a.id) for a in e.assignments))
        L += [f"  observable {o.id}" for o in self.observables]
        L += [f"  UNSUPPORTED {u.what}: {u.why}" for u in self.unsupported]
        return "\n".join(L)


# ---- conversion of a mass-action network (stage0 bngnet.Network) -----------------------------------
def from_network(net, compartment: str = "cell", size: float = 1.0) -> ModelIR:
    """A .net model: one constant compartment, mass action. Identical c to the network's."""
    rx = [Reaction(r.name or f"R{j + 1}", r.net(), MassAction(r.c, dict(r.reactants)), compartment)
          for j, r in enumerate(net.reactions)]
    return ModelIR(net.name, list(net.species), list(net.x0), rx, [compartment] * len(net.species),
                   [Compartment(compartment, size)])


def with_growth(ir: ModelIR, g: float, divide_at: float | None = 2.0, compartment: str | None = None) -> ModelIR:
    """Exponential growth V0 e^(g tau) of one compartment (the only one by default), with binomial
    division when V reaches divide_at x V0 (None: no division). Mass-action reactions in it get the
    physical volume factor V^(1 - order) relative to V0: production grows with V, first order is
    unchanged, bimolecular is diluted. Returns a new IR; c stays the value at V0."""
    d = ModelIR.from_json(ir.to_json())
    cid = compartment or d.compartments[0].id
    comp = d.compartment(cid)
    comp.law = VolumeLaw("exponential", g)
    comp.division = Division(divide_at * comp.size, comp.size) if divide_at else None
    for r in d.reactions:
        if r.compartment != cid:
            continue
        if not isinstance(r.prop, MassAction):
            raise ValueError(f"reaction {r.id}: growth on a non-mass-action law needs the law's own volume terms")
        e = 1 - r.prop.order()
        if e:
            r.prop.c /= comp.size ** e                  # c * (V/V0)^e = (c / V0^e) * V^e
            r.prop.scales[f"V:{cid}"] = float(e)
    return d


# ---- the reference evaluator ------------------------------------------------------------------
_UN = {"neg": lambda a: -a, "exp": math.exp, "log": math.log, "sin": math.sin, "cos": math.cos,
       "tan": math.tan, "tanh": math.tanh, "abs": abs, "floor": math.floor, "ceil": math.ceil,
       "not": lambda a: float(not a)}
_BIN = {"+": lambda a, b: a + b, "-": lambda a, b: a - b, "*": lambda a, b: a * b, "/": lambda a, b: a / b,
        "^": lambda a, b: a ** b, "<": lambda a, b: float(a < b), "<=": lambda a, b: float(a <= b),
        ">": lambda a, b: float(a > b), ">=": lambda a, b: float(a >= b), "==": lambda a, b: float(a == b),
        "!=": lambda a, b: float(a != b)}


def run(code: list, x, t: float, vol: dict, par: dict) -> float:
    st: list[float] = []
    for op in code:
        o = op[0]
        if o == "n":
            st.append(float(x[op[1]]))
        elif o == "c":
            st.append(op[1])
        elif o == "p":
            st.append(par[op[1]])
        elif o == "V":
            st.append(vol[op[1]])
        elif o == "t":
            st.append(t)
        elif o in _BIN:
            b = st.pop()
            st.append(_BIN[o](st.pop(), b))
        elif o in _UN:
            st.append(_UN[o](st.pop()))
        elif o in ("and", "or"):
            k = op[1]
            vals = st[-k:]
            del st[-k:]
            st.append(float(all(vals) if o == "and" else any(vals)))
        elif o == "pw":
            k = op[1]
            vals = st[-(2 * k + 1):]
            del st[-(2 * k + 1):]
            out = vals[-1]
            for i in range(k):
                if vals[2 * i + 1]:
                    out = vals[2 * i]
                    break
            st.append(out)
        else:
            raise ValueError(f"unknown op {op}")
    if len(st) != 1:
        raise ValueError(f"program left {len(st)} values")
    return st[0]


# ---- sympy -> program -------------------------------------------------------------------------
def compile_expr(e, counts: dict, params: dict, vols: dict, tsym) -> list:
    """sympy expression -> stack program. counts/params/vols map sympy symbols to species index,
    parameter id and compartment id."""
    import sympy as sp
    code: list = []

    def emit(x):
        if x in counts:
            code.append(["n", counts[x]])
        elif x in params:
            code.append(["p", params[x]])
        elif x in vols:
            code.append(["V", vols[x]])
        elif x == tsym:
            code.append(["t"])
        elif x is sp.true:
            code.append(["c", 1.0])
        elif x is sp.false:
            code.append(["c", 0.0])
        elif x.is_Number or x.is_NumberSymbol:
            code.append(["c", float(x)])
        elif isinstance(x, sp.Add):
            emit(x.args[0])
            for a in x.args[1:]:
                emit(a)
                code.append(["+"])
        elif isinstance(x, sp.Mul):
            emit(x.args[0])
            for a in x.args[1:]:
                emit(a)
                code.append(["*"])
        elif isinstance(x, sp.Pow):
            b, ex = x.args
            if ex == -1:
                code.append(["c", 1.0])
                emit(b)
                code.append(["/"])
            elif ex.is_Integer and 1 < int(ex) <= 4:
                emit(b)
                for _ in range(int(ex) - 1):
                    emit(b)
                    code.append(["*"])
            elif ex.is_Integer and -4 <= int(ex) < -1:
                code.append(["c", 1.0])
                emit(b)
                for _ in range(-int(ex) - 1):
                    emit(b)
                    code.append(["*"])
                code.append(["/"])
            else:
                emit(b)
                emit(ex)
                code.append(["^"])
        elif isinstance(x, sp.exp):
            emit(x.args[0])
            code.append(["exp"])
        elif isinstance(x, sp.Piecewise):
            pairs = list(x.args)
            other = None
            if pairs and pairs[-1][1] is sp.true:
                other = pairs.pop()[0]
            for val, cond in pairs:
                emit(val)
                emit(cond)
            emit(other if other is not None else sp.nan)
            code.append(["pw", len(pairs)])
        elif isinstance(x, (sp.And, sp.Or)):
            for a in x.args:
                emit(a)
            code.append(["and" if isinstance(x, sp.And) else "or", len(x.args)])
        elif isinstance(x, sp.Not):
            emit(x.args[0])
            code.append(["not"])
        elif isinstance(x, sp.core.relational.Relational):
            emit(x.lhs)
            emit(x.rhs)
            code.append([x.rel_op])
        else:
            fn = {sp.log: "log", sp.sin: "sin", sp.cos: "cos", sp.tan: "tan", sp.tanh: "tanh", sp.Abs: "abs",
                  sp.floor: "floor", sp.ceiling: "ceil"}.get(type(x))
            if fn is None or len(x.args) != 1:
                raise NotImplementedError(f"no stack op for {type(x).__name__}")
            emit(x.args[0])
            code.append([fn])

    emit(e)
    return code
