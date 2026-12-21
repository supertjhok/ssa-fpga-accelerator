"""Model IR (docs/work_plan.md W1, W3b): what every engine is given.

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
binomially (one daughter followed), except those listed in `keep` (replicated before division:
a gene copy stays with each daughter), and V is set to `reset`.

Bounds (W3): `run_interval` evaluates a program over boxes of counts, volumes and time, giving
bounds that hold for every point in them (interval arithmetic). Rejection-based engines use it to
bound any propensity over a window (rational laws, time forcing, laws that read a growing volume),
which keeps them exact. `to_text` writes the model for the C engines (study/hybrid.c).
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field

IR_VERSION = 3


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
    keep: list = field(default_factory=list)    # species indices replicated, not partitioned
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
class RateRule:
    target: str                                 # "species" | "parameter"
    id: str                                     # species index (as str) or parameter id
    code: list                                  # derivative in molecule counts/time or parameter units/time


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
class Lattice:
    """Space (W6): compartment `compartment` cut into a grid of equal voxels. Recorded on the IR made by
    on_lattice(), whose species and reactions are already expanded per voxel (see there)."""
    compartment: str
    shape: list
    hop: dict                                   # species name -> hop rate to each face neighbour (D / h^2 at V0)
    init: object = "uniform"                    # "uniform" | "first" | {species name: per-voxel counts}
    where: dict = field(default_factory=dict)   # reaction id -> voxels it exists in (default: all)
    moves: list = field(default_factory=list)   # [species, from voxel, to voxel, rate]: directed transport
    event_voxels: dict = field(default_factory=dict)   # event id -> voxels its species assignments apply in
    programs: str = "volume"                    # "volume": laws read V of the compartment | "per_voxel": as written

    @property
    def voxels(self) -> int:
        return math.prod(self.shape)


@dataclass
class ModelIR:
    name: str
    species: list[str]
    x0: list[int | float]                      # continuous species keep fractional initial amounts
    reactions: list[Reaction]
    species_compartment: list[str] = field(default_factory=list)
    compartments: list[Compartment] = field(default_factory=list)
    parameters: dict[str, float] = field(default_factory=dict)   # only those events or rules change
    events: list[Event] = field(default_factory=list)
    observables: list[Observable] = field(default_factory=list)
    unsupported: list[Unsupported] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    substance_factor: float = 1.0
    lattice: Lattice | None = None              # set by on_lattice (the species and reactions are per voxel)
    rate_rules: list[RateRule] = field(default_factory=list)

    @property
    def version(self) -> int:
        # Older readers ignore unknown fields. Make them reject an ODE instead of freezing its state.
        return IR_VERSION if self.rate_rules else 2

    # ---- what the model needs from an engine (work_plan.md R1-R9) ----
    @property
    def features(self) -> set[str]:
        f = set()
        if self.rate_rules:
            f.add("rate_rule")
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
        vary = {c.id for c in self.compartments if c.varies}
        for e in self.events:
            f.add("time_event" if "time" in e.trigger else "state_event")
            if "state" in e.trigger:
                rd = reads(e.trigger["state"])
                if rd["t"] or rd["V"] & vary:
                    f.add("continuous_trigger")          # crossing time between reactions must be located
            if any(reads(a.code)["draw"] for a in e.assignments):
                f.add("draws")
        if self.observables:
            f.add("observables")
        if any(r.note == "hop" for r in self.reactions):
            f.add("lattice")                     # hops: exact engines run them as reactions, split engines split them
        if self.unsupported:
            f.add("unsupported")
        return f

    @property
    def plain(self) -> bool:
        """Constant volumes, mass action only, no events: what every engine has always run."""
        return self.features <= {"mass_action", "order3"}

    def free_species(self) -> set[int]:
        """Species no reaction reads or changes: an event may set them to any real value."""
        used = set()
        for r in self.reactions:
            used |= {i for i, d in r.net.items() if d}
            used |= set(r.prop.pattern) if isinstance(r.prop, MassAction) else reads(r.prop.code)["n"]
        return set(range(len(self.species))) - used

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
        d["version"] = self.version
        if not self.rate_rules:
            del d["rate_rules"]
        for r, rd in zip(self.reactions, d["reactions"]):
            rd["prop"]["form"] = r.prop.form
        return d

    def dumps(self) -> str:
        return json.dumps(self.to_json())

    @classmethod
    def from_json(cls, d: dict) -> "ModelIR":
        expected = IR_VERSION if d.get("rate_rules") else 2
        if d.get("version") != expected:
            raise ValueError(f"IR version {d.get('version')}, expected {expected}")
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
                   d["warnings"], d["substance_factor"],
                   lattice=Lattice(**d["lattice"]) if d.get("lattice") else None,
                   rate_rules=[RateRule(**r) for r in d.get("rate_rules", [])])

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
        for rule in self.rate_rules:
            target = self.species[int(rule.id)] if rule.target == "species" else rule.id
            L.append(f"  rate rule for {rule.target} {target} (program of {len(rule.code)} ops)")
        L += [f"  observable {o.id}" for o in self.observables]
        if self.lattice:
            la = self.lattice
            L.append(f"  lattice: compartment {la.compartment} as {'x'.join(map(str, la.shape))} voxels, hops "
                     + ", ".join(f"{s} {k:g}" for s, k in la.hop.items()))
        L += [f"  UNSUPPORTED {u.what}: {u.why}" for u in self.unsupported]
        return "\n".join(L)


# ---- conversion of a mass-action network (stage0 bngnet.Network) -----------------------------------
def from_network(net, compartment: str = "cell", size: float = 1.0) -> ModelIR:
    """A .net model: one constant compartment, mass action. Identical c to the network's."""
    rx = [Reaction(r.name or f"R{j + 1}", r.net(), MassAction(r.c, dict(r.reactants)), compartment)
          for j, r in enumerate(net.reactions)]
    return ModelIR(net.name, list(net.species), list(net.x0), rx, [compartment] * len(net.species),
                   [Compartment(compartment, size)])


def with_growth(ir: ModelIR, g: float, divide_at: float | None = 2.0, compartment: str | None = None,
                keep: list | None = None) -> ModelIR:
    """Exponential growth V0 e^(g tau) of one compartment (the only one by default), with binomial
    division when V reaches divide_at x V0 (None: no division). Mass-action reactions in it get the
    physical volume factor V^(1 - order) relative to V0: production grows with V, first order is
    unchanged, bimolecular is diluted. keep: species (names or indices) replicated at division, not
    partitioned (genes). Returns a new IR; c stays the value at V0."""
    d = ModelIR.from_json(ir.to_json())
    cid = compartment or d.compartments[0].id
    comp = d.compartment(cid)
    comp.law = VolumeLaw("exponential", g)
    kept = [d.species.index(k) if isinstance(k, str) else int(k) for k in (keep or [])]
    comp.division = Division(divide_at * comp.size, comp.size, keep=kept) if divide_at else None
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


# random draws (SBML distrib): ["draw", family, nargs]; event assignments only
DISTS = ["normal", "uniform", "exponential", "gamma", "poisson", "cauchy", "chisquare", "rayleigh", "bernoulli",
         "laplace", "lognormal", "binomial"]
_DIST_ARITY = {"normal": 2, "uniform": 2, "exponential": 1, "gamma": 2, "poisson": 1, "cauchy": 2, "chisquare": 1,
               "rayleigh": 1, "bernoulli": 1, "laplace": 2, "lognormal": 2, "binomial": 2}


def dist_args(name: str, a: list) -> tuple[list, float, float]:
    """(parameters, lower, upper) of a distrib call. cauchy(scale) and laplace(scale) have location 0;
    two more arguments truncate the distribution to [lower, upper] (both inclusive; rejection sampling)."""
    k = _DIST_ARITY[name]
    if len(a) == 1 and k == 2 and name in ("cauchy", "laplace"):
        return [0.0, a[0]], -math.inf, math.inf
    if len(a) == k:
        return list(a), -math.inf, math.inf
    if len(a) == k + 2 and name not in ("uniform", "bernoulli"):
        return list(a[:k]), a[k], a[k + 1]
    raise ValueError(f"{name} takes {k} or {k + 2} arguments, got {len(a)}")


def draw(rng, name: str, a: list) -> float:
    q, lo, hi = dist_args(name, a)
    for _ in range(10_000_000):
        if name == "normal":
            v = rng.normal(q[0], q[1])
        elif name == "uniform":
            v = rng.uniform(q[0], q[1])
        elif name == "exponential":
            v = rng.exponential(1.0 / q[0])
        elif name == "gamma":
            v = rng.gamma(q[0], q[1])
        elif name == "poisson":
            v = float(rng.poisson(q[0]))
        elif name == "cauchy":
            v = q[0] + q[1] * rng.standard_cauchy()
        elif name == "chisquare":
            v = rng.chisquare(q[0])
        elif name == "rayleigh":
            v = rng.rayleigh(q[0])
        elif name == "bernoulli":
            v = float(rng.random() < q[0])
        elif name == "laplace":
            v = rng.laplace(q[0], q[1])
        elif name == "lognormal":
            v = rng.lognormal(q[0], q[1])
        else:
            v = float(rng.binomial(int(q[0]), q[1]))
        if lo <= v <= hi:
            return float(v)
    return math.nan


def run(code: list, x, t: float, vol: dict, par: dict, rng=None) -> float:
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
        elif o == "draw":
            k = op[2]
            vals = st[-k:]
            del st[-k:]
            if rng is None:
                raise ValueError("a random draw outside an event assignment")
            st.append(draw(rng, op[1], vals))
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
        elif isinstance(x, sp.core.function.AppliedUndef) and str(x.func).startswith("draw_"):
            for a in x.args:
                emit(a)
            code.append(["draw", str(x.func)[5:], len(x.args)])
        else:
            fn = {sp.log: "log", sp.sin: "sin", sp.cos: "cos", sp.tan: "tan", sp.tanh: "tanh", sp.Abs: "abs",
                  sp.floor: "floor", sp.ceiling: "ceil"}.get(type(x))
            if fn is None or len(x.args) != 1:
                raise NotImplementedError(f"no stack op for {type(x).__name__}")
            emit(x.args[0])
            code.append([fn])

    emit(e)
    return code


# ---- interval bounds (W3) ---------------------------------------------------------------------
_INF = math.inf


def _imul(a, b, c, d):
    ps = [0.0 if (x == 0 or y == 0) else x * y for x, y in ((a, c), (a, d), (b, c), (b, d))]
    return min(ps), max(ps)


def _ipow(al, ah, p):
    """[al, ah] ** p for a constant p."""
    if al >= 0:
        if p >= 0:
            return (al ** p if not (al == 0 and p == 0) else 1.0), ah ** p
        return (ah ** p if ah > 0 else _INF), (al ** p if al > 0 else _INF)
    if float(p).is_integer():
        if p < 0 and al <= 0 <= ah:
            return -_INF, _INF
        vals = [al ** p, ah ** p] + ([0.0] if al <= 0 <= ah else [])
        return min(vals), max(vals)
    return -_INF, _INF


def _isin(l, h):
    if not (math.isfinite(l) and math.isfinite(h)) or h - l >= 2 * math.pi:
        return -1.0, 1.0
    lo, hi = min(math.sin(l), math.sin(h)), max(math.sin(l), math.sin(h))
    k = math.ceil((l - math.pi / 2) / (2 * math.pi))
    if math.pi / 2 + 2 * math.pi * k <= h:
        hi = 1.0
    k = math.ceil((l + math.pi / 2) / (2 * math.pi))
    if -math.pi / 2 + 2 * math.pi * k <= h:
        lo = -1.0
    return lo, hi


def _true(l, h):
    return l > 0 or h < 0


def _false(l, h):
    return l == 0 and h == 0


def run_interval(code: list, xlo, xhi, tlo: float, thi: float, vlo: dict, vhi: dict, par: dict) -> tuple:
    """Bounds (lo, hi) of the program over counts in [xlo, xhi], time in [tlo, thi], volumes in
    [vlo, vhi]; parameters are fixed. Valid (never too narrow); may be (-inf, inf). A NaN constant
    (a piecewise with no true branch) counts as 0, as the engines read a NaN propensity as 0."""
    st: list = []
    for op in code:
        o = op[0]
        if o == "n":
            st.append((float(xlo[op[1]]), float(xhi[op[1]])))
        elif o == "c":
            v = 0.0 if op[1] != op[1] else float(op[1])
            st.append((v, v))
        elif o == "p":
            st.append((par[op[1]], par[op[1]]))
        elif o == "draw":
            raise ValueError("no interval bound for a random draw")
        elif o == "V":
            st.append((vlo[op[1]], vhi[op[1]]))
        elif o == "t":
            st.append((tlo, thi))
        elif o in _BIN:
            (cl, ch), (al, ah) = st.pop(), st.pop()
            if o == "+":
                r = (al + cl, ah + ch)
            elif o == "-":
                r = (al - ch, ah - cl)
            elif o == "*":
                r = _imul(al, ah, cl, ch)
            elif o == "/":
                r = (-_INF, _INF) if cl <= 0 <= ch else _imul(al, ah, 1 / ch, 1 / cl)
            elif o == "^":
                if cl == ch:
                    r = _ipow(al, ah, cl)
                elif al > 0:
                    ll, lh = _imul(math.log(al), math.log(ah), cl, ch)
                    r = (math.exp(ll), math.exp(lh) if lh < 700 else _INF)
                else:
                    r = (-_INF, _INF)
            elif o in ("<", "<=", ">", ">="):
                if o in (">", ">="):
                    al, ah, cl, ch = cl, ch, al, ah              # a > c  <=>  c < a
                strict = o in ("<", ">")
                yes = ah < cl if strict else ah <= cl
                no = al >= ch if strict else al > ch
                r = (1.0, 1.0) if yes else (0.0, 0.0) if no else (0.0, 1.0)
            else:                                                # == / !=
                eq = al == ah == cl == ch
                apart = ah < cl or ch < al
                r = (1.0, 1.0) if eq else (0.0, 0.0) if apart else (0.0, 1.0)
                if o == "!=":
                    r = (1.0 - r[1], 1.0 - r[0])
            st.append(r)
        elif o in _UN:
            l, h = st.pop()
            if o == "neg":
                r = (-h, -l)
            elif o == "exp":
                r = (math.exp(min(l, 700)), math.exp(h) if h < 700 else _INF)
            elif o == "log":
                r = (math.log(l) if l > 0 else -_INF, math.log(h) if h > 0 else -_INF)
            elif o in ("tanh", "floor", "ceil"):
                f = _UN[o]
                r = (f(l) if math.isfinite(l) else l, f(h) if math.isfinite(h) else h)
            elif o == "abs":
                r = (l, h) if l >= 0 else (-h, -l) if h <= 0 else (0.0, max(-l, h))
            elif o == "sin":
                r = _isin(l, h)
            elif o == "cos":
                r = _isin(l + math.pi / 2, h + math.pi / 2)
            elif o == "tan":
                k = math.ceil((l - math.pi / 2) / math.pi) if math.isfinite(l) else None
                if k is None or not math.isfinite(h) or math.pi / 2 + math.pi * k <= h:
                    r = (-_INF, _INF)
                else:
                    r = (math.tan(l), math.tan(h))
            else:                                                # not
                r = (0.0, 0.0) if _true(l, h) else (1.0, 1.0) if _false(l, h) else (0.0, 1.0)
            st.append(r)
        elif o in ("and", "or"):
            k = op[1]
            vals = st[-k:]
            del st[-k:]
            if o == "and":
                r = (1.0, 1.0) if all(_true(*v) for v in vals) else (0.0, 0.0) if any(_false(*v) for v in vals) \
                    else (0.0, 1.0)
            else:
                r = (1.0, 1.0) if any(_true(*v) for v in vals) else (0.0, 0.0) if all(_false(*v) for v in vals) \
                    else (0.0, 1.0)
            st.append(r)
        elif o == "pw":
            k = op[1]
            vals = st[-(2 * k + 1):]
            del st[-(2 * k + 1):]
            lo, hi, done = _INF, -_INF, False
            for i in range(k):
                v, c = vals[2 * i], vals[2 * i + 1]
                if _false(*c):
                    continue
                lo, hi = min(lo, v[0]), max(hi, v[1])
                if _true(*c):
                    done = True
                    break
            if not done:
                lo, hi = min(lo, vals[-1][0]), max(hi, vals[-1][1])
            st.append((lo, hi))
        else:
            raise ValueError(f"unknown op {op}")
    if len(st) != 1:
        raise ValueError(f"program left {len(st)} values")
    return st[0]


def reads(code: list) -> dict:
    """What a program reads: {'n': species indices, 'p': parameters, 'V': compartments, 't': bool}."""
    out = dict(n=set(), p=set(), V=set(), t=False, draw=False)
    for op in code:
        if op[0] in ("n", "p", "V"):
            out[op[0]].add(op[1])
        elif op[0] == "t":
            out["t"] = True
        elif op[0] == "draw":
            out["draw"] = True
    return out


# ---- text format for the C engines (study/hybrid.c) -------------------------------------------
OPS = ["n", "c", "p", "V", "t", "+", "-", "*", "/", "^", "neg", "exp", "log", "sin", "cos", "tan", "tanh",
       "abs", "floor", "ceil", "not", "<", "<=", ">", ">=", "==", "!=", "and", "or", "pw", "draw"]
LAWS = {"constant": 0, "exponential": 1, "linear": 2}


def rate_rule_reason(m: "ModelIR") -> str | None:
    """Common admission checks for the integrated hazard engines and ssair 2 writer."""
    if m.unsupported:
        return "unsupported model features in a rate rule model"
    if m.events or m.lattice or "lattice" in m.features or any(c.varies or c.division for c in m.compartments):
        return "rate rules require fixed volumes without events, division or a lattice"
    if any(not math.isfinite(c.size) or c.size <= 0 for c in m.compartments):
        return "rate rules require finite positive volumes"
    species, targets = set(), set()
    ids = {str(i) for i in range(len(m.species))}
    programs = []
    for rule in m.rate_rules:
        key = (rule.target, rule.id)
        if key in targets:
            return f"duplicate rate rule for {rule.target} {rule.id}"
        targets.add(key)
        if rule.target == "species" and rule.id in ids:
            species.add(int(rule.id))
        elif rule.target != "parameter" or rule.id not in m.parameters:
            return f"unknown rate rule target {rule.target} {rule.id}"
        programs.append(rule.code)
    if (len(m.x0) != len(m.species) or any(not math.isfinite(v) for v in m.parameters.values())
            or any(not math.isfinite(x) or x < 0 or (i not in species and not float(x).is_integer())
                   for i, x in enumerate(m.x0))):
        return "invalid initial state for rate rules"
    for r in m.reactions:
        if any(r.net.get(i, 0) for i in species):
            return f"reaction {r.id} changes a rate rule species"
        if isinstance(r.prop, MassAction):
            if species.intersection(r.prop.pattern):
                return f"reaction {r.id} uses a rate rule species as an integer reactant"
        else:
            programs.append(r.prop.code)
    # The solver cannot reliably detect discontinuities between adaptive steps.
    smooth = {"n", "c", "p", "V", "t", "+", "-", "*", "/", "^", "neg", "exp", "log", "sin", "cos", "tan", "tanh"}
    for code in programs:
        if not code or any(op[0] not in smooth or (op[0] == "c" and not math.isfinite(op[1])) for op in code):
            return "rate rules require smooth deterministic derivatives and propensities"
        rd = reads(code)
        if not (rd["n"] <= set(range(len(m.species))) and rd["p"] <= m.parameters.keys()
                and rd["V"] <= {c.id for c in m.compartments}):
            return "unknown symbol in a rate rule or propensity"
    return None


def to_text(m: ModelIR, times, *, rate_rules: bool = False) -> str:
    """The model and an output grid in the `ssair 1` text format read by study/hybrid.c:

        ssair 1
        N M C P E O G
        x0 (N) | species compartment (N) | species partition at division, 0 binomial 1 kept (N)
        grid times (G)
        C lines: size law(0 constant, 1 exponential, 2 linear) rate divide_at(0: none) reset
        P parameter values
        M reactions: form 0 = mass action: c nre (species k)* nscale (kind(0 V, 1 P) index exponent)*
                     form 1 = program: nops (opcode arg)*;  then nnet (species change)*
        E events: kind 0 time t | kind 1 state program; initial_value; nasg (target(0 species, 1 parameter) index program)*
        O observables: program
        ssair 2 only (opt in with rate_rules=True): real x0, then after observables:
            rules D
            D lines: target(0 species, 1 parameter) index derivative_program
        optional: hops H j*      (W6: the diffusion hops of a lattice, reaction indices)
        optional: voxels NV v*   (W6: the voxel of each species, -1 if well mixed)
    Programs: nops, then opcode (index in OPS) and one argument (index, constant or k; 0 if none; for draw
    8 * family (index in DISTS) + number of arguments)."""
    if m.rate_rules:
        if not rate_rules:
            raise ValueError("rate rules require the dedicated ODE engine")
        reason = rate_rule_reason(m)
        if reason:
            raise ValueError(reason)
    if any(c.law.kind not in LAWS for c in m.compartments):
        raise ValueError("volume laws given as programs have no C engine yet")
    cid = {c.id: i for i, c in enumerate(m.compartments)}
    pid = {k: i for i, k in enumerate(m.parameters)}
    sc = [cid.get(s, 0) for s in m.species_compartment] if m.species_compartment else [0] * len(m.species)
    keep = set()
    for c in m.compartments:
        if c.division:
            keep |= set(c.division.keep)

    def prog(code):
        out = [str(len(code))]
        for op in code:
            o = op[0]
            arg = 0
            if o == "n":
                arg = int(op[1])
            elif o == "c":
                arg = repr(float(op[1])) if op[1] == op[1] else "nan"
            elif o == "p":
                arg = pid[op[1]]
            elif o == "V":
                arg = cid[op[1]]
            elif o in ("and", "or", "pw"):
                arg = int(op[1])
            elif o == "draw":
                arg = DISTS.index(op[1]) * 8 + int(op[2])
            out += [str(OPS.index(o)), str(arg)]
        return " ".join(out)

    L = ["ssair 2" if m.rate_rules else "ssair 1",
         " ".join(map(str, [len(m.species), len(m.reactions), len(m.compartments), len(m.parameters),
                                       len(m.events), len(m.observables), len(times)])),
         " ".join(map(str, m.x0)), " ".join(map(str, sc)),
         " ".join("1" if i in keep else "0" for i in range(len(m.species))),
         " ".join(repr(float(t)) for t in times)]
    for c in m.compartments:
        d = c.division
        L.append(" ".join(map(str, [repr(float(c.size)), LAWS[c.law.kind], repr(float(c.law.rate)),
                                    repr(float(d.at)) if d else 0, repr(float(d.reset)) if d else 0])))
    L.append(" ".join(repr(float(v)) for v in m.parameters.values()) or "")
    for r in m.reactions:
        p = r.prop
        if isinstance(p, MassAction):
            pat = sorted(p.pattern.items())
            scl = []
            for key, e in p.scales.items():
                kind, sid = key.split(":", 1)
                scl += [0 if kind == "V" else 1, cid[sid] if kind == "V" else pid[sid], repr(float(e))]
            head = " ".join(map(str, [0, repr(float(p.c)), len(pat), *[v for q in pat for v in q], len(p.scales), *scl]))
        else:
            head = "1 " + prog(p.code)
        net = sorted((i, d) for i, d in r.net.items() if d)
        L.append(head + " " + " ".join(map(str, [len(net), *[v for q in net for v in q]])))
    for e in m.events:
        if any(a.target == "compartment" for a in e.assignments):
            raise ValueError(f"event {e.id} assigns a compartment: no C engine yet")
        trig = f"0 {float(e.trigger['time'])!r}" if "time" in e.trigger else "1 " + prog(e.trigger["state"])
        asg = []
        for a in e.assignments:
            asg.append(f"{0 if a.target == 'species' else 1} {int(a.id) if a.target == 'species' else pid[a.id]} "
                       + prog(a.code))
        L.append(f"{trig} {int(bool(e.initial_value))} {len(asg)} " + " ".join(asg))
    for o in m.observables:
        L.append(prog(o.code))
    if m.rate_rules:
        L.append(f"rules {len(m.rate_rules)}")
        for r in m.rate_rules:
            target = f"0 {int(r.id)}" if r.target == "species" else f"1 {pid[r.id]}"
            L.append(f"{target} {prog(r.code)}")
    hops = [j for j, r in enumerate(m.reactions) if r.note == "hop"]
    if hops:                                   # W6: reactions an operator-splitting engine treats as diffusion
        L.append("hops " + " ".join(map(str, [len(hops), *hops])))
    if m.lattice is not None:                  # W6: the voxel of every species (-1: well mixed), for voxel-parallel engines
        nv = m.lattice.voxels
        nl = sum(1 for c in m.species_compartment if c == m.lattice.compartment) // nv
        L.append("voxels " + " ".join(map(str, [nv, *[i // nl if i < nv * nl else -1 for i in range(len(m.species))]])))
    return "\n".join(L) + "\n"
