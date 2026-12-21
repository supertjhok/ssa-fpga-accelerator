"""Space in the model IR (docs/work_plan.md W6, R6): one compartment cut into a grid of voxels.

on_lattice(ir, shape, hop, ...) returns a new IR whose species and reactions are already expanded per
voxel, so every exact engine runs it unchanged (it is a chemical master equation: the RDME), and the
splitting engines find the diffusion hops by their note "hop". The lattice declaration is kept on the
result (ModelIR.lattice). Everything else the IR carries still works inside the voxels: growth and
division of the compartment, rate laws, events, observables, the output grid.

Conventions (as study/spatial.py, which this generalises):
- Species of the compartment are copied into every voxel: "A@v", index v * NL + rank among them;
  species of other compartments stay single (well mixed), after the voxel copies.
- A reaction is copied into every voxel (or those in `where`) if it is in the compartment or reads or
  changes one of its species; otherwise it stays single. A copy in the compartment of molecular order n
  has c * nv^(n - 1) (zero order c / nv, bimolecular c nv): the voxel volume is V / nv. Its volume
  scales (growth) are unchanged, so a growing compartment grows every voxel alike.
- Rate-law programs of copied reactions read the voxel's counts and V / nv for ["V", compartment].
  With programs="volume" (default) a program in the compartment that reads its species must read V too
  (else its constants are for the whole volume and cannot be rescaled: refused). programs="per_voxel"
  takes such laws as written, per voxel.
- Hops: species s moves to each face neighbour at rate k_s (reflecting boundaries). When the
  compartment's volume changes, k scales as (V / V0)^(-2 / D) (h^2 grows with the voxel), as a volume
  scale of the hop reaction. `moves`: extra directed transport (species, from, to, rate).
- Event triggers and observables read totals over the voxels. Species assignments apply in every voxel
  (or those in event_voxels), each evaluated with that voxel's counts: "A = A + 10" adds 10 per voxel,
  "A = 0" empties each.
- Division partitions every voxel's counts binomially (each molecule independently, as before); species
  in `keep` are kept in every voxel.
"""
from __future__ import annotations

import itertools
import math

from ir import Assignment, Event, Lattice, MassAction, ModelIR, Observable, Program, Reaction, reads


def neighbours(shape) -> list[list[int]]:
    """Face neighbours of every voxel (row-major index), reflecting boundaries."""
    cells = list(itertools.product(*[range(n) for n in shape]))
    index = {c: i for i, c in enumerate(cells)}
    out = []
    for c in cells:
        nb = []
        for d in range(len(shape)):
            for s in (-1, 1):
                q = list(c)
                q[d] += s
                if 0 <= q[d] < shape[d]:
                    nb.append(index[tuple(q)])
        out.append(nb)
    return out


def on_lattice(ir: ModelIR, shape, hop: dict, compartment: str | None = None, init="uniform",
               where: dict | None = None, moves=(), event_voxels: dict | None = None,
               programs: str = "volume") -> ModelIR:
    """The IR with `compartment` (default: the first) on a grid `shape`; hop: species name -> rate to
    each neighbour. See the module docstring."""
    if ir.rate_rules:
        raise ValueError("rate rules on a lattice are not supported")
    if ir.lattice is not None:
        raise ValueError("the IR is already on a lattice")
    if programs not in ("volume", "per_voxel"):
        raise ValueError("programs must be 'volume' or 'per_voxel'")
    shape = [int(n) for n in shape]
    nv, D = math.prod(shape), len(shape)
    if nv < 1 or not 1 <= D <= 3:
        raise ValueError("shape: 1 to 3 dimensions")
    cid = compartment or ir.compartments[0].id
    comp = ir.compartment(cid)
    sc = ir.species_compartment or [ir.compartments[0].id] * len(ir.species)
    lat = [i for i in range(len(ir.species)) if sc[i] == cid]
    other = [i for i in range(len(ir.species)) if sc[i] != cid]
    rank = {i: r for r, i in enumerate(lat)}
    NL = len(lat)
    name_of = {s: i for i, s in enumerate(ir.species)}
    for s in hop:
        if s not in name_of or name_of[s] not in rank:
            raise ValueError(f"hop: {s} is not a species of compartment {cid}")
    where = {str(k): list(v) for k, v in (where or {}).items()}
    event_voxels = {str(k): list(v) for k, v in (event_voxels or {}).items()}
    rid = {r.id for r in ir.reactions}
    for k in where:
        if k not in rid:
            raise ValueError(f"where: no reaction {k}")

    def vid(i: int, v: int) -> int:             # new index of species i in voxel v
        return v * NL + rank[i] if i in rank else nv * NL + other.index(i)

    species = [f"{ir.species[i]}@{v}" for v in range(nv) for i in lat] + [ir.species[i] for i in other]
    x0 = [0] * len(species)
    for i in other:
        x0[vid(i, 0)] = ir.x0[i]
    for i in lat:
        s = ir.species[i]
        if isinstance(init, dict) and s in init:
            counts = [int(c) for c in init[s]]
            if len(counts) != nv:
                raise ValueError(f"init[{s}]: {len(counts)} counts for {nv} voxels")
        elif init == "first":
            counts = [ir.x0[i]] + [0] * (nv - 1)
        elif init in ("uniform",) or isinstance(init, dict):
            q, r = divmod(int(ir.x0[i]), nv)
            counts = [q + (1 if v < r else 0) for v in range(nv)]
        else:
            raise ValueError(f"init: {init!r}")
        for v in range(nv):
            x0[vid(i, v)] = counts[v]

    def total(i: int) -> list:
        code = [["n", vid(i, 0)]]
        for v in range(1, nv):
            code += [["n", vid(i, v)], ["+"]]
        return code

    def remap(code: list, v: int | None) -> list:
        """v: a voxel (its counts, V / nv) or None (totals over the voxels, V)."""
        out = []
        for op in code:
            if op[0] == "n" and int(op[1]) in rank:
                out += [["n", vid(int(op[1]), v)]] if v is not None else total(int(op[1]))
            elif op[0] == "n":
                out.append(["n", vid(int(op[1]), 0)])
            elif op[0] == "V" and op[1] == cid and v is not None:
                out += [list(op), ["c", float(nv)], ["/"]]
            else:
                out.append(list(op))
        return out

    rx = []
    for r in ir.reactions:
        p = r.prop
        rd = set(p.pattern) if isinstance(p, MassAction) else reads(p.code)["n"]
        touches = rd | {i for i, d in r.net.items() if d}
        per_voxel = r.compartment == cid or bool(touches & set(rank))
        if not per_voxel:
            if r.id in where:
                raise ValueError(f"where: reaction {r.id} is not in the lattice")
            net = {vid(i, 0): d for i, d in r.net.items()}
            prop = MassAction(p.c, {vid(i, 0): k for i, k in p.pattern.items()}, dict(p.scales)) \
                if isinstance(p, MassAction) else Program(p.kind, remap(p.code, None))
            rx.append(Reaction(r.id, net, prop, r.compartment, r.note))
            continue
        if isinstance(p, Program) and programs == "volume" and r.compartment == cid and rd & set(rank) \
                and cid not in reads(p.code)["V"]:
            raise ValueError(f"reaction {r.id}: its law reads species of {cid} but not V({cid}), so its constants "
                             "are for the whole volume; write it in V or pass programs='per_voxel'")
        for v in where.get(r.id, range(nv)):
            net = {vid(i, v): d for i, d in r.net.items()}
            if isinstance(p, MassAction):
                f = float(nv) ** (p.order() - 1) if r.compartment == cid else 1.0
                prop = MassAction(p.c * f, {vid(i, v): k for i, k in p.pattern.items()}, dict(p.scales))
            else:
                prop = Program(p.kind, remap(p.code, v))
            rx.append(Reaction(f"{r.id}@{v}", net, prop, r.compartment, r.note))

    nb = neighbours(shape)
    hscale = {f"V:{cid}": -2.0 / D} if comp.varies else {}
    hc = (lambda k: k * comp.size ** (2.0 / D)) if comp.varies else (lambda k: k)
    for s, k in hop.items():
        i = name_of[s]
        if k <= 0:
            continue
        for v in range(nv):
            for w in nb[v]:
                rx.append(Reaction(f"hop_{s}_{v}_{w}", {vid(i, v): -1, vid(i, w): 1},
                                   MassAction(hc(float(k)), {vid(i, v): 1}, dict(hscale)), cid, "hop"))
    for s, v, w, k in moves:
        i = name_of[s]
        rx.append(Reaction(f"move_{s}_{v}_{w}", {vid(i, v): -1, vid(i, w): 1},
                           MassAction(float(k), {vid(i, v): 1}), cid, "hop"))

    evs = []
    for e in ir.events:
        trig = dict(e.trigger)
        if "state" in trig:
            trig["state"] = remap(trig["state"], None)
        asg = []
        for a in e.assignments:
            if a.target == "species" and int(a.id) in rank:
                for v in event_voxels.get(e.id, range(nv)):
                    asg.append(Assignment("species", str(vid(int(a.id), v)), remap(a.code, v)))
            elif a.target == "species":
                asg.append(Assignment("species", str(vid(int(a.id), 0)), remap(a.code, None)))
            else:
                asg.append(Assignment(a.target, a.id, remap(a.code, None)))
        evs.append(Event(e.id, trig, asg, e.persistent, e.initial_value, e.note))

    comps = []
    for c in ir.compartments:
        c2 = type(c)(c.id, c.size, c.law, c.division)
        if c.division:
            d = c.division
            keep = [vid(i, v) for i in d.keep for v in (range(nv) if i in rank else [0])]
            c2.division = type(d)(d.at, d.reset, d.partition, d.follow, sorted(keep), d.note)
        comps.append(c2)
    obs = [Observable(o.id, remap(o.code, None)) for o in ir.observables]
    lat_decl = Lattice(cid, shape, {s: float(k) for s, k in hop.items()},
                       init if isinstance(init, str) else {s: list(c) for s, c in init.items()},
                       where, [list(m) for m in moves], event_voxels, programs)
    tag = "x".join(map(str, shape))
    return ModelIR(f"{ir.name}_{tag}", species, x0, rx, [cid] * (nv * NL) + [sc[i] for i in other], comps,
                   dict(ir.parameters), evs, obs, list(ir.unsupported), list(ir.warnings), ir.substance_factor,
                   lattice=lat_decl)
