"""Model IR v2 lattice (compiler/lattice.py) -> a voxel-slot lane (docs/voxel_lane.md §5): the voxel's
network in timeline mode, the barrier schedule and the diffusion unit's tables.

    job = compile_vx(ir, T, times, k_dt=0.05)      # raises lane_w5.Refused with the reason

Growth (R2). Every hop rate of the lattice scales alike, k_s(t) = k_s (V(t) / V0)^(-2/D) (compiler/lattice.py),
so in the time tau = integral of g(t) = (V(t) / V0)^(-2/D) every hop rate is constant. The base barriers sit at
equal steps h0 of tau: each base diffusion half step then has the same exposure k_s h0 / 2 whatever the volume
does, the unit's tables stay fixed, and the leave probability 1 - exp(-k_s h0 / 2) is exact for the interval
(not a midpoint value). The reactions between barriers run in W5's volume windows (lane_w5.compile_tl: window
averages, at most `eps` relative volume change per window), so a voxel's bimolecular constants follow V / nv.
Strang splitting in tau: D(h/2) R D(h/2) per step. Optional refinement subdivides the first h0
geometrically. Each half step selects its own bank of precomputed leave probabilities.

Division. Every voxel's counts of the species not kept are partitioned binomially (one daughter followed).
The volume law is deterministic, so every slot pauses at a division together: a barrier whose kind (a table
per window, voxel_lane.sv) runs the unit's thin pass, BIN(n, 1/2) per voxel and species, the leavers dropped,
in lists of at most HM species. tau stays continuous across a division (the volume, so g, jumps): the
diffusion barriers keep their planned tau steps through it. Within a step that holds a division the splitting
is first order; there is one such step per cell cycle.

Not yet (refused): species assignments by events (the lane's pauses are its barriers), state events,
rate-law programs (rational laws stay on the CPU and GPU), `where`, `moves`, species outside the lattice.
"""
from __future__ import annotations

import math
import sys
from dataclasses import dataclass

from . import config
from .lane_w5 import Grid, Refused, WMAX, _cycles, compile_tl

for _p in (config.ROOT / "stage1", config.ROOT / "compiler"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import ir as I  # noqa: E402
from ssa_model import diffuse as DF  # noqa: E402
from ssa_model.lane_a import CompiledModel, LaneConfig, Timeline  # noqa: E402

K_SLOTS, HM, NT = 64, 4, 32          # the image's voxel lanes: slots, hopping species, tables


@dataclass
class VxJob:
    cm: CompiledModel                 # the voxel's network (window 0's constants)
    tl: Timeline                      # windows: reactions' volume steps and the barriers (pause, no action)
    grid: Grid
    species: list                     # the voxel's species names
    shape: list
    nbr: list                         # face neighbours per voxel
    x0: list                          # counts per voxel
    hop: list                         # per species: hops
    k: list                           # hop rates at V0
    h0: float                         # tau per step
    q: list                           # leave probability per half step and species
    leave: dict                       # diffuse.leave_tables
    split: dict                       # diffuse.split_tables
    nbar: int                         # barriers: diffusion (steps + 1) and division-only
    barriers: list                    # diffusion barrier times (t), the last at T
    kinds: dict                       # window -> (half steps, division) of the barrier at its end
    div_masks: list                   # thin passes at a division: species lists of at most HM
    thin: dict                        # diffuse.thin_table()
    divisions: list                   # division times
    extra_leave: list                 # banks 1..levels, for widths h0 / 2**bank
    banks: dict                       # window -> bank per diffusion half step

    def barrier_word(self, w):
        nh, div = self.kinds.get(w, (3, False))
        return nh | (int(div) << 2) | sum(b << (3 + 3 * i) for i, b in enumerate(self.banks.get(w, ())))


def _g_tau(c: I.Compartment, D: int):
    """F(s) = integral_0^s g, g = (V(s) / V0)^(-2/D) with V(s) = c's law at s from V(0) = c.size = V0 (s may be
    negative: before the law's origin), and its inverse."""
    a = 2.0 / D
    r = c.law.rate
    if c.law.kind == "constant" or r == 0:
        return (lambda t: t), (lambda u: u)
    if c.law.kind == "exponential":                    # g = exp(-a r t)
        return (lambda t: -math.expm1(-a * r * t) / (a * r)), (lambda u: -math.log1p(-a * r * u) / (a * r))
    if c.law.kind == "linear":                         # g = (1 + r t / V0)^-a
        V0 = c.size
        if D == 2:
            return (lambda t: V0 / r * math.log1p(r * t / V0)), (lambda u: V0 / r * math.expm1(r * u / V0))
        b = 1.0 - a
        return ((lambda t: V0 / (r * b) * ((1 + r * t / V0) ** b - 1)),
                (lambda u: V0 / r * ((1 + r * b * u / V0) ** (1 / b) - 1)))
    raise Refused(f"volume law {c.law.kind}")


def _tau_schedule(c: I.Compartment, D: int, T: float):
    """tau(t) and its inverse over [0, T], across c's growth cycles (lane_w5._cycles: V = law(t - base))."""
    F, Finv = _g_tau(c, D)
    segs = _cycles(c, T)
    acc, cum = 0.0, []
    for a, b, base in segs:
        cum.append(acc)
        acc += F(b - base) - F(a - base)

    def tau(t):
        for (a, b, base), u0 in zip(segs, cum):
            if t <= b:
                return u0 + F(t - base) - F(a - base)
        return acc

    def tinv(u):
        for k, ((a, b, base), u0) in enumerate(zip(segs, cum)):
            if k == len(segs) - 1 or u <= cum[k + 1]:
                return min(b, max(a, base + Finv(u - u0 + F(a - base))))
        return T
    return tau, tinv, [b for a, b, base in segs[:-1]]


def voxel_network(ir: I.ModelIR) -> tuple[I.ModelIR, list]:
    """The network of one voxel (voxel 0's copies), and the counts per voxel."""
    lat = ir.lattice
    if lat is None:
        raise Refused("not a lattice")
    if lat.where:
        raise Refused("reactions in some voxels only (where)")
    if lat.moves:
        raise Refused("directed moves")
    nv = lat.voxels
    names = [s for s in ir.species if s.endswith("@0")]
    NL = len(names)
    if len(ir.species) != nv * NL:
        raise Refused("species outside the lattice (well mixed)")
    cid = lat.compartment
    base = []
    for r in ir.reactions:
        if r.note == "hop":
            continue
        rid, _, v = r.id.rpartition("@")
        if not rid or not v.isdigit():
            raise Refused(f"reaction {r.id} is not a per-voxel copy")
        if v == "0":
            if not isinstance(r.prop, I.MassAction):
                raise Refused(f"reaction {rid}: rate-law programs stay on the CPU and GPU")
            base.append(I.Reaction(rid, dict(r.net), r.prop, r.compartment, r.note))
    if len(base) * nv != sum(r.note != "hop" for r in ir.reactions):
        raise Refused("voxels with different reactions")
    evs = []
    for e in ir.events:
        if "time" not in e.trigger:
            raise Refused(f"event {e.id}: state events")
        if any(a.target == "species" for a in e.assignments):
            raise Refused(f"event {e.id}: species assignments (the lane's pauses are its barriers)")
        evs.append(e)
    comps = []
    for c in ir.compartments:
        if c.id != cid:
            continue
        c2 = I.Compartment(c.id, c.size, c.law, c.division)
        if c.division:                                 # keep: lattice species (v NL + i) -> i
            d = c.division
            c2.division = I.Division(d.at, d.reset, d.partition, d.follow, sorted({k % NL for k in d.keep}), d.note)
        comps.append(c2)
    m = I.ModelIR(ir.name, [s[:-2] for s in names], list(ir.x0[:NL]), base, [cid] * NL, comps,
                  dict(ir.parameters), evs, [])
    x0 = [list(ir.x0[v * NL:(v + 1) * NL]) for v in range(nv)]
    return m, x0


def compile_vx(ir: I.ModelIR, T: float, times=None, k_dt: float = 0.05, eps: float = 0.01,
               cfg: LaneConfig | None = None, max_size=(16, 16), div_pass: int = HM, levels: int = 0) -> VxJob:
    """Compile levels geometric cuts inside the first interval of integrated diffusion time.

    div_pass is the number of species per thin pass (at most HM).
    """
    if type(levels) is not int or not 0 <= levels <= 7:
        raise Refused("voxel startup refinement needs 0 to 7 levels")
    if not math.isfinite(k_dt) or k_dt <= 0:
        raise Refused("k_dt must be finite and positive")
    lat = ir.lattice
    m, x0 = voxel_network(ir)
    if lat.voxels > K_SLOTS:
        raise Refused(f"{lat.voxels} voxels: a lane holds {K_SLOTS}")
    c = m.compartments[0]
    if c.law.kind == "program":
        raise Refused("volume laws given as programs")
    k = [float(lat.hop.get(s, 0.0)) for s in m.species]
    hop = [x > 0 for x in k]
    if sum(hop) > HM:
        raise Refused(f"{sum(hop)} hopping species: the unit takes {HM}")
    if not any(hop):
        raise Refused("nothing hops")
    D = len(lat.shape)
    tau, tinv, divs = _tau_schedule(c, D, T)
    tauT = tau(T)
    steps = max(1, math.ceil(max(k) * tauT / k_dt))
    h0 = tauT / steps
    if steps + levels + 2 > WMAX:  # includes the terminal window after the last pause
        raise Refused(f"diffusion barriers exceed the {WMAX} timeline windows")
    cuts = [tinv(h0 / (1 << b)) for b in range(levels, 0, -1)]
    bars = cuts + [tinv(j * h0) for j in range(1, steps)] + [T]
    cm, tl, grid = compile_tl(m, T, times, eps=eps, cfg=cfg, max_size=max_size, barriers=bars)
    # barrier kinds per window: diffusion half steps (1 at t = 0 and at T, else 2) and division
    Ft = cfg.Ft if cfg and cfg.Ft is not None else 62 - max(1, math.ceil(math.log2(T + 1)))
    one = 1 << Ft
    T_int = int(round(T * one))
    ends, e = [], 0
    for d in tl.D:
        e = e + d if d < (1 << 63) else None
        ends.append(e)
    bar_int = {min(int(round(t * one)), T_int) for t in bars}
    # Match compile_tl's snapping of coincident grid boundaries to the integer grid.
    for i in range(tl.GN):
        g = tl.G0 + i * tl.DG
        bar_int = {g if abs(t - g) <= tl.GN + 2 else t for t in bar_int}
    kinds, kept = {}, set(c.division.keep) if c.division else set()
    for w, (end, p) in enumerate(zip(ends, tl.pause)):
        if not p:
            continue
        div = any(type(x).__name__ == "Divide" for x in tl.actions.get(w, []))
        nh = 1 if (w == 0 or end == T_int) else (2 if end in bar_int else 0)
        kinds[w] = (nh, div)
    nb = sum(1 for nh, _ in kinds.values() if nh)
    if nb != len(bars) + 1:
        raise Refused("diffusion barriers collide at the lane's time resolution")
    # Each interval contributes a leading and a trailing half step. At a
    # transition the trailing half and the next leading half differ in width.
    widths = [levels] + list(range(levels, 0, -1)) + [0] * (steps - 1)
    halves = iter(b for b in widths for _ in range(2))
    banks = {w: tuple(next(halves) for _ in range(nh)) for w, (nh, _) in kinds.items()}
    tl.actions = {}
    dsp = [i for i in range(len(m.species)) if i not in kept] if divs else []
    div_pass = min(div_pass, HM)
    div_masks = [dsp[i:i + div_pass] for i in range(0, len(dsp), div_pass)]
    if len(div_masks) > 4:
        raise Refused(f"{len(dsp)} species divide: the lane takes 4 thin passes of {div_pass}")
    nbr = DF.neighbours(lat.shape)
    q = [-math.expm1(-x * h0 / 2) for x in k]
    degrees = [len(b) for b in nbr]
    leave, split = DF.leave_tables(q, degrees), DF.split_tables()
    extra = [DF.leave_tables([-math.expm1(-x * h0 / (2 << b)) for x in k], degrees)
             for b in range(1, levels + 1)]
    thin = DF.thin_table()
    tables = {DF.table_key(t) for bank in [leave, *extra, split] for t in bank.values()}
    if div_masks:
        tables.add(DF.table_key(thin))
    if len(tables) > NT:
        raise Refused(f"{len(tables)} sampler tables: the unit holds {NT}")
    return VxJob(cm, tl, grid, list(m.species), list(lat.shape), nbr, x0, hop, k, h0, q, leave, split,
                 len(kinds), bars, kinds, div_masks, thin, divs, extra, banks)
