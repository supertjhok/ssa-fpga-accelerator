"""v34. Tighten time-dependent W7 bounds between power-of-two intervals."""
from dataclasses import dataclass

from . import ddr, images, net
from .w7_activity import classify
from .w7_thinning import Thinning, _assemble, inverse_table
from .w7_volume import Schedule, Volume, _encode, _scaled, lower
from ssa_model.lane_b import LaneB, MAX_RATE


def _layout(model, horizon, capacity, *, extended_ddr):
    """All pages use the common v34 count store. Only rank when some are cold."""
    import numpy as np
    from study.w7_partition import predict
    if not 1 <= capacity <= 4096:
        raise ValueError("invalid page size")
    m = len(model.network.reactions)
    order = np.arange(m)
    weights = np.ones(m)
    mode = "resident"
    budget = {}
    if m > 5*capacity:
        budget["limit"] = 16
        try:
            weights, _ = predict(model,horizon,[],budget=budget)
            order = np.argsort(-weights, kind="stable")
            mode = "activity"
        except (ValueError, FloatingPointError, OverflowError):
            mode = "input"
    pages = np.empty(m, dtype=int)
    pages[order] = np.arange(m)//capacity
    mass = np.bincount(pages, weights=weights)
    residency = dict(block=int(np.argmax(mass)), weights=mass.tolist())
    return (dict(chosen=mode, blocks=len(mass), capacity=capacity, residency=residency,
                 pilot=dict(mode=mode,prefix=budget)), {mode:pages.tolist()})


def _ratio(volume, t):
    return volume.fold**t if volume.kind == "exponential" else 1-t+t*volume.fold


def _limits(base, steps):
    groups = len(base.groups)
    # Fit even the largest 16-slot call. Shift is the least phase bit.
    words = 4+(len(base.classes)+3)//4 + steps*(79+513*groups)
    return (steps in (1,2,4,8,16) and steps.bit_length()-1 <= base.shift
            and words <= net.PROG_MAX_W)


def tighten(base, steps):
    """Compile local maxima and local inverse-rate tables, sharing one upload."""
    if base.program.variant != images.W7_DDR_ENVELOPE or not isinstance(steps,int) or not _limits(base,steps):
        raise ValueError("expected a v34 plan and 1, 2, 4, 8 or 16 representable intervals")
    if steps == 1:
        return base
    shift = base.shift-(steps.bit_length()-1)
    factors, tables = [], []
    for i in range(steps):
        scales, table = [], [shift]
        for v,p in base.groups:
            left, right = _ratio(v,i/steps), _ratio(v,(i+1)/steps)
            # The upload already contains the full-horizon maximum.
            scales.append(_encode(max(left**p,right**p)/max(1.,v.fold**p)))
            table.extend(inverse_table(Volume(right/left,v.kind),p))
        factors.append(tuple(scales))
        tables.append(tuple(table))
    # The smallest local maximum must still be representable at unit occupancy.
    for ch,g in zip(base.program.lane.channels,base.classes,strict=True):
        if g:
            for edge in (factors[0],factors[-1]):
                _scaled(ch,edge[g-1]).propensity({s:d+1 for s,d in ch.factors})
    return Schedule(base.program,base.classes,tuple(factors),(1 << (shift+28),)*steps,tuple(tables))


def choose(base, row):
    """Estimate saved proposals vs. boundary work from an independent group.

    Use counters, not noisy elapsed times, for reproducible stream selection.
    The single-interval group is itself a complete production result.
    """
    if not 0 <= row["events"] <= row["candidates"]:
        raise ValueError("invalid first-group counters")
    # Upper estimate of the avoidable fraction for the most variable class.
    excess = max(1-v.average(p,0.,1.)/max(1.,v.fold**p) for v,p in base.groups)
    avoidable = min(row["candidates"]-row["events"], row["candidates"]*excess)
    # Conservative issue cost and setup estimate in seconds, including
    # scanning populations, refreshing pages and loading 256 knots/class.
    boundary = (.00035 + 2.e-6*len(base.classes) + 5.e-6*len(base.program.lane.initial)
                + .0003*len(base.groups))
    def cost(n):
        return 18.e-9*avoidable/n + boundary*(n-1)
    return min((n for n in (1,2,4,8,16) if _limits(base,n)),key=cost)


@dataclass
class Adaptive:
    """One ensemble. Use a fresh seed or non-overlapping stream ranges per call."""
    base: Thinning
    steps: int | None = None
    schedule: Thinning | Schedule | None = None

    @property
    def program(self):
        return self.base.program

    def run(self,link,seed,slots=16,first=0):
        plan = self.schedule or self.base
        row, final = plan.run(link,seed,slots,first)
        row["intervals"] = self.steps or 1
        if self.steps is None:
            steps = choose(self.base,row)
            try:
                self.schedule = tighten(self.base,steps)
            except OverflowError:
                self.schedule = self.base
                steps = 1
            self.steps = steps
        return row, final

    def verify(self,row,final):
        if row["intervals"] == 1:
            from stage3.run_w7_ddr import validate
            ref = self.base.reference(row["seed"],row["slots"],row["first"])
            validate(row,final,ref,self.program.sizes)
        else:
            self.schedule.verify(row,final)


def compile_model(model,horizon,laws=None,*,bounds="auto",capacity=4096,steps=None):
    """Build a v34 ensemble. Omit steps for automatic tightening after group one."""
    if laws is None:
        model,laws = lower(model,horizon)
    nw = model.network
    if not laws or not set(laws).issubset(range(len(nw.reactions))):
        raise ValueError("expected varying rates indexed by original reaction")
    groups, table, maxima = {}, [], {}
    for j in sorted(laws):
        law = laws[j]
        if nw.reactions[j].order() > 3:
            raise ValueError("a varying channel needs an unused fourth factor selector")
        if law not in groups:
            if len(groups) == 3:
                raise ValueError("at most three distinct thinning laws")
            table.extend(inverse_table(*law))
            groups[law] = len(groups)+1
        v,p = law
        maxima[j] = max(1.,v.fold**p)

    def coefficients(ft,end):
        scale = horizon*(1 << ft)/(1 << (end-1).bit_length())
        return (r.c*scale*maxima.get(j,1.) for j,r in enumerate(nw.reactions))

    lane = LaneB.compile(nw,horizon,coefficients=coefficients)
    shift = (lane.end-1).bit_length()-28
    if not 0 <= shift <= 35:
        raise ValueError("horizon outside thinning clock range")
    lane.end = 1 << (shift+28)
    if bounds not in ("auto","legacy","sparse"):
        raise ValueError("expected auto, legacy or sparse bounds")
    profile = classify(nw,horizon) if bounds == "auto" else dict(sparse=bounds=="sparse")
    program = ddr._compile(model,horizon,capacity,images.W7_DDR_ENVELOPE,lane,profile,planner=_layout)
    if program.upper_total > MAX_RATE:
        raise OverflowError("thinning bound sum overflow")
    classes = bytearray(len(program.order))
    for j,law in laws.items():
        classes[program.positions[j]] = groups[law]
    base = _assemble(program,shift,classes,table,groups)
    return Adaptive(base,steps,tighten(base,steps) if steps is not None else None)
