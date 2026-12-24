"""v34. Tighten time-dependent W7 bounds between power-of-two intervals."""
from collections import Counter
from dataclasses import dataclass, field, replace
from operator import index
from pathlib import Path

from . import ddr, images, net, w7_compiled, w7_intervals as intervals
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
    return (steps in intervals.COUNTS and steps.bit_length()-1 <= base.shift
            and words <= net.PROG_MAX_W)


def tighten(base, steps):
    """Compile local maxima and local inverse-rate tables, sharing one upload."""
    if base.program.variant not in images.ENVELOPE_IMAGES or type(steps) is not int or not _limits(base,steps):
        raise ValueError("expected a v34-v37 plan and 1, 2, 4, 8, 16 or 32 representable intervals")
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


def _v34(base, row):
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


def _allowed(base):
    return [n for n in intervals.COUNTS if _limits(base,n)]


def choose(base,row):
    """Recommend the first split for an already completed unsplit group."""
    return intervals.estimate(base,[intervals.observations(row)],_allowed(base))


@dataclass
class Adaptive:
    """One ensemble. Use independent seeds or non-overlapping stream ranges."""
    base: Thinning
    steps: int | None = None
    selector: str = "auto"
    history: str | Path | bool | None = None
    _cache: Path | None = None
    horizon: float | None = None
    _plans: dict = field(default_factory=dict,init=False)
    _states: dict = field(default_factory=dict,init=False)

    def __post_init__(self):
        self._fixed = self.steps
        self._plans[1] = self.base
        if self.steps is not None:
            self._plans[self.steps] = self._schedule(self.steps)

    def _schedule(self,n):
        if type(n) is not int or not _limits(self.base,n):
            raise ValueError("invalid or unrepresentable thinning interval count")
        return w7_compiled.schedule(self._cache,self.base,n,tighten)

    @property
    def program(self):
        return self.base.program

    def with_rates(self, changes):
        """Replace stochastic count rates by original zero-based reaction index.

        Reuse the permutation, volume laws, numeric format and bounds policy.
        The returned plan starts from the original initial populations. A new
        compiled model is required for topology or volume-law changes.
        """
        from bngnet import Reaction
        if self.horizon is None:
            raise ValueError("expected a compiled envelope plan")
        p = self.program
        scale = self.horizon*(1 << p.lane.ft)/p.lane.end
        edits, coefficients = {}, {}
        for key,value in changes.items():
            original = index(key)
            if not 0<=original<len(p.order):
                raise ValueError("unknown reaction index")
            j = p.positions[original]
            ch = p.lane.channels[j]
            reactants = Counter(i for i,_ in ch.factors)
            products = reactants.copy()
            products.update(dict(ch.changes))
            c = float(value)
            edits[original] = Reaction(dict(reactants),dict(+products),c,c,str(c))
            group = self.base.classes[j]
            maximum = 1.
            if group:
                v,power = self.base.groups[group-1]
                maximum = max(1.,v.fold**power)
            coefficients[original] = c*scale*maximum
        target = p.reprice(edits,coefficients=coefficients,profile=dict(sparse=p.lane.sparse_bounds))
        if target is p:
            return self
        # A new payload gets fresh counter history and must pass local
        # representability checks before using segmented descriptors.
        return Adaptive(replace(self.base,program=target),self._fixed,self.selector,
                        self.history,horizon=self.horizon)

    @property
    def schedule(self):
        return self._plans.get(self.steps)

    def _plan(self,n):
        if n not in self._plans:
            try:
                self._plans[n] = self._schedule(n)
            except OverflowError:
                # A local maximum can fall below the W7 numeric range.
                return 1
        return n

    def _select(self,slots):
        if self._fixed is not None:
            n,source = self._fixed,"fixed"
        elif self.selector=="v34":
            n,source = self.steps or 1,"v34"
        else:
            if slots not in self._states:
                path = intervals.path_for(self.base,slots,self.history)
                samples = intervals.read(path)
                n = intervals.estimate(self.base,samples,_allowed(self.base)) if samples else 1
                self._states[slots] = (path,samples,self._plan(n),"history" if samples else "initial")
            path,samples,n,source = self._states[slots]
        return n,source

    def _settled(self,slots,n,source):
        """Will the interval choice stay fixed for subsequent groups?"""
        if source=="fixed":
            return True
        if source=="v34":
            return self.steps is not None
        samples = self._states[slots][1]
        return len(samples)>=3 or any(sample[0]==n for sample in samples)

    def _observe(self,slots,n,source,row):
        row.update(intervals=n,selection=source)
        if source=="v34" and self.steps is None:
            self.steps = self._plan(_v34(self.base,row))
        elif source in ("initial","history","counters"):
            path,samples,_,_ = self._states[slots]
            self.steps = n
            if not any(sample[0]==n for sample in samples) and len(samples)<3:
                samples.append(intervals.observations(row))
                self.steps = self._plan(intervals.estimate(self.base,samples,_allowed(self.base)))
                intervals.save(path,samples)
            self._states[slots] = (path,samples,self.steps,"counters")
        row["next_intervals"] = self.steps

    def run(self,link,seed,slots=16,first=0):
        n,source = self._select(slots)
        row,final = self._plans[n].run(link,seed,slots,first)
        self._observe(slots,n,source,row)
        return row,final

    def run_groups(self,link,seeds,slots=16,first=0,*,batch_size=256):
        """Return ordered (row, populations) pairs, one per independent seed.

        The v35 and later servers expand each group's first state on the ARM. v34
        and undecided interval probes use ordinary single-group launches.
        """
        from .w7_groups import run
        return run(self,link,seeds,slots,first,batch_size)

    def verify(self,row,final):
        if row["intervals"] == 1:
            from stage3.run_w7_ddr import validate
            ref = self.base.reference(row["seed"],row["slots"],row["first"])
            validate(row,final,ref,self.program.sizes)
        else:
            self._plans[row["intervals"]].verify(row,final)


def compile_model(model,horizon,laws=None,*,bounds="auto",capacity=4096,steps=None,
                  selector="auto",history=None,variant=images.W7_DDR_ENVELOPE,cache=None):
    """Build an ensemble on a v34-v37 server. Use steps to fix the interval count.

    Auto selection reuses local work counters. Set history=False to start
    fresh, or pass a directory for isolated feedback. selector="v34" replays
    the original first-group rule without history. v36 and later enable the compiled
    model cache by default. Set cache=False or choose a cache directory.
    """
    if variant not in images.ENVELOPE_IMAGES:
        raise ValueError("expected a v34-v37 envelope server")
    if history is True:
        history = None
    if selector not in ("auto","v34"):
        raise ValueError("expected auto or v34 interval selection")
    if laws is None:
        model,laws = lower(model,horizon)
    nw = model.network
    if not laws or not set(laws).issubset(range(len(nw.reactions))):
        raise ValueError("expected varying rates indexed by original reaction")
    path = w7_compiled.location(cache,variant,nw,horizon,capacity,bounds,laws)
    if path is not None:
        cached = w7_compiled.load(path,variant)
        if cached is not None:
            return Adaptive(cached,steps,selector,history,path,horizon)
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
    program = ddr._compile(model,horizon,capacity,variant,lane,profile,planner=_layout)
    if program.upper_total > MAX_RATE:
        raise OverflowError("thinning bound sum overflow")
    classes = bytearray(len(program.order))
    for j,law in laws.items():
        classes[program.positions[j]] = groups[law]
    base = _assemble(program,shift,classes,table,groups)
    if path is not None:
        w7_compiled.save(path,base)
    return Adaptive(base,steps,selector,history,path,horizon)
