"""Reference engine for the model IR (docs/work_plan.md W2, W3, W3b).
Exact SSA for discrete models. Slow (about 1e6 events/s per process at constant volume, 2-3e5 with
growth); its job is to be right, so the faster engines can be checked against it, and to run
models no other engine covers yet.

Algorithm: the direct method, with exact thinning (Lewis-Shedler, as tRSSA/Extrande use it) where
propensities change between reactions (a varying volume, explicit time dependence):
- the run is cut into windows that end at the next output time, time event, division, the end,
  when a varying volume has changed by DV_MAX (1 %), or after TWIN (T/100) if a law reads t;
- within a window each propensity is bounded over the window: mass action by its value times the
  largest volume factor (volumes are monotone within a window), programs by interval arithmetic
  over the window's time and volume ranges (compiler/ir.py run_interval);
- candidates come at the bound's rate and are accepted with probability a(t) / bound, the reaction
  chosen in proportion to the propensities at the candidate time. Models without such dependence
  take every candidate (the bound is the propensity): the plain direct method.
Division: at the time V reaches `at`, every species of the compartment goes to Binomial(n, 1/2)
except the kept (replicated) ones, and V to `reset` (one daughter followed). Time events fire at
their time; state events on a false -> true change of the trigger, checked after every reaction
and at every window end (exact for triggers on counts and parameters). Triggers that read t or a
varying volume (clocks, forcing) change between reactions: their first crossing in each step is
located by interval subdivision (run_interval over the step, then halves) down to 1e-13 relative,
and the pending candidate is dropped (memoryless). After an event fires its trigger is re-read with
the new values (re-armed at once if now false), and events its assignments trigger fire in cascade.
Random draws (SBML distrib) in assignments use the trajectory's generator; species no reaction
touches keep real values, the others are rounded.

With rate rules the process is piecewise deterministic. A numerical ODE solver advances the
continuous state and integrated total propensity together, stopping at each stochastic firing.

Not covered (the engine is not eligible): volume laws given as programs, events that assign a
compartment, unsupported parts.
"""
from __future__ import annotations

import math
import sys

import numpy as np

from .config import ROOT

if str(ROOT / "compiler") not in sys.path:
    sys.path.insert(0, str(ROOT / "compiler"))

import ir as _ir  # noqa: E402

DV_MAX = 0.01
TWIN = 0.01             # window length for laws that read t, as a fraction of T
SUPPORTS = frozenset({"mass_action", "order3", "parameter_scales", "rational", "general_law", "time_dependent",
                      "volume_exponential", "volume_linear", "division", "time_event", "state_event",
                      "observables", "continuous_trigger", "draws", "lattice", "rate_rule"})
TOL = 1e-13             # crossing times, relative
ODE_RTOL, ODE_ATOL = 1e-9, 1e-11


def why_not(m: "_ir.ModelIR") -> str | None:
    """None if this engine covers the model, else the reason."""
    extra = m.features - SUPPORTS
    if extra:
        return "not covered: " + ", ".join(sorted(extra))
    if m.rate_rules:
        return _ir.rate_rule_reason(m)
    for e in m.events:
        if any(a.target == "compartment" for a in e.assignments):
            return f"event {e.id} assigns a compartment"
    return None


class _Sim:
    def __init__(self, m: "_ir.ModelIR"):
        self.m = m
        self.M, self.N = len(m.reactions), len(m.species)
        self.varying = [c for c in m.compartments if c.varies]
        vary = {c.id for c in self.varying}
        self.net = [list(r.net.items()) for r in m.reactions]
        self.ma = []          # (j, c, [(i, k)], [(scale kind, id, e)])
        self.prog = []        # (j, code, needs a window bound)
        for j, r in enumerate(m.reactions):
            if isinstance(r.prop, _ir.MassAction):
                sc = [(s.split(":", 1)[0], s.split(":", 1)[1], e) for s, e in r.prop.scales.items()]
                self.ma.append((j, r.prop.c, list(r.prop.pattern.items()), sc))
            else:
                rd = _ir.reads(r.prop.code)
                self.prog.append((j, r.prop.code, rd["t"] or bool(rd["V"] & vary)))
        self.tdep = any(w and _ir.reads(code)["t"] for _, code, w in self.prog)
        self.thin = bool(self.varying) or any(w for _, _, w in self.prog)
        self.comp_species = {}
        for c in m.compartments:
            keep = set(c.division.keep) if c.division else set()
            self.comp_species[c.id] = [i for i, s in enumerate(m.species_compartment) if s == c.id and i not in keep]
        self.obs = [o.code for o in m.observables]
        self.free = m.free_species()
        self.cont = {k for k, e in enumerate(m.events) if "state" in e.trigger
                     and (_ir.reads(e.trigger["state"])["t"] or _ir.reads(e.trigger["state"])["V"] & vary)}

    def props(self, x, t, vol, par, out, strict=False):
        for j, c, pat, sc in self.ma:
            a = c
            for i, k in pat:
                n = x[i]
                if k == 1:
                    a *= n
                elif n < k:
                    a = 0.0
                    break
                else:
                    a *= math.comb(int(n), k)
            if a and sc:
                for kind, sid, e in sc:
                    a *= (vol[sid] if kind == "V" else par[sid]) ** e
            out[j] = a
        for j, code, _ in self.prog:
            a = _ir.run(code, x, t, vol, par)
            out[j] = a if strict or a > 0.0 else 0.0
        if strict and any(not math.isfinite(a) or a < 0 for a in out):
            raise ValueError("invalid stochastic propensity during rate rule integration")
        return out

    def bounds(self, a, x, t, wend, vol, vlo, vhi, par):
        """Upper bounds over [t, wend] with the state x fixed (a: the propensities at t, volumes vol;
        each volume is monotone over the window, between vlo and vhi)."""
        b = list(a)
        for j, c, pat, sc in self.ma:
            if a[j] > 0:
                for kind, sid, e in sc:
                    if kind == "V":
                        b[j] *= max((vlo[sid] / vol[sid]) ** e, (vhi[sid] / vol[sid]) ** e)
        for j, code, w in self.prog:
            if w:
                hi = _ir.run_interval(code, x, x, t, wend, vlo, vhi, par)[1]
                if not math.isfinite(hi):
                    raise ValueError(f"reaction {self.m.reactions[j].id}: propensity unbounded over a window")
                b[j] = max(hi, 0.0)
        return b

    @staticmethod
    def vol_at(c, tau):
        L = c.law
        return c.size * math.exp(L.rate * tau) if L.kind == "exponential" else c.size + L.rate * tau

    @staticmethod
    def tau_for(c, v):
        """time since birth at which V reaches v (inf if never)"""
        L = c.law
        if L.kind == "exponential":
            return math.log(v / c.size) / L.rate if L.rate > 0 and v > c.size else math.inf
        return (v - c.size) / L.rate if L.rate > 0 and v > c.size else math.inf

    def first_change(self, code, cur, a, b, x, par, vols):
        """Earliest time in (a, b] where bool(trigger) != cur, the state fixed; None if none.
        vols(t) gives the volumes (monotone in t)."""
        stack, budget = [(a, b)], 4000
        while stack and budget:
            budget -= 1
            lo, hi = stack.pop()
            v1, v2 = vols(lo), vols(hi)
            ilo, ihi = _ir.run_interval(code, x, x, lo, hi, {k: min(v1[k], v2[k]) for k in v1},
                                        {k: max(v1[k], v2[k]) for k in v1}, par)
            if (ilo > 0 or ihi < 0) if cur else (ilo == 0 and ihi == 0):
                continue
            if hi - lo <= TOL * max(1.0, abs(hi)):
                if bool(_ir.run(code, x, hi, v2, par)) != cur:
                    return hi
                continue
            mid = 0.5 * (lo + hi)
            stack.append((mid, hi))
            stack.append((lo, mid))
        if not budget and bool(_ir.run(code, x, b, vols(b), par)) != cur:
            return b
        return None

    def rate_trajectory(self, rng, times):
        """Solve dH/dt = sum(a) until H reaches an independent Exp(1). After each jump
        restart from the root with the new counts, so the ODE can depend on the jump history.
        Output times sample dense interpolation and never reset the hazard or consume draws."""
        from scipy.integrate import solve_ivp

        m = self.m
        x, par = list(m.x0), dict(m.parameters)
        vol = {c.id: c.size for c in m.compartments}
        targets = [(x, int(r.id)) if r.target == "species" else (par, r.id) for r in m.rate_rules]
        y = [state[key] for state, key in targets] + [0.0]
        a = [0.0] * self.M
        out = np.empty((len(times), self.N + len(self.obs)))
        ki, events = 0, 0
        t, T = 0.0, times[-1]

        def install(z):
            for (state, key), value in zip(targets, z):
                state[key] = float(value)

        def rhs(tt, z):
            install(z)
            dy = [_ir.run(r.code, x, tt, vol, par) for r in m.rate_rules]
            dy.append(sum(self.props(x, tt, vol, par, a, strict=True)))
            if not all(map(math.isfinite, dy)):
                raise ValueError("non-finite derivative during rate rule integration")
            return dy

        def firing(tt, z):
            return z[-1] - threshold

        firing.terminal = True
        firing.direction = 1

        def record(k):
            if any(state is x and x[key] < -ODE_ATOL for state, key in targets):
                raise ValueError("negative continuous species in solver output")
            out[k, :self.N] = x
            for q, code in enumerate(self.obs):
                out[k, self.N + q] = _ir.run(code, x, times[k], vol, par)
            if not np.isfinite(out[k]).all():
                raise ValueError("non-finite output during rate rule integration")

        while t < T:
            threshold = rng.exponential()
            sol = solve_ivp(rhs, (t, T), y, method="DOP853", rtol=ODE_RTOL, atol=ODE_ATOL,
                            max_step=TWIN * T, dense_output=True, events=firing)
            if not sol.success or sol.t[-1] <= t:
                raise ValueError(f"rate rule integration failed to advance from {t}: {sol.message}")
            t = sol.t[-1]
            for i, (state, key) in enumerate(targets):
                if state is x and np.any(sol.y[i] < -ODE_ATOL):
                    raise ValueError(f"negative continuous species {m.species[key]}")
            while ki < len(times) and times[ki] < t:
                install(sol.sol(times[ki]))
                record(ki)
                ki += 1
            y = sol.y[:, -1].copy()
            install(y)
            if sol.status == 1:
                total = sum(self.props(x, t, vol, par, a, strict=True))
                if total <= 0:
                    raise ValueError("zero propensity at an integrated hazard crossing")
                u = rng.random() * total
                for j, rate in enumerate(a):
                    u -= rate
                    if u < 0:
                        break
                for i, d in self.net[j]:
                    x[i] += d
                    if x[i] < 0:
                        raise ValueError(f"reaction {m.reactions[j].id} makes {m.species[i]} negative")
                events += 1
                y[-1] = 0.0
        while ki < len(times):
            record(ki)
            ki += 1
        return out.reshape(-1), events

    def trajectory(self, rng, times):
        if self.m.rate_rules:
            return self.rate_trajectory(rng, times)
        m = self.m
        x = list(m.x0)
        par = dict(m.parameters)
        vol = {c.id: c.size for c in m.compartments}
        birth = {c.id: 0.0 for c in self.varying}
        t, T = 0.0, times[-1]
        twin = TWIN * T if self.tdep else math.inf
        tev = sorted((e.trigger["time"], k) for k, e in enumerate(m.events) if "time" in e.trigger)
        sev = [(k, e) for k, e in enumerate(m.events) if "state" in e.trigger]
        sev_prev = {k: e.initial_value for k, e in sev}
        a = [0.0] * self.M
        out = np.empty((len(times), self.N + len(self.obs)))
        ki, ti = 0, 0
        events = 0

        def record(k):
            out[k, :self.N] = x
            for q, code in enumerate(self.obs):
                out[k, self.N + q] = _ir.run(code, x, t, vol, par)

        free = self.free

        def fire(e):
            vals = [(asg, _ir.run(asg.code, x, t, vol, par, rng)) for asg in e.assignments]
            for asg, v in vals:
                if asg.target == "species":
                    i = int(asg.id)
                    x[i] = v if i in free else max(0, int(round(v)))
                else:
                    par[asg.id] = v

        def check_state():
            """fires events whose trigger went false -> true, in cascade; True if any fired"""
            any_ = False
            for _ in range(1000):
                fired = False
                for k, e in sev:
                    cur = bool(_ir.run(e.trigger["state"], x, t, vol, par))
                    if cur and not sev_prev[k]:
                        fire(e)
                        fired = any_ = True
                        cur = bool(_ir.run(e.trigger["state"], x, t, vol, par))
                    sev_prev[k] = cur
                if not fired:
                    break
            return any_

        cont = [(k, m.events[k].trigger["state"]) for k in sorted(self.cont)]

        def vols_at(tt):
            v = dict(vol)
            for c in self.varying:
                v[c.id] = self.vol_at(c, tt - birth[c.id])
            return v

        def crossing(t1):
            """first change of a continuous trigger in (t, t1], or None"""
            best = None
            for k, code in cont:
                tx = self.first_change(code, sev_prev[k], t, min(t1, best) if best is not None else t1, x, par, vols_at)
                if tx is not None and (best is None or tx < best):
                    best = tx
            return best

        check_state()
        while ki < len(times) and times[ki] <= 0.0:
            record(ki)
            ki += 1
        while t < T:
            # window end: next output, time event, division, end, a 1 % volume change, TWIN
            wend = min(times[ki] if ki < len(times) else T, t + twin)
            if ti < len(tev):
                wend = min(wend, tev[ti][0])
            for c in self.varying:
                if c.division:
                    wend = min(wend, birth[c.id] + self.tau_for(c, c.division.at))
                wend = min(wend, birth[c.id] + self.tau_for(c, vol[c.id] * (1 + DV_MAX)))
            wend = max(wend, t)
            self.props(x, t, vol, par, a)
            if self.thin:
                vend = {c.id: self.vol_at(c, wend - birth[c.id]) for c in self.varying}
                vlo = {k: min(vol[k], v) for k, v in vend.items()}
                vhi = {k: max(vol[k], v) for k, v in vend.items()}
                for c in m.compartments:
                    vlo.setdefault(c.id, vol[c.id])
                    vhi.setdefault(c.id, vol[c.id])
                B = sum(self.bounds(a, x, t, wend, vol, vlo, vhi, par))
            else:
                B = sum(a)
            while True:
                tc = t + rng.exponential(1.0 / B) if B > 0.0 else math.inf
                if cont:
                    tx = crossing(min(tc, wend))
                    if tx is not None:                 # a trigger changes before the candidate
                        t = tx
                        for c in self.varying:
                            vol[c.id] = self.vol_at(c, t - birth[c.id])
                        check_state()
                        break
                if tc >= wend:
                    t = wend
                    break
                t = tc
                if self.thin:
                    for c in self.varying:
                        vol[c.id] = self.vol_at(c, t - birth[c.id])
                    self.props(x, t, vol, par, a)
                    tot = sum(a)
                    if rng.random() * B >= tot:
                        continue                       # thinned: no reaction, same bound
                    u = rng.random() * tot
                else:
                    tot = B
                    u = rng.random() * tot
                acc = 0.0
                for j in range(self.M):
                    acc += a[j]
                    if u < acc:
                        break
                for i, d in self.net[j]:
                    x[i] += d
                events += 1
                if sev:
                    check_state()
                if self.thin:
                    break                              # new window: bounds from the new state
                self.props(x, t, vol, par, a)
                B = sum(a)
            # at the window end
            for c in self.varying:
                vol[c.id] = self.vol_at(c, t - birth[c.id])
                if c.division and vol[c.id] >= c.division.at * (1 - 1e-12) and t - birth[c.id] > 0:
                    for i in self.comp_species[c.id]:
                        x[i] = int(rng.binomial(x[i], 0.5)) if x[i] > 0 else 0
                    # restart the law where V = reset: V(tau) = reset at tau = t - birth
                    L = c.law
                    tau0 = math.log(c.division.reset / c.size) / L.rate if L.kind == "exponential" \
                        else (c.division.reset - c.size) / L.rate
                    birth[c.id] = t - tau0
                    vol[c.id] = c.division.reset
            while ti < len(tev) and tev[ti][0] <= t:
                fire(m.events[tev[ti][1]])
                ti += 1
            if sev:
                check_state()
            while ki < len(times) and times[ki] <= t:
                record(ki)
                ki += 1
        while ki < len(times):
            record(ki)
            ki += 1
        return out.reshape(-1), events


def simulate(ir_json: dict, times: list[float], n: int, seed: int, first: int = 0) -> tuple[np.ndarray, int]:
    """n trajectories; trajectory i uses the generator seeded (seed, first + i). Returns the samples
    (n x len(times) * values) and the total events."""
    m = _ir.ModelIR.from_json(ir_json)
    reason = why_not(m)
    if reason:
        raise ValueError(reason)
    if m.rate_rules and (not len(times) or any(not math.isfinite(t) or t < 0 for t in times)
                         or any(a > b for a, b in zip(times, times[1:]))):
        raise ValueError("rate rules require a finite nondecreasing grid of nonnegative times")
    sim = _Sim(m)
    X = np.empty((n, len(times) * (sim.N + len(sim.obs))))
    ev = 0
    for i in range(n):
        rng = np.random.default_rng([seed, first + i])
        X[i], e = sim.trajectory(rng, times)
        ev += e
    return X, ev
