"""Nonlinear laws of several counts, or of a volume or parameter that changes, on rate tables of revision 5
(docs/rational_lane.md, "Laws of several counts"): find for a law f the form

    f(x, window) = F g(wa x_a + wb x_b)        F = C,  C x_m,  or a second table g2(w2 x_c)

with C, wa, wb constant in a window and g, g2 the same in all of them. The form is found from the law's exact
derivatives, not from how it is written: h depends on x_a + r x_b alone if and only if (dh/dx_b) / (dh/dx_a) is the
same number r everywhere. A window changes the law by a scale of g's argument and a factor if its elasticity curve
only shifts. Whatever is found is then checked, in the lane's own arithmetic, against the law in every window.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np

from ssa_model import rate_table as R

CMAX = R.XMAX
TOL_TABLE = 1e-5               # a table against g, anywhere in its range
TOL_LAW = 3e-5                 # the lane's propensity against the law: the table and two roundings to 17 bits
TOL_VOLUME = 2e-4              # the same for a law that reads a changing volume, whose small counts use fewer bits of the
                               # table's argument; the supervisor measures what this does to the results (window_error.py)
_EXACT = 1e-8                  # agreement of two expressions that should be the same function


class NoForm(ValueError):
    pass


# ---- the law and its derivatives ----------------------------------------------------------------------

def smooth(code, x: dict, vol: dict, par: dict):
    """(value, {species: derivative}) of an IR program at arrays of counts (forward differentiation)."""
    st = []
    one = lambda v: (np.asarray(v, float), {})  # noqa: E731

    def lin(v, *terms):
        g: dict = {}
        for k, d in terms:
            for i, e in d.items():
                g[i] = g.get(i, 0.0) + k * e
        return v, g
    with np.errstate(all="ignore"):
        for op in code:
            o = op[0]
            if o == "n":
                st.append((np.asarray(x[op[1]], float), {op[1]: 1.0}))
            elif o in ("c", "p", "V"):
                st.append(one(op[1] if o == "c" else par[op[1]] if o == "p" else vol[op[1]]))
            elif o in ("+", "-", "*", "/", "^"):
                (b, db), (a, da) = st.pop(), st.pop()
                if o == "+":
                    st.append(lin(a + b, (1.0, da), (1.0, db)))
                elif o == "-":
                    st.append(lin(a - b, (1.0, da), (-1.0, db)))
                elif o == "*":
                    st.append(lin(a * b, (b, da), (a, db)))
                elif o == "/":
                    st.append(lin(a / b, (1 / b, da), (-a / b ** 2, db)))
                else:
                    terms = [(b * a ** (b - 1), da)] if da else []
                    st.append(lin(a ** b, *terms, *([(a ** b * np.log(a), db)] if db else [])))
            elif o in ("neg", "exp", "log", "sin", "cos", "tan", "tanh"):
                a, da = st.pop()
                v, k = {"neg": lambda: (-a, -1.0), "exp": lambda: (np.exp(a), np.exp(a)), "log": lambda: (np.log(a), 1 / a),
                        "sin": lambda: (np.sin(a), np.cos(a)), "cos": lambda: (np.cos(a), -np.sin(a)),
                        "tan": lambda: (np.tan(a), 1 / np.cos(a) ** 2),
                        "tanh": lambda: (np.tanh(a), 1 - np.tanh(a) ** 2)}[o]()
                st.append(lin(v, (k, da)))
            else:
                raise NoForm("switches between cases or rounds, which only a table of one count at fixed volume can hold")
    return st[0]


def _spread(v) -> float:
    """Largest relative distance from the median."""
    m = np.median(v)
    return float(np.max(np.abs(v - m)) / abs(m)) if len(v) and m and np.all(np.isfinite(v)) else math.inf


# ---- one table's argument ----------------------------------------------------------------------------

@dataclass
class Factor:
    """g(x_a + r x_b) in one state, evaluated along x_a : x_b = r : 1, the other counts fixed at `at`; over x_m."""
    code: list
    a: int
    b: int
    m: int                      # divide by this count (-1: no)
    at: dict

    def ratio(self, state) -> float:
        """r of a state, from the derivatives; NoForm if it is not one number."""
        if self.b < 0:
            return 0.0
        x = _points([self.a, self.b, *self.at])
        x.update({i: np.full_like(x[self.a], v) for i, v in self.at.items()})
        h, d = _over(smooth(self.code, x, *state), x, self.m)
        ea, eb = d[self.a] * x[self.a] / h, d[self.b] * x[self.b] / h
        ok = (np.abs(ea) > 1e-5) & (np.abs(eb) > 1e-5)
        r = (d[self.b] / d[self.a])[ok]
        if ok.sum() < 20 or _spread(r) > 1e-6 or np.median(r) <= 0:
            raise NoForm("")
        return float(np.median(r))

    def line(self, v, state, r):
        """(g, dg/dv) at x_a + r x_b = v."""
        v = np.asarray(v, float)
        x = {i: np.full_like(v, c) for i, c in self.at.items()}
        x[self.a] = v if self.b < 0 else v / 2
        if self.b >= 0:
            x[self.b] = v / (2 * r)
        h, d = _over(smooth(self.code, x, *state), x, self.m)
        dv = d.get(self.a, 0.0) * (1.0 if self.b < 0 else 0.5) + (d.get(self.b, 0.0) / (2 * r) if self.b >= 0 else 0.0)
        return np.broadcast_to(h, v.shape), np.broadcast_to(dv, v.shape)

    def g(self, v, state, r):
        """g at an array of v >= 0; at v = 0 its limit if x_m divides out only there."""
        y = np.array(self.line(v, state, r)[0], float)
        bad = ~np.isfinite(y) & (np.asarray(v) == 0)
        if bad.any():
            y[bad] = self.line(np.array([1e-9]), state, r)[0][0]
        return y


def _points(ids, n: int = 240) -> dict:
    rng = np.random.default_rng(5)
    return {i: 2.0 * 10 ** rng.uniform(0, math.log10(CMAX / 2), n) for i in ids}


def _over(fd, x, m):
    """f / x_m and its derivatives."""
    f, d = fd
    d = {i: np.broadcast_to(np.asarray(e, float), np.shape(f)) for i, e in d.items()}
    if m < 0:
        return f, d
    with np.errstate(all="ignore"):
        h = f / x[m]
        return h, {i: (e - (h if i == m else 0.0)) / x[m] for i, e in {m: np.zeros_like(h), **d}.items()}


_GRID = 2.0 * 2 ** np.linspace(0, 17, 120)


def _shift(fac: Factor, ref, r0, state, r, tries) -> tuple[float, float]:
    """(factor, scale) with g_state(v) = factor g_ref(scale v)."""
    y, dy = fac.line(_GRID, state, r)

    def test(s):
        q = y / fac.line(s * _GRID, ref, r0)[0]
        return (float(np.median(q)), s) if _spread(q) < _EXACT else None
    for s in tries:
        if (hit := test(s)):
            return hit
    # the elasticity v g'/g of the state is the reference's at scale v
    e = _GRID * dy / y
    k = int(np.argmax(np.abs(np.gradient(e))))
    v = _GRID[k]
    s = 2.0 ** np.linspace(-14, 14, 1121)

    def off(c):
        q, dq = fac.line(np.atleast_1d(c) * v, ref, r0)
        return np.atleast_1d(c) * v * dq / q - e[k]
    z = off(s)
    for i in np.flatnonzero(z[:-1] * z[1:] <= 0):
        lo, hi = s[i], s[i + 1]
        for _ in range(60):
            mid = math.sqrt(lo * hi)
            if off(lo)[0] * off(mid)[0] <= 0:
                hi = mid
            else:
                lo = mid
        if (hit := test(math.sqrt(lo * hi))):
            return hit
    raise NoForm("")


# ---- a law in all its states -----------------------------------------------------------------------------

@dataclass
class Law:
    """A law's tables and arguments, and its constant and weights in any state (vol, par)."""
    code: list
    free: list
    mode: int
    m: int
    facs: list
    ref: tuple
    r0: list
    unit: list = field(default_factory=list)        # argument units per count of x_a in the reference state
    tables: list = field(default_factory=list)
    error: float = 0.0
    tol: float = TOL_LAW

    @property
    def args(self) -> list[R.Arg]:
        f = self.facs[0]
        first = R.Arg(f.a, f.b, self.mode, self.m)
        return [first] + [R.Arg(g.a, g.b) for g in self.facs[1:]]

    def scales(self, state) -> tuple[float, list]:
        """(C, [(scale, r) per table]) of a state."""
        tries = [1.0] + sorted({self.ref[0][c] / v for c, v in state[0].items() if v != self.ref[0][c]})
        c, out = 1.0, []
        for fac, r0 in zip(self.facs, self.r0):
            r = fac.ratio(state)
            k, s = _shift(fac, self.ref, r0, state, r, tries)
            c *= k
            out.append((s, r))
        if self.mode == 2:                      # each factor's curve holds the other one at a fixed count
            x = {i: np.array([1000.0]) for i in self.free}
            c = float(smooth(self.code, x, *state)[0][0]
                      / np.prod([fac.g(np.array([1000.0 * s]), self.ref, r0)[0] for fac, r0, (s, _) in zip(self.facs, self.r0, out)])
                      * self._norm())
            if abs(c - 1) > 1e-7:
                raise NoForm("is a product of two nonlinear factors whose common rate changes with time")
            c = 1.0
        return c, out

    def _norm(self) -> float:
        """g1 g2 / f of the reference state (the two curves share f's constant)."""
        x = {i: np.array([1000.0]) for i in self.free}
        return float(np.prod([fac.g(np.array([1000.0]), self.ref, r0)[0] for fac, r0 in zip(self.facs, self.r0)])
                     / smooth(self.code, x, *self.ref)[0][0])

    def window(self, state) -> tuple[float, list[tuple[int, int]]]:
        """(C, weights per table) of a state."""
        c, sc = self.scales(state)
        ws = []
        for (s, r), u in zip(sc, self.unit):
            wa, wb = round(s * u * R.W_ONE), round(s * u * r * R.W_ONE)
            if wa + wb > R.W_SUM:
                raise NoForm("needs a wider argument than the table has")
            ws.append((wa, wb))
        return c, ws

    def lane(self, x: dict, c: float, ws) -> np.ndarray:
        """The lane's propensity at integer counts, without the constant's own rounding."""
        out = None
        for tab, fac, (wa, wb) in zip(self.tables, self.facs, ws):
            u = wa * x[fac.a].astype(np.int64)
            if fac.b >= 0:
                u = u + wb * x[fac.b].astype(np.int64)
            y = tab.values_at(u >> R.WF - R.TB)
            out = y if out is None else out * y
        return out * c * (x[self.m] if self.mode == 1 else 1.0)


def _fit(fac: Factor, ref, r0, whole: bool, unit: float, lo: float, hi: float, scale: float):
    """The table of scale g(u / unit), checked over arguments lo .. hi and at 0."""
    try:
        tab = R.fit(lambda u: scale * fac.g(np.asarray(u, float) / unit, ref, r0), R.FULL, not whole, True)
    except ValueError as e:
        raise NoForm(f"does not fit a rate table: {e}") from None
    if whole:
        u = np.arange(int(hi) + 1, dtype=np.int64) << R.TB
    else:
        rng = np.random.default_rng(3)
        x0, n = np.array([R.segment(a) for a in range(R.FULL)]).T
        v = (x0[:, None] + n[:, None] * np.concatenate([[0.0, 0.999], rng.random(30)])).ravel()
        u = np.floor(np.concatenate([[0.0], v[(v >= lo) & (v <= hi)]]) * (1 << R.TB)).astype(np.int64)
    want, got = scale * fac.g(u / (unit * (1 << R.TB)), ref, r0), tab.values_at(u)
    top = float(np.max(want))
    err = np.abs(got - want)
    bad = ~(err <= np.maximum(TOL_TABLE * want, 1e-30 * top))
    if bad.any():
        raise NoForm(f"is not followed by a rate table (relative error {np.nanmax(err[bad] / want[bad]):.1e} "
                     f"near an argument of {u[bad][0] / (unit * (1 << R.TB)):.4g})")
    live = want > 1e-30 * top
    return tab, float(np.max(err[live] / want[live]))


def _structures(code, free, eats, ref):
    """Candidate (mode, m, factors), best first."""
    x = _points(free)
    f = smooth(code, x, *ref)
    if not np.all(np.isfinite(f[0])) or np.any(f[0] < 0):
        raise NoForm("is negative or not finite at some counts")
    if not np.any(f[0] > 0):
        raise NoForm("is zero")
    first = [i for i in free if i in eats]
    for m in [*first, -1, *(i for i in free if i not in eats)]:
        h, d = _over(f, x, m)
        dep = [i for i in d if np.max(np.abs(d[i] * x[i] / h)) > 1e-9]
        at = {i: 1000.0 for i in free if i not in dep}
        if len(dep) > 2 or (m >= 0 and m not in d):
            continue
        dep = dep or [free[0]]
        at.pop(dep[0], None)
        fac = Factor(code, dep[0], dep[1] if len(dep) > 1 else -1, m, at)
        try:
            r = fac.ratio(ref)
            if r > 1:                           # the larger weight first
                fac = Factor(code, fac.b, fac.a, m, at)
                fac.ratio(ref)
        except NoForm:
            continue
        yield (1 if m >= 0 else 0), m, [fac]
    if len(free) == 2:
        a, b = free
        mid = {i: np.full_like(x[i], 1000.0) for i in free}
        va, vb, v0 = (smooth(code, y, *ref)[0] for y in ({a: x[a], b: mid[b]}, {a: mid[a], b: x[b]}, mid))
        if np.all(v0 > 0) and np.all(f[0] > 0) and np.max(np.abs(va * vb / (v0 * f[0]) - 1)) < _EXACT:
            yield 2, -1, [Factor(code, a, -1, -1, {b: 1000.0}), Factor(code, b, -1, -1, {a: 1000.0})]


def _build(code, free, eats, states) -> Law:
    ref, why = states[0], ""
    for mode, m, facs in _structures(code, free, eats, ref):
        try:
            law = Law(code, free, mode, m, facs, ref, [fac.ratio(ref) for fac in facs])
            if any(s[0] != ref[0] for s in states):
                law.tol = TOL_VOLUME
            sc = [law.scales(s)[1] for s in states]
            norm = law._norm() if mode == 2 else 1.0
            for k, (fac, r0) in enumerate(zip(facs, law.r0)):
                s = np.array([row[k][0] for row in sc])
                r = np.array([row[k][1] for row in sc])
                whole = bool(np.all(s == 1.0) and np.ptp(r) < 1e-9)
                if whole and r0 and abs(1 / r0 - round(1 / r0)) < 1e-9 and 1 + round(1 / r0) <= 16:
                    unit = float(round(1 / r0))              # x_a counts for a whole number of x_b
                elif whole and not r0:
                    unit = 1.0
                else:
                    whole, unit = False, 15.99 / float(np.max(s * (1 + r)))
                lo = float(np.min(s * np.where(r > 0, np.minimum(1, r), 1))) * unit
                hi = min(float(np.max(s * (1 + r))) * unit * CMAX, float((1 << 21) - 1))
                tab, err = _fit(fac, ref, r0, whole, unit, lo, hi, 1 / norm if k == 1 else 1.0)
                law.unit.append(unit)
                law.tables.append(tab)
                law.error = max(law.error, err)
            for s in states:
                check(law, eats, s, *law.window(s))
            return law
        except NoForm as e:
            why = why or str(e)
    raise NoForm(why or "does not have the form (constant, count or second table) x function of a weighted sum of two counts")


def check(law: Law, eats: dict, state, c, ws) -> None:
    """The lane's propensity against the law, at counts of all sizes and at zero; and zero when a consumed count runs out."""
    rng = np.random.default_rng(9)
    n = 400
    x = {i: np.where(rng.random(n) < 0.3, rng.integers(1, 12, n), (10 ** rng.uniform(0, math.log10(CMAX), n)).astype(np.int64))
         for i in law.free}
    for k, i in enumerate(law.free):                     # each count at zero, then all of them
        x[i][20 * k:20 * (k + 1)] = 0
        x[i][-1] = 0
    want, got = np.array(np.broadcast_to(smooth(law.code, x, *state)[0], n)), law.lane(x, c, ws)
    want[np.isnan(want)] = 0.0                           # 0 / 0 at an empty count: no engine fires there
    bad = ~(np.abs(got - want) <= np.maximum(law.tol * want, 1e-25 * np.max(want)))
    if bad.any():
        k = int(np.argmax(bad))
        raise NoForm("is not followed by its rate table at counts " + ", ".join(str(int(x[i][k])) for i in law.free))
    for s, need in eats.items():
        for v in range(need):
            y = {i: np.full(1, v) if i == s else np.array([CMAX]) for i in law.free}
            zero = law.mode == 1 and law.m == s and v == 0
            for tab, fac, (wa, _) in zip(law.tables, law.facs, ws):
                zero |= fac.a == s and fac.b < 0 and tab.values_at(np.array([wa * v >> R.WF - R.TB]))[0] == 0
            if not zero:
                f = float(np.asarray(smooth(law.code, y, *state)[0]).ravel()[0])
                raise NoForm(f"may fire at count {v or 'zero'} of a species it consumes" + ("" if f else ", within rounding"))


@lru_cache(maxsize=256)
def _law(key: str):
    code, free, eats, states = json.loads(key)
    try:
        return _build(code, free, {int(k): v for k, v in eats.items()}, [tuple(s) for s in states])
    except NoForm as e:
        return str(e)


def law(code, free, eats: dict, states) -> Law:
    """The form of a law in all its states [(volumes, parameters), ...]; NoForm with the reason."""
    out = _law(json.dumps([code, sorted(free), eats, states]))
    if isinstance(out, str):
        raise NoForm(out)
    return out
