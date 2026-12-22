"""Adaptive MFK–SSA splitting for small, well-mixed mass action networks.

The fast subsystem admits an exact conditional mean/covariance flow and
an integer transition law. Mixed windows are approximate. See docs/mfk_hybrid.md.
"""
from __future__ import annotations

import math
import subprocess
import time
from functools import lru_cache

import numpy as np
from scipy.linalg import expm

from .engines import BATCHES, Problem
from .moments import Moments

from mfk import MFK  # study/ on sys.path via engines

_MAX_COUNT = 2**52
_MIN_COUNT = 64


def _linear(r):
    return r.order() <= 1 and sum(r.products.values()) <= 1 and r.c > 0 and bool(r.net())


def eligible(p: Problem) -> str | None:
    if p.lattice is not None or not p.plain or p.features - {"mass_action"}:
        return "requires plain nonspatial mass action without observables"
    if p.max_order > 2:
        return "requires order at most two"
    if p.N > 64:
        return "dense conditional MFK flow limited to 64 species"
    if not all(math.isfinite(t) for t in p.times):
        return "requires finite output times"
    if any(not (0 <= x <= _MAX_COUNT and int(x) == x) for x in p.network.x0):
        return "requires nonnegative integer counts up to 2**52"
    if any(not (math.isfinite(r.c) and r.c >= 0) for r in p.network.reactions):
        return "requires finite nonnegative rate constants"
    if not any(_linear(r) for r in p.network.reactions):
        return "needs a positive-rate immigration, death or single-molecule conversion"
    return None


def _flow(generator, h):
    """Columns of P are single-molecule distributions (last row is loss).

    The last column of the augmented exponential integrates immigration.
    It is not included in the single-molecule probabilities.
    """
    with np.errstate(over="raise", invalid="raise"):
        u = expm(generator * h)
    P, b = u[:-1, :-2], u[:-2, -1]
    if (not np.isfinite(u).all() or P.min() < -1e-12 or b.min() < -1e-12
            or np.max(abs(P.sum(axis=0) - 1)) > 1e-10):
        raise FloatingPointError("invalid conditional MFK flow")
    P = np.maximum(P, 0.)
    P /= P.sum(axis=0)
    return P, np.maximum(b, 0.)


def _moments(P, b, x):
    """Closed form of study/mfk.py's full affine MFK flow from (x, 0)."""
    q = P[:-1]
    mu = q @ x + b
    return mu, np.diag(mu) - (q * x) @ q.T


def _sample(rng, P, b, x):
    # Place a reachable category last. numpy assigns the residual there,
    # so roundoff cannot create an impossible loss in a conserved system.
    out = rng.poisson(b).astype(float)
    for i in np.flatnonzero(x):
        column = P[:, i]
        ids = np.flatnonzero(column)
        if len(ids) == 1:
            if ids[0] < len(x):
                out[ids[0]] += x[i]
        else:
            counts = rng.multinomial(int(x[i]), column[ids])
            if ids[-1] == len(x):
                ids, counts = ids[:-1], counts[:-1]
            out[ids] += counts
    return out


def run(p: Problem, n: int, seed: int, first: int = 0, *, timeout=None):
    """Return jackknife groups, work units and diagnostics for one CPU chunk."""
    started = time.monotonic()

    def check_time():
        if timeout is not None and time.monotonic() - started >= timeout:
            raise subprocess.TimeoutExpired("mfk_ssa", timeout)

    reason = eligible(p)
    if reason:
        raise ValueError(reason)
    if n <= 0:
        raise ValueError("n must be positive")
    check_time()
    m = MFK(p.model)
    change = m.S.toarray().astype(float)
    linear = np.array([_linear(r) for r in p.network.reactions])
    active = (m.c > 0) & np.any(change != 0, axis=0)
    diag = dict(mfk_steps=0, mixed_steps=0, ssa_events=0, repartitions=0,
                max_fast_channels=0, step_halvings=0, ssa_only_windows=0,
                numerical_fallbacks=0, unit="MFK steps + SSA events")

    @lru_cache(maxsize=128)
    def transition(channels, h):
        # (N species, absorbing loss, constant 1 for sources).
        g = np.zeros((m.N + 2, m.N + 2))
        for j in channels:
            src = m.ra[j] if m.m1[j] else -1
            g[:m.N, src] += change[:, j] * m.c[j]
            if src >= 0 and change[:, j].sum() < 0:
                g[m.N, src] += m.c[j]
        return _flow(g, h)

    def window(x, a, fast, slow, remaining):
        channels = tuple(np.flatnonzero(fast))
        mixed = slow.any()
        h = remaining
        if mixed:
            # Limit feedback from slow reactions that replenish fast reactants.
            loss = np.bincount(m.ra, weights=m.c * (fast & m.m1)).max()
            if loss > 0:
                h = min(h, 0.2 / loss)
        for _ in range(20):
            if h <= 0 or a[fast].sum() * h < 1:
                return None
            P, b = transition(channels, h)
            if not mixed:
                return h, P, b
            # Expected slow propensities including the covariance correction
            # for distinct reactant pairs and factorial moments for dimers.
            mu, cov = _moments(P, b, x)
            predicted = m.prop(mu, cov)[slow]
            if np.all(abs(predicted - a[slow]) * h <= 0.1 * (1 + h * a[slow])):
                return h, P, b
            h *= 0.5
            diag["step_halvings"] += 1
        return None

    def ssa(rng, x, duration, mask, limit=None):
        elapsed = 0.
        count = 0
        while elapsed < duration and count != limit:
            check_time()
            cdf = np.cumsum(np.where(mask, m.prop(x, None), 0.))
            if not math.isfinite(cdf[-1]):
                raise FloatingPointError("SSA propensity overflow")
            if cdf[-1] <= 0:
                return duration
            dt = rng.exponential() / cdf[-1]
            if elapsed + dt >= duration:
                return duration
            if elapsed + dt <= elapsed:
                raise FloatingPointError("SSA time resolution exhausted")
            elapsed += dt
            threshold = min(rng.random() * cdf[-1], np.nextafter(cdf[-1], 0.))
            x += change[:, np.searchsorted(cdf, threshold, side="right")]
            if x.max() > _MAX_COUNT:
                raise OverflowError("SSA count exceeds 2**52")
            diag["ssa_events"] += 1
            count += 1
        return elapsed

    def trajectory(rng, output):
        x = m.x0.copy()
        t = 0.
        previous = None
        for index, target in enumerate(p.times):
            while t < target:
                check_time()
                remaining = target - t
                a = m.prop(x, None)
                pool = np.where(m.m1, x[m.ra], m.c * remaining)
                fast = linear & (pool >= _MIN_COUNT) & (a * remaining >= 4)
                slow = active & ~fast
                step = None
                if fast.any():
                    try:
                        step = window(x, a, fast, slow, remaining)
                    except (FloatingPointError, np.linalg.LinAlgError):
                        diag["numerical_fallbacks"] += 1
                if step is None:
                    # Interrupt only at a genuine SSA event or a grid point.
                    fast.fill(False)
                    h = ssa(rng, x, remaining, active, limit=8)
                    diag["ssa_only_windows"] += 1
                else:
                    h, P, b = step
                    if slow.any():
                        ssa(rng, x, h / 2, slow)
                    x = _sample(rng, P, b, x)
                    if x.max() > _MAX_COUNT:
                        raise OverflowError("MFK count exceeds 2**52")
                    if slow.any():
                        ssa(rng, x, h / 2, slow)
                        diag["mixed_steps"] += 1
                    diag["mfk_steps"] += 1
                    diag["max_fast_channels"] = max(diag["max_fast_channels"], int(fast.sum()))
                if previous is not None and not np.array_equal(previous, fast):
                    diag["repartitions"] += 1
                previous = fast
                if t + h <= t:
                    raise FloatingPointError("MFK window below time resolution")
                t = target if h == remaining else t + h
            output[index] = x

    # Bound sample storage independently of the requested ensemble size.
    groups = min(n, BATCHES)
    k = len(p.times) * m.N
    parts = [Moments.empty(k) for _ in range(groups)]
    block = max(1, min(1024, 1_000_000 // k))
    for start in range(0, n, block):
        X = np.empty((min(n - start, block), len(p.times), m.N))
        for i, row in enumerate(X):
            check_time()
            trajectory(np.random.default_rng([seed, (first or 0) + start + i]), row)
        for j in range(min(groups, len(X))):
            g = (start + j) % groups
            parts[g] = parts[g].merge(Moments.from_samples(X[j::groups].reshape(-1, k)))
    check_time()
    return parts, float(diag["ssa_events"] + diag["mfk_steps"]), diag
