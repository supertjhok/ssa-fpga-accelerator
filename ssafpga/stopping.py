"""Sequential precision for bounded exact ensemble means. See docs/stopping.md."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class StopRule:
    """Absolute mean tolerance across every selected value and time.

    bounds must enclose every possible trajectory value, including rare events.
    Without them the supervisor requires a non-increasing total population.
    """

    atol: float
    batch: int = 256
    confidence: float = 0.95
    bounds: tuple[float, float] | None = None

    def __post_init__(self):
        if not math.isfinite(self.atol) or self.atol <= 0:
            raise ValueError("atol must be finite and positive")
        if type(self.batch) is not int or self.batch < 2:
            raise ValueError("first batch must be an integer >= 2")
        if not 0 < self.confidence < 1:
            raise ValueError("confidence must be strictly between zero and one")
        if self.bounds is not None:
            lo, hi = self.bounds
            if not 0 < hi - lo < math.inf:
                raise ValueError("bounds must be finite and increasing")

    def schedule(self, cap):
        if type(cap) is not int or not 2 <= cap < 2**31:
            raise ValueError("stopping requires a trajectory cap n in [2, 2**31)")
        targets = []
        k = self.batch
        while k < cap:
            targets.append(k)
            k *= 2
        return targets + [cap]

    def design(self, problem, outputs, cap):
        targets = self.schedule(cap)
        if not problem.plain or problem.lattice or not set(outputs).issubset(problem.species):
            raise ValueError("stopping supports plain nonspatial species counts")
        net = problem.network
        if self.bounds is None:
            if any(sum(r.products.values()) > sum(r.reactants.values()) for r in net.reactions):
                raise ValueError("cannot prove bounded counts. Supply true population bounds for every output")
            bounds = (0., float(sum(net.x0)))
        else:
            bounds = self.bounds
        return dict(method="empirical Bernstein", statistic="mean", targets=targets, cap=cap,
                    confidence=self.confidence, atol=self.atol, bounds=list(bounds),
                    support="declared" if self.bounds else "non-increasing population",
                    cells=len(outputs) * len(problem.times), looks=[], status="planned")

    def observe(self, design, moments):
        """Update a predeclared design with cumulative trajectory moments."""
        n, x, v = moments.n, moments.mean, moments.var
        targets, looks = design["targets"], design["looks"]
        if (design["status"] not in ("planned", "continue") or n != targets[len(looks)]
                or x.size != design["cells"]):
            raise ValueError("unexpected stopping look or output count")
        lo, hi = design["bounds"]
        # The empirical distribution itself must obey the declared support.
        eps = 1e-12 * max(1., abs(lo), abs(hi))
        if (not np.isfinite(x).all() or not np.isfinite(v).all() or (v < 0).any()
                or (x < lo - eps).any() or (x > hi + eps).any()
                or (moments.mu2 > (hi - x + eps) * (x - lo + eps)).any()):
            raise ValueError("sample moments inconsistent with the stopping bounds")
        # Maurer & Pontil (2009), Theorem 4, applied to both tails. Split
        # the error probability across all cells and planned looks up front.
        logterm = math.log(4 * x.size * len(targets) / (1 - self.confidence))
        radius = np.sqrt(2 * v * logterm / n) + 7 * (hi - lo) * logterm / (3 * (n - 1))
        lower, upper = np.maximum(lo, x - radius), np.minimum(hi, x + radius)
        worst = float(np.maximum(x - lower, upper - x).max())
        looks.append(dict(n=int(n), max_error=worst))
        status = "reached" if worst <= self.atol else "unresolved" if n == targets[-1] else "continue"
        design.update(status=status, lower=lower.tolist(), upper=upper.tolist(), max_error=worst,
                      reason={"reached": "absolute tolerance", "unresolved": "trajectory cap",
                              "continue": "collect next batch"}[status])
        return status != "continue"
