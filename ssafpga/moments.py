"""Ensemble moments up to the 4th, merged exactly across engines and chunks.

Every engine prints, with SSA_MOMENTS set, the central sums of include/ssa_moments.h:
n, mean, M2 = sum (x - mean)^2, M3, M4, per species. Merging uses Pebay's formulas (SAND2008-6212),
so an ensemble split across the board, the GPU and the CPU gives the same moments as one run of
the same trajectories, up to rounding.

Statistics reported (per species):
    mean, var (unbiased), mu3, mu4 (central moments, 1/n), skew = mu3 / mu2^1.5,
    exkurt = mu4 / mu2^2 - 3.
Standard errors come from the chunks: a weighted delete-a-group jackknife (Busing, Meijer and van
der Leeden 1999), which handles chunks of unequal size and needs no higher moments. With fewer
than 4 chunks only the mean and variance get errors (asymptotic formulas).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

STATS = ("mean", "var", "skew", "exkurt")


@dataclass
class Moments:
    n: float
    mean: np.ndarray
    M2: np.ndarray
    M3: np.ndarray
    M4: np.ndarray

    # ---- construction ----
    @classmethod
    def from_json(cls, d: dict) -> "Moments":
        return cls(float(d["n"]), *(np.asarray(d[k], dtype=float) for k in ("mean", "M2", "M3", "M4")))

    @classmethod
    def from_samples(cls, X) -> "Moments":
        """X: trajectories x values."""
        X = np.asarray(X, dtype=float)
        if X.ndim == 1:
            X = X[:, None]
        mu = X.mean(axis=0)
        D = X - mu
        D2 = D * D
        return cls(float(X.shape[0]), mu, D2.sum(0), (D2 * D).sum(0), (D2 * D2).sum(0))

    @classmethod
    def empty(cls, k: int) -> "Moments":
        z = np.zeros(k)
        return cls(0.0, z.copy(), z.copy(), z.copy(), z.copy())

    # ---- merging ----
    def merge(self, b: "Moments") -> "Moments":
        a = self
        if b.n == 0:
            return a
        if a.n == 0:
            return b
        na, nb = a.n, b.n
        n = na + nb
        d = b.mean - a.mean
        d2 = d * d
        M2 = a.M2 + b.M2 + d2 * na * nb / n
        M3 = (a.M3 + b.M3 + d2 * d * na * nb * (na - nb) / n ** 2 + 3 * d * (na * b.M2 - nb * a.M2) / n)
        M4 = (a.M4 + b.M4 + d2 * d2 * na * nb * (na * na - na * nb + nb * nb) / n ** 3
              + 6 * d2 * (na * na * b.M2 + nb * nb * a.M2) / n ** 2 + 4 * d * (na * b.M3 - nb * a.M3) / n)
        return Moments(n, a.mean + d * nb / n, M2, M3, M4)

    @staticmethod
    def merge_all(parts: list["Moments"]) -> "Moments":
        out = parts[0]
        for p in parts[1:]:
            out = out.merge(p)
        return out

    def select(self, idx) -> "Moments":
        return Moments(self.n, self.mean[idx], self.M2[idx], self.M3[idx], self.M4[idx])

    # ---- statistics ----
    @property
    def var(self) -> np.ndarray:
        return self.M2 / (self.n - 1) if self.n > 1 else np.zeros_like(self.M2)

    @property
    def mu2(self) -> np.ndarray:
        return self.M2 / self.n

    @property
    def mu3(self) -> np.ndarray:
        return self.M3 / self.n

    @property
    def mu4(self) -> np.ndarray:
        return self.M4 / self.n

    @property
    def skew(self) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(self.mu2 > 0, self.mu3 / self.mu2 ** 1.5, 0.0)

    @property
    def exkurt(self) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(self.mu2 > 0, self.mu4 / self.mu2 ** 2 - 3.0, 0.0)

    def stat(self, name: str) -> np.ndarray:
        return getattr(self, name)

    def to_dict(self) -> dict:
        return dict(n=self.n, mean=self.mean.tolist(), M2=self.M2.tolist(), M3=self.M3.tolist(), M4=self.M4.tolist())


def regroup(parts: list[Moments], groups: int = 32) -> list[Moments]:
    """Merge consecutive parts into about `groups` groups of similar size. Engines report batches of
    whatever size their chunks had (a slow engine's 2 s chunk may hold one trajectory per batch); the
    jackknife and the bias check want groups that each hold a fair share of the ensemble."""
    parts = [p for p in parts if p.n > 0]
    if len(parts) <= groups:
        return parts
    total = sum(p.n for p in parts)
    out, cur = [], None
    for p in parts:
        cur = p if cur is None else cur.merge(p)
        if cur.n >= total / groups:
            out.append(cur)
            cur = None
    if cur is not None:
        if out and cur.n < 0.5 * total / groups:
            out[-1] = out[-1].merge(cur)
        else:
            out.append(cur)
    return out


def jackknife_se(chunks: list[Moments], stats=STATS) -> dict[str, np.ndarray]:
    """Standard errors of the merged statistics from chunk-deleted estimates (weighted
    delete-a-group jackknife). Needs >= 4 chunks; otherwise only mean and var, asymptotically."""
    full = Moments.merge_all(chunks)
    C = len(chunks)
    if C < 4:
        n = full.n
        out = {s: np.full_like(full.mean, np.nan) for s in stats}
        if "mean" in out:
            out["mean"] = np.sqrt(full.var / n)
        if "var" in out:
            out["var"] = np.sqrt(np.maximum(full.mu4 - full.mu2 ** 2, 0) / n)
        return out
    # prefix/suffix merges give every leave-one-out estimate in O(C) merges
    pre = [Moments.empty(len(full.mean))]
    for c in chunks:
        pre.append(pre[-1].merge(c))
    suf = [Moments.empty(len(full.mean))]
    for c in reversed(chunks):
        suf.append(suf[-1].merge(c))
    suf = suf[::-1]
    n = full.n
    out = {}
    for s in stats:
        th = full.stat(s)
        loo = np.array([pre[i].merge(suf[i + 1]).stat(s) for i in range(C)])   # C x k
        nc = np.array([c.n for c in chunks])
        h = n / nc
        thJ = C * th - ((1 - nc / n)[:, None] * loo).sum(0)
        pseudo = h[:, None] * th - (h - 1)[:, None] * loo
        v = (((pseudo - thJ) ** 2) / (h - 1)[:, None]).sum(0) / C
        out[s] = np.sqrt(v)
    return out


def compare(a: list[Moments], b: list[Moments], stats=STATS, min_var: float = 0.0) -> dict:
    """z-scores of the difference between two ensembles (each a list of chunks), per statistic.
    Values whose variance is <= min_var in both (constants, absorbed species) are skipped."""
    A, B = Moments.merge_all(a), Moments.merge_all(b)
    sa, sb = jackknife_se(a, stats), jackknife_se(b, stats)
    live = (A.var > min_var) | (B.var > min_var)
    out = {}
    for s in stats:
        se = np.sqrt(sa[s] ** 2 + sb[s] ** 2)
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(live & (se > 0), (A.stat(s) - B.stat(s)) / se, np.nan)
        zz = z[np.isfinite(z)]
        out[s] = dict(max_abs_z=float(np.max(np.abs(zz))) if zz.size else None, tested=int(zz.size),
                      over_3=int((np.abs(zz) > 3).sum()), z=z)
    return out


def scale(exact: Moments) -> dict[str, np.ndarray]:
    """The supervisor's accuracy units, per statistic: the mean in standard deviations, the variance
    relative, skewness and excess kurtosis absolute while they are O(1) and relative beyond
    (|d| / max(1, |value|)): rare species have kurtoses in the thousands, where 0.1 means nothing."""
    return dict(mean=np.sqrt(np.maximum(exact.var, 1e-300)), var=np.maximum(exact.var, 1e-300),
                skew=np.maximum(1.0, np.abs(exact.skew)), exkurt=np.maximum(1.0, np.abs(exact.exkurt)))


def standardized_bias(approx: Moments, exact: Moments) -> dict[str, np.ndarray]:
    """|approx - exact| per statistic, in the units of scale()."""
    sc = scale(exact)
    return {s: np.abs(approx.stat(s) - exact.stat(s)) / sc[s] for s in STATS}
