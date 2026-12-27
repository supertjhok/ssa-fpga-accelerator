"""How far do volumes averaged over time windows move the results of a direct lane? (docs/supervisor_scope.md, 8.7)

A lane holds every rate constant over a time window (lane_w5.py), so a rate that follows a growing volume is replaced by its
average. Two separate ensembles need very many trajectories to see an effect this small. Here **one** set of trajectories of
the lane's C copy serves both sides: each path gets its likelihood ratio L, the law with the volume of every instant against
the lane. For any output f,

    mean of L f over the lane's paths = mean of f under the law itself,

exactly and not only for small windows. L stays close to 1, so the difference of the two sides has little noise. It covers
the averages, and the rounding and the tables of the averaged laws.
"""
from __future__ import annotations

import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from . import config
from .moments import STATS

LOOKS = (1024, 4096, 8192, 16384, 32768, 65536)      # trajectories in all, fixed before any is seen; each look has its share of the error rate
GROUPS = 32                             # jackknife groups
MAX_SD = 0.5                            # of L: beyond it a few paths carry the weighted side
MAX_BYTES = 1 << 29
SPREAD = 0.1                            # sd of L beyond which narrower windows save trajectories
WINDOWS = 512                           # of a lane


def compiled(p, eps=None, dseed=0):
    """(the C copy's model, its laws, windows) with the first two as texts; None: nothing is averaged."""
    from ssa_model.lane_a import LaneConfig, export_text_tl

    from . import engines as E
    from .lane_w5 import compile_tl
    cfg, laws = LaneConfig(count_bits=17), []
    cm, tl, _ = compile_tl(p.ir, p.T, p.times, eps=eps or E.LaneC.eps, cfg=cfg, dseed=dseed, tables=E.rate_tables(p), laws_out=laws)
    return None if laws[0] is None else (export_text_tl(cm, cfg, tl, p.T), laws[0], len(tl.D))


def paths(texts, n, seed, first=0, threads=20, timeout=None):
    """(ln L [n, times], values [n, times, outputs], info) of the C copy; the times after 0."""
    from . import engines as E
    files = [E._tmp(texts[0]), E._tmp(texts[1]), E._tmp("", ".bin")]
    try:
        r = subprocess.run([str(config.lane_exe()), files[0], str(seed), str(first), str(n), "weigh", *files[1:], str(threads)],
                           capture_output=True, text=True, env=E._env(), timeout=timeout)
        if r.returncode != 0:
            raise RuntimeError(f"lane_a.exe failed: {r.stderr[-2000:]}")
        info = E._last_json(r.stdout)
        raw = np.fromfile(files[2]).reshape(n, info["grid"], 1 + info["values"])
    finally:
        for f in files:
            Path(f).unlink()
    return raw[:, :, 0], raw[:, :, 1:], info


def _stats(S, names):
    """Statistics from sums [..., 5] of weight times (x - c)^k; the mean relative to c."""
    with np.errstate(all="ignore"):
        m1, m2, m3, m4 = np.moveaxis(S[..., 1:] / S[..., :1], -1, 0)
        v = m2 - m1 ** 2
        out = dict(mean=m1, var=v, skew=(m3 - 3 * m1 * m2 + 2 * m1 ** 3) / v ** 1.5,
                   exkurt=(m4 - 4 * m1 * m3 + 6 * m1 ** 2 * m2 - 3 * m1 ** 4) / v ** 2 - 3)
    return {s: out[s] for s in names}


def compare(logw, x, limit: float, stats=STATS, tests_factor: int = 1, detail: bool = False, still=()) -> dict:
    """The lane against the law, per time, output and statistic, in the units of the accuracy check (moments.scale).

    still: outputs that can never change. Another output that did not move in the sample settles nothing, as in the check
    against an exact engine: a rare event may move it."""
    from .supervise import _check_threshold
    n, G, K = x.shape
    w = np.exp(logw)
    grp = np.arange(n) % GROUPS
    c = x.mean(0)
    d = x - c
    sums = np.zeros((GROUPS, 2, G, K, 5))
    for g in range(GROUPS):
        e, wg = d[grp == g], w[grp == g]
        q = np.ones_like(e)
        for k in range(5):
            sums[g, 0, :, :, k], sums[g, 1, :, :, k] = q.sum(0), (wg[:, :, None] * q).sum(0)
            q *= e
    total = sums.sum(0)
    lane, law = _stats(total[0], stats), _stats(total[1], stats)
    loo = _stats(total - sums, stats)                                    # [group, side, time, output]
    constant = np.ptp(x, axis=0) == 0
    var = _stats(total[1], ("var",))["var"]
    unit = dict(mean=np.sqrt(np.maximum(var, 1e-300)), var=np.maximum(var, 1e-300))
    for s in ("skew", "exkurt"):
        if s in stats:
            unit[s] = np.maximum(1.0, np.abs(law[s]))
    lively = (np.array([np.ptp(d[grp == g], axis=0) > 0 for g in range(GROUPS)])).mean(0) >= 0.75
    thr = _check_threshold(G * K * len(stats) * tests_factor, GROUPS)
    sd = float(w.std(0).max())
    off = np.abs(w.mean(0) - 1) / np.maximum(w.std(0) / np.sqrt(n), 1e-12)
    out = dict(n=n, sd_weight=sd, limit=limit, threshold=thr, constant=int(constant.sum()), gap={}, upper={}, worst={}, status="pass")
    for s in stats:
        diff = loo[s][:, 0] - loo[s][:, 1]
        se = np.sqrt((GROUPS - 1) / GROUPS * ((diff - diff.mean(0)) ** 2).sum(0))
        gap = np.abs(lane[s] - law[s]) / unit[s]
        up = gap + thr * se / unit[s]
        if s == "mean":                                                 # Cauchy-Schwarz, for outputs that rarely move
            up = np.where(lively, up, np.fmin(np.where(np.isfinite(up), up, np.inf), sd * 1.5))
        else:
            up = np.where(lively & np.isfinite(up), up, np.inf)
        up[:, list(still)] = 0.0
        gap = np.where(constant | ~np.isfinite(gap), 0.0, gap)
        bad = lively & ~constant & (gap - thr * se / unit[s] > limit)
        out["gap"][s], out["upper"][s] = float(gap.max()), float(up.max())
        if detail:
            out.setdefault("signed", {})[s] = ((lane[s] - law[s]) / unit[s]).tolist()
            out.setdefault("radius", {})[s] = (thr * se / unit[s]).tolist()
        k = int(np.argmax(up))
        out["worst"][s] = [k // K, k % K]
        if bad.any():
            out["status"] = "fail"
        elif out["status"] == "pass" and not np.all(up <= limit):
            out["status"] = "unresolved"
    if sd > MAX_SD or float(off.max()) > 6:
        out["status"], out["why"] = "unresolved", "the windows are too coarse for this many events" if sd > MAX_SD else "the weights do not average to one"
    return out


def _still(p, columns) -> list[int]:
    """Positions of the outputs that no reaction, event or division can change."""
    import ir as I

    from .lane_w5 import _constant_species
    fixed = _constant_species(p.ir)
    out = [i in fixed for i in range(p.N)] + [I.reads(o.code)["n"] <= fixed.keys() for o in p.ir.observables]
    return [k for k, i in enumerate(range(len(out)) if columns is None else columns) if out[i]]


def _sample(texts, columns, n, first, seed, threads, timeout):
    t0 = time.perf_counter()
    logw, x, info = paths(texts, n, seed, first, threads, timeout)
    sim = info["sim_wall_s"]
    return logw, x if columns is None else x[:, :, columns], sim / n, time.perf_counter() - t0 - sim


def _finest(p, seed, texts):
    """The narrowest windows that the lane can hold: (relative volume change, texts), or None if that gains little."""
    from . import engines as E
    eps = E.LaneC.eps * texts[2] / (WINDOWS - 32)
    for _ in range(4):
        if eps > 0.7 * E.LaneC.eps:
            return None
        new = compiled(p, eps, seed)
        if new[2] > texts[2]:                       # else the compiler ran out of windows and took wider ones
            return eps, new
        eps *= 1.3
    return None


def measure(p, limit: float, stats=STATS, columns=None, budget_s: float = 3.0, threads: int = 20, seed: int = 990_000_007,
            worth: float = 0.0) -> dict:
    """compare() on growing samples until it passes, fails or the time is up. columns: the outputs that count.
    worth: the time may also be what this many trajectories take here; without the lanes the CPU has to simulate the
    whole ensemble, so a large request justifies a longer measurement.

    A few paths first show how far the weights spread. If they spread widely (many events), or if the lane's usual windows
    fail, the narrowest windows are used; "eps" is the choice, for engines.window_eps."""
    from . import engines as E
    t0, done = time.perf_counter(), dict(n=0, limit=limit, gap={}, eps=E.LaneC.eps, sd_weight=0.0)
    spent = lambda: time.perf_counter() - t0  # noqa: E731
    texts, still = compiled(p, dseed=seed), _still(p, columns)
    if texts is None:
        return dict(done, status="pass", seconds=spent(), upper={s: 0.0 for s in stats})
    try:
        spread = float(np.exp(_sample(texts, columns, 128, 1 << 20, seed, threads, 2 * budget_s)[0]).std(0).max())
        tries = [(E.LaneC.eps, texts)]
        if spread > SPREAD:
            tries = [_finest(p, seed, texts) or tries[0]]
        while tries:
            eps, now = tries.pop()
            out = dict(_looks(now, limit, stats, columns, budget_s, threads, seed, still, worth), eps=eps, windows=now[2])
            if out["status"] == "fail" and eps == E.LaneC.eps and (finer := _finest(p, seed, texts)):
                tries.append(finer)
    except subprocess.TimeoutExpired:
        out = dict(done, status="unresolved", why="the trajectories are too long to measure it in time")
    return dict(out, seconds=spent())


def _looks(texts, limit, stats, columns, budget_s, threads, seed, still, worth) -> dict:
    t0, logw, x, out = time.perf_counter(), [], [], None
    done, sim, rest = 0, 0.0, 0.0                       # simulation time per trajectory; the rest of a look
    for target in LOOKS:
        allowed = max(budget_s, worth * sim)
        left = allowed - (time.perf_counter() - t0)
        if done and (rest + sim * (target - done) > left or x[0].nbytes / len(x[0]) * target > MAX_BYTES):
            break
        w, v, sim, rest = _sample(texts, columns, target - done, done, seed, threads, 4 * allowed)
        logw.append(w)
        x.append(v)
        done = target
        out = compare(np.concatenate(logw), np.concatenate(x), limit, stats, 2 * len(LOOKS),      # 2: two sets of windows
                      still=still)
        if out["status"] != "unresolved" or out["sd_weight"] > MAX_SD:
            break
    return out
