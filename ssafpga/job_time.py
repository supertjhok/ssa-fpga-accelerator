"""Time of a refill job in timeline mode on the board's direct lanes: grids, events, growth, division (R2, R3, R4, R7).

A slot takes one turn every 64 clocks: an event, a candidate that thinning rejects, or a stop (the end of a time window, an
output time, T). The lane's C copy counts the turns between the records of every trajectory (lane_a.exe turns). The ARM handles
all records in the order they arrive. At a pause (a division or an event) the slot also waits for the ARM's answer.
stage1/c/job_time.h follows a job through all this; the ARM's times below were measured (study/timeline_timing_check.py)."""
from __future__ import annotations

import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import config

HZ = 200e6
ARM_GUARD = 0.08                        # of the ARM's work, added to the time: the model was at most 4.8 % of it short
RECORDS = 5e8                           # simulated records per calculation, a few seconds of work
FINAL, GRID, PAUSE = 0, 1, 2


@dataclass(frozen=True)
class Arm:
    """Seconds, fitted to 32 kinds of jobs of 1 to 8 species on image 55A10910 with job server v5."""
    record: float = 0.355e-6            # a grid or final record, plus
    record_value: float = 0.103e-6      #   each species or observable, and for each of these
    cache: float = 0.075e-9             #     each KB of the job's moments, which outgrow the ARM's 32 KB cache (192 KB at most)
    pause: float = 0.735e-6             # a pause: the counts out, the actions, the counts back; plus
    pause_species: float = 0.051e-6
    pause_register: float = 0.108e-6    #   each 32 bits of packed counts written back
    divided: float = 0.048e-6           #   each species divided,
    word: float = 62.8e-9               #   each random word for that (64 molecules),
    op: float = 102e-9                  #   each operation of an assignment
    latency: float = 0.0                # from a slot's record to the ARM's start on it
    resume: float = 0.13e-6             # from the end of its work to the slot's next turn
    begin: float = 116e-6               # from the lanes' start to the ARM's; its own clock (drain_s) starts then


ARM = Arm()


@dataclass
class Turns:
    """Records of trajectories, one after the other."""
    off: np.ndarray                     # [n + 1] first record of each trajectory
    kind: np.ndarray
    turns: np.ndarray                   # since the trajectory's previous record
    divided: np.ndarray                 # of a pause's actions: species divided, random words, operations
    words: np.ndarray
    ops: np.ndarray
    windows: int = 0                    # of the timeline

    def __len__(self):
        return len(self.off) - 1

    def total(self) -> np.ndarray:
        return np.add.reduceat(self.turns, self.off[:-1])

    @staticmethod
    def join(parts: list) -> "Turns":
        at = np.cumsum([0] + [len(q.kind) for q in parts])
        return Turns(np.concatenate([q.off[:-1] + a for q, a in zip(parts, at)] + [at[-1:]]),
                     *(np.concatenate([getattr(q, k) for q in parts]) for k in ("kind", "turns", "divided", "words", "ops")), parts[0].windows)


def turns(p, n: int, seed: int, first=0, threads=20, timeout=None, per=1, dseed=0) -> Turns:
    """per trajectories back to back from each of n streams, as a slot of the lane runs them."""
    from ssa_model.lane_a import LaneConfig, export_text_tl

    from . import engines as E
    from .lane_w5 import compile_tl
    cfg = LaneConfig(count_bits=17)
    cm, tl, _ = compile_tl(p.ir, p.T, p.times, eps=E.window_eps(p, E.LaneC.eps), cfg=cfg, dseed=dseed, tables=E.rate_tables(p))
    files = [E._tmp(export_text_tl(cm, cfg, tl, p.T)), E._tmp("", ".bin")]
    try:
        r = subprocess.run([str(config.lane_exe()), files[0], str(seed), str(first), str(n), "turns", str(per), files[1], str(threads)],
                           capture_output=True, text=True, env=E._env(), timeout=timeout)
        if r.returncode != 0:
            raise RuntimeError(f"lane_a.exe failed: {r.stderr[-2000:]}")
        rows = np.fromfile(files[1], dtype=np.int32).reshape(-1, 5).astype(np.int64)
    finally:
        for f in files:
            Path(f).unlink()
    ends = np.flatnonzero(rows[:, 0] == FINAL) + 1
    if len(ends) != n * per:
        raise RuntimeError(f"lane_a.exe returned {len(ends)} trajectories of {n * per}")
    return Turns(np.concatenate([[0], ends]), *rows.T, len(tl.D))


def moments_kb(b, p) -> float:
    """Of the moments that job server b keeps for problem p: 5 doubles per batch, output time and value."""
    return b.tl_batches(p) * (len([t for t in p.times if 0 < t < p.times[-1]]) + 1) * len(p.values) * 40 / 1024


def service(t: Turns, species: int, observables=(), arm: Arm = ARM, kb=0.0) -> np.ndarray:
    """Seconds of the ARM for each record. observables: their numbers of operations. kb: moments_kb."""
    record = arm.record + (arm.record_value + arm.cache * kb) * (species + len(observables)) + arm.op * sum(observables)
    pause = (arm.pause + arm.pause_species * species + arm.pause_register * ((17 * species + 31) // 32)
             + arm.divided * t.divided + arm.word * t.words + arm.op * t.ops)
    return np.where(t.kind == PAUSE, pause, record)


def times(t: Turns, svc: np.ndarray, lanes: int, per_lane: int, jobs=1, groups=None, seed=13, arm: Arm = ARM, threads=8) -> np.ndarray:
    """[jobs, 3] seconds: on the ARM's clock, the last record is handled and the last slot stops; the ARM's work.
    groups None: the trajectories are those of the job, in the slots' own order (turns with per > 1). Otherwise a list of
    (order, k, threshold, scale, shape): trajectories by total turns and the tail above the largest k (promise.fit_tail)."""
    from . import engines as E
    head = np.array([lanes, per_lane, jobs, seed, groups is None, len(groups or ()), len(t), groups[0][1] if groups else 0, len(t.kind)], np.int64)
    src, dst = E._tmp("", ".bin"), E._tmp("", ".bin")
    try:
        with open(src, "wb") as f:
            for a in (head, np.array([arm.latency, arm.resume, arm.begin]) * HZ, t.off.astype(np.int64), t.turns.astype(np.int64), t.kind.astype(np.int64), svc * HZ):
                f.write(a.tobytes())
            for order, _, *tail in groups or ():
                f.write(np.asarray(order, np.int64).tobytes() + np.array(tail, float).tobytes())
        r = subprocess.run([str(config.lane_exe()), "jobs", src, dst, str(threads)], capture_output=True, text=True, env=E._env())
        if r.returncode != 0:
            raise RuntimeError(f"lane_a.exe failed: {r.stderr[-2000:]}")
        return np.fromfile(dst).reshape(jobs, 3) / HZ - np.array([arm.begin, arm.begin, 0.0])
    finally:
        for f in (src, dst):
            Path(f).unlink()


def simulate(pilot: Turns, species: int, observables, lanes: int, per_lane: int, seed=13, resamples=100, threads=8, kb=0.0):
    """(guarded seconds of simulated jobs, or None, and why not). Jobs draw whole trajectories from the resampled pilot; above
    its largest 5 % the turns follow the fitted tail (promise.fit_tail) and all parts of a trajectory stretch alike."""
    from .promise import TAIL, fit_tail
    total = pilot.total()
    n = len(pilot)
    jobs = int(min(20_000, RECORDS / (lanes * per_lane * len(pilot.kind) / n)))
    if jobs < 1000:
        return None, "the job has too many records to simulate it often enough"
    rng, groups, k = np.random.default_rng(seed), [], max(20, int(TAIL * n))
    for _ in range(resamples):
        pick = rng.integers(n, size=n)
        order = pick[np.argsort(total[pick], kind="stable")]
        _, *tail = fit_tail(total[order].astype(float))
        groups.append((order, k, *tail))
    t = times(pilot, service(pilot, species, observables, kb=kb), lanes, per_lane, jobs, groups, seed, threads=threads)
    return t[:, 0] + ARM_GUARD * t[:, 2], ""


def quantile(t: np.ndarray, p: float) -> float:
    """Of simulated job times; beyond the tenth largest from the fitted tail."""
    from .promise import TAIL, fit_tail
    if len(t) * (1 - p) >= 10:
        return float(np.quantile(t, p))
    x, u, scale, shape = fit_tail(t)
    v = (1 - p) * len(x) / max(20, int(TAIL * len(x)))
    if scale <= 0:
        return float(x[-1])
    return max(float(x[-1]), u - scale * np.log(v) if abs(shape) < 1e-6 else u + scale * (v ** -shape - 1) / shape)


def pilot(p, need: int, want: int, budget_s: float, seed: int, threads: int):
    """(Turns of single trajectories: `want` if the time allows, at least `need`; or None, and why not)."""
    parts, got, n, t0 = [], 0, min(need, 256), time.perf_counter()
    while got < want:
        t1 = time.perf_counter()
        try:
            parts.append(turns(p, n, seed, got, threads, max(0.1, budget_s - (t1 - t0)), dseed=seed))
        except subprocess.TimeoutExpired:
            break
        got += n
        now = time.perf_counter()
        n = min(want - got, 16 * n, int(n / (now - t1) * 0.9 * (budget_s - (now - t0))) if now - t1 > 0.1 * budget_s else want)
        if n < 1:
            break
    if got < need:
        return None, f"a pilot of {need} single trajectories does not fit its budget of {budget_s:g} s"
    return Turns.join(parts), ""
