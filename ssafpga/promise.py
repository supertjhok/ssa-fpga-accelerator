"""Finishing-time promises: a deadline together with the probability of meeting it.

With Preferences.deadline_p the supervisor accepts only plans whose *promised* time is within the
deadline. The time is the one a deadline always meant: Result.wall_s, the job as the PC sees it, without
analysis and set-up. For the board the engine's own time (drain_s, on the ARM's timer) is promised too.

Two kinds of promise:

observed    Any plan. From m earlier runs of the same job the k-th smallest time, k = ceil((m + 1) p), is met
            by the next run with probability p or more, if conditions have not changed. With k > m there is
            no promise: 99 % needs 99 runs, 99.9 % needs 999.
calculated  One refill job on the board's direct lanes, of mass action or with rate tables. (With output times before T,
            events or a changing volume, job_time.py does the same for the pieces between a trajectory's records.) A slot starts one event every 64 clocks and a lane
            stops with its last slot; the ARM then folds the records still waiting. So the engine's time follows
            from the events of every trajectory. A pilot of single trajectories (the lane's C copy) gives their
            distribution, and simulating the lanes' refill and the record queue gives the job's. The PC's and
            the network's share is observed on earlier board jobs.

"The same job" is Book.signature: model, times, n, plan, threads, image and job server, and whether this
is the plan's first run in the process or Session. A first run is compared only with first runs. Runs
that loaded an image never count.
"""
from __future__ import annotations

import json
import math
import subprocess
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from time import perf_counter

import numpy as np

SLOTS, HZ = 64, 200e6
GUARD_S = 25e-6              # the board's time beyond the model: at most 17 us up to MAX_LOAD
                             # (study/board_timing_check.py formula)
TAIL = 0.05                  # share of the pilot replaced by the fitted tail
SHAPE_GUARD = 0.05           # added to the fitted tail's shape: without it thin tails were missed up to 8 times
                             # as often as promised (study/promise_tail.py)
IMAGES = {0x55A10910, 0x55A40810, 0x55A50710}        # images whose time was checked against the model
TIMELINE_IMAGES = IMAGES | {0x55A10520}              # and against job_time.py, for timeline mode
MAX_LOAD = 0.75              # largest record rate / drain rate accepted; near 1 the model was 80 us short
MIN_PILOT, PILOT = 4000, 16000
ENGINE_MISS = 0.1            # share of the allowed misses given to the lanes; the rest to the PC and network
RECENT, ALPHA = 100, 0.01    # drift check: runs looked at, and how unlikely their misses may be
_PILOT_SEED = 7_100_003


@dataclass
class Promise:
    p: float
    time_s: float | None = None       # the whole job on the PC's clock; None: no promise
    basis: str | None = None          # "calculated" or "observed"
    samples: int = 0                  # calculated: pilot trajectories; observed: earlier runs
    overhead_runs: int = 0            # calculated: earlier board jobs behind the PC's share
    engine_s: float | None = None     # the board's own time, promised at the same p
    reason: str = ""                  # why there is no promise (or, with one, why not a calculated one)

    def describe(self) -> str:
        at = f"{100 * self.p:g} %"
        s = f"no promise at {at}: {self.reason}"
        if self.time_s is not None:
            s = f"{_ms(self.time_s)} at {at}, " + (
                f"calculated from {self.samples} single trajectories and {self.overhead_runs} earlier board jobs"
                if self.basis == "calculated" else f"observed in {self.samples} earlier runs")
        if self.engine_s is not None:
            s += f"; the board's own time {_ms(self.engine_s)}"
        return s


def _ms(t: float) -> str:
    return f"{1e3 * t:.4g} ms" if t < 1 else f"{t:.4g} s"


# ---- the lanes' schedule -----------------------------------------------------------------------------

def job_times(turns: np.ndarray, record_s: float) -> np.ndarray:
    """Seconds of J jobs, until the last record is folded. turns[J, lanes, per_lane] = events + 1 of each
    trajectory, in starting order. The first 64 of a lane start together, each later one goes to the slot of
    its lane that finishes first. One server (the ARM) folds the records in the order they arrive: when
    trajectories are all about equally long the slots finish together, and the last burst alone took
    0.4 ms with 16 species."""
    J, L, n = turns.shape
    t = turns[:, :, :SLOTS].reshape(J * L, -1).astype(np.int64) * SLOTS + np.arange(min(n, SLOTS))
    rest, rows = turns[:, :, SLOTS:].reshape(J * L, -1).astype(np.int64) * SLOTS, np.arange(J * L)
    ends = np.empty((rest.shape[1], J * L), dtype=np.int64)
    for i in range(rest.shape[1]):
        s = t.argmin(1)
        ends[i] = t[rows, s]
        t[rows, s] += rest[:, i]
    ends = np.sort(np.concatenate([ends.T, t], 1).reshape(J, L * n), axis=1) / HZ
    return (ends + np.arange(L * n, 0, -1) * record_s).max(1)


def fit_tail(x: np.ndarray) -> tuple[np.ndarray, float, float, float]:
    """Sorted sample, threshold, and generalized Pareto scale and shape (probability-weighted moments).
    The slowest of all slots depends on events rarer than a pilot contains, and most tails are heavier there than
    the fit to the pilot's top 5 % says; SHAPE_GUARD allows for that."""
    x = np.sort(x)
    k = max(20, int(TAIL * len(x)))
    u = float(x[-k - 1])
    e = x[-k:] - u
    a0 = e.mean()
    a1 = (e * (1 - (np.arange(1, k + 1) - 0.35) / k)).mean()
    if a0 <= 0 or a0 - 2 * a1 <= 1e-12 * a0:
        return x, u, 0.0, 0.0
    shape = float(np.clip(2 - a0 / (a0 - 2 * a1), -0.5, 0.3))
    return x, u, a0 * (1 - shape), shape + SHAPE_GUARD


def draw(fit, size, rng) -> np.ndarray:
    """Events of new trajectories: the pilot's values below the threshold, the fitted tail above it."""
    x, u, scale, shape = fit
    r = rng.random(size)
    out = x[(r * len(x)).astype(np.int64)].astype(float)
    if scale > 0:
        k = max(20, int(TAIL * len(x)))
        hit = r >= 1 - k / len(x)
        v = np.maximum((1 - r[hit]) * len(x) / k, 1e-300)
        out[hit] = u - scale * np.log(v) if abs(shape) < 1e-6 else u + scale * (v ** -shape - 1) / shape
    return np.ceil(out)


def simulate(pilot: np.ndarray, lanes: int, per_lane: int, record_s: float, seed=13, jobs=20_000,
             resamples=100, threads=8) -> np.ndarray:
    """Seconds of simulated jobs, equally many from each resampled pilot (the pilot is itself a sample).
    The result does not depend on `threads`."""
    size = (max(1, jobs // resamples), lanes, per_lane)

    def one(source):
        rng = np.random.default_rng(source)
        return job_times(draw(fit_tail(rng.choice(pilot, len(pilot))), size, rng) + 1, record_s)
    with ThreadPoolExecutor(max(1, threads)) as ex:
        return np.concatenate(list(ex.map(one, np.random.SeedSequence(seed).spawn(resamples))))


# ---- observed times ------------------------------------------------------------------------------------

def runs_needed(p: float) -> int:
    """The fewest earlier runs that support an observed promise at p."""
    return math.ceil(p / (1 - p) - 1e-9)


def observed(times, p: float) -> float | None:
    """The time met with probability >= p by the next run, or None if there are too few runs to say."""
    x = np.sort(np.asarray(times, float))
    k = math.ceil((len(x) + 1) * p - 1e-9)
    return float(x[k - 1]) if 0 < k <= len(x) else None


def _window(times: list, p: float) -> list:
    """The latest runs only, so that a promise follows slow changes."""
    return list(times)[-max(200, 2 * runs_needed(p)):]


def drifted(times, p: float) -> str | None:
    """Would promises made before each of the latest runs have been missed too often? Under unchanged
    conditions these misses are independent with probability at most 1 - level. Two levels: p itself and
    90 %, which needs only 9 earlier runs and so notices a change sooner."""
    x = list(times)
    for level in sorted({p, min(p, 0.9)}):
        late = tried = 0
        for i in range(max(0, len(x) - RECENT), len(x)):
            q = observed(_window(x[:i], p), level)
            if q is not None:
                tried += 1
                late += x[i] > q
        q = 1 - level
        chance = 1 - sum(math.comb(tried, j) * q ** j * (1 - q) ** (tried - j) for j in range(late))
        if late and chance < ALPHA:
            return f"conditions changed: {late} of the last {tried} runs missed a {100 * level:g} % promise"
    return None


# ---- the supervisor's side -------------------------------------------------------------------------------

_SEEN: set = set()                          # plans already run in this process (outside a Session)
_CALCULATED: OrderedDict = OrderedDict()    # job -> (simulated times, pilot size)


def live_board() -> tuple[int, int] | None:
    """(image ID, job server version) now on the board, or None. Reads only."""
    from . import engines as E, net
    link = E.Board.link or net.Link(timeout=0.2, tries=2)
    try:
        return (link.info()["image_id"], link.words(net.A_VERSION, 1)[0]) if net.serving(link) else None
    except (net.NetError, OSError):
        return None
    finally:
        if link is not E.Board.link:
            link.close()


def _lag(engine_s: float) -> float:
    """The longest sleep between two status reads near the end of a job (net.run_job)."""
    return min(0.02, max(0.001, engine_s / 20))


class Book:
    """Promises for the plans of one request, and the record of its run for later requests."""

    def __init__(self, p, prof: dict, prefs, n: int, seed: int, engines: dict, rates: dict, log):
        self.p, self.prof, self.prefs, self.n, self.seed = p, prof, prefs, n, int(seed)
        self.engines, self.rates, self.log = engines, rates, log
        self._live, self._past = False, None

    # -- what is known now

    def live(self):
        if self._live is False:
            self._live = live_board()
        return self._live

    def past(self) -> list[dict]:
        """The timing records of the log, oldest first."""
        if self._past is None:
            self._past = []
            if self.log.exists():
                for line in self.log.read_text().splitlines():
                    if '"timing"' in line:
                        try:
                            self._past.append(json.loads(line)["timing"])
                        except (json.JSONDecodeError, KeyError):
                            continue
        return self._past

    def _seen(self) -> set:
        cache = getattr(self.p, "_session_cache", None)
        return _SEEN if cache is None else cache.setdefault("timed", set())

    def _image(self, name: str) -> int | None:
        i = getattr(self.engines[name], "image_id", None)
        return i(self.p) if callable(i) else i

    def signature(self, plan) -> tuple[dict | None, str]:
        """What must be equal for two runs to be the same job; (None, reason) if it cannot be known."""
        names = [*plan.engines, *([plan.check] if plan.check and plan.check not in plan.engines else [])]
        devices = {self.engines[x].device for x in names}
        pr, others = self.prefs, len(devices - {"cpu"})
        sig = dict(key=self.prof["key"], n=self.n, plan=plan.label(), threads=pr.threads, devices=others,
                   session=hasattr(self.p, "_session_cache"), first=(self.prof["key"], plan.label()) not in self._seen())
        if plan.approx:
            sig["check"] = [plan.n_check, pr.accuracy, pr.order, pr.check_stages, pr.check_power,
                            pr.fallback_exact, pr.fallback_max]
        if pr.stopping:
            sig["stopping"] = repr(pr.stopping)
        if "gpu" in devices:
            sig["persistent"] = bool(getattr(self.engines[next(x for x in names if self.engines[x].device == "gpu")],
                                             "persistent", False))
        if "board" in devices:
            live = self.live()
            if live is None:
                return None, "the board does not serve jobs over 10G"
            want = self._image(next(x for x in names if self.engines[x].device == "board"))
            if live[0] != want:
                return None, "the plan's board image is not loaded"
            sig.update(image=live[0], server=live[1])
        return sig, ""

    # -- promises

    def __call__(self, plan) -> Promise:
        p = self.prefs.deadline_p
        sig, why = self.signature(plan)
        if sig is None:
            return Promise(p, reason=why)
        calc = self._calculated(plan, sig)
        if calc.time_s is not None:
            return calc
        same = [r for r in self.past() if r["job"] == sig]
        times = [r["wall_s"] for r in same]
        late = drifted(times, p)
        t = None if late else observed(_window(times, p), p)
        if t is None:
            seen = late or (f"{len(times)} earlier run{'s' * (len(times) != 1)} of this job, "
                            f"{runs_needed(p)} needed")
            calc.reason = f"{seen}; not calculated: {calc.reason}"
            return calc
        own = [r["engine_s"] for r in same if r.get("engine_s")]
        if calc.engine_s is None and len(own) == len(times):
            calc.engine_s = observed(_window(own, p), p)
        return Promise(p, t, "observed", len(_window(times, p)), engine_s=calc.engine_s,
                       reason="not calculated: " + calc.reason)

    def _calculated(self, plan, sig) -> Promise:
        p = self.prefs.deadline_p
        no = lambda why, **k: Promise(p, reason=why, **k)
        if plan.approx or plan.check:
            return no("a failed accuracy check can force an exact rerun, which is not modelled")
        if self.prefs.stopping:
            return no("a stopping rule decides how many trajectories run")
        from . import engines as E
        if plan.engines != ["board"] or type(self.engines["board"]) is not E.Board:
            return no("only a job on the board's direct lanes alone can be calculated")
        b = self.engines["board"]
        timeline = not b._old(self.p) and not E.one_stop(self.p)
        if sig["image"] not in (TIMELINE_IMAGES if timeline else IMAGES):
            return no(f"image {sig['image']:08X} has not been checked against the timing model")
        from .supervise import chunk_s
        r = self.rates["board"]
        if self.n > max(r.traj_per_s * chunk_s(r), b.streams(self.p)):
            return no("the job takes more than one board call")
        times, pilot, why = self._timeline_times(b) if timeline else self._engine_times(b)
        if why:
            return no(why)
        if timeline:
            from .job_time import quantile
        else:
            quantile = np.quantile
        engine_s = float(quantile(times, p)) + GUARD_S
        p_lanes, p_rest = 1 - ENGINE_MISS * (1 - p), 1 - (1 - ENGINE_MISS) * (1 - p)
        rest = self._overheads(sig, float(np.median(times)), timeline)
        late, need = drifted(rest, p_rest), runs_needed(p_rest)
        t = None if late else observed(_window(rest, p_rest), p_rest)
        if t is None:
            return no(late or f"the PC and network share needs {need} earlier board jobs like this one, "
                              f"{len(rest)} logged", engine_s=engine_s, samples=pilot)
        return Promise(p, float(quantile(times, p_lanes)) + GUARD_S + t, "calculated", pilot,
                       len(_window(rest, p_rest)), engine_s)

    def _overheads(self, sig, engine_s: float, timeline=False) -> list[float]:
        """wall_s - drain_s of earlier single board jobs, of any network, on this image and server. It grows
        with the values read back, the rate tables sent and the wait between status reads, so only jobs with at
        least as much of each count (up to 10 % less waiting). In timeline mode the PC also compiles and sends the time
        windows, so only jobs of the same model and output times count, of any size."""
        from .engines import Board
        tables = Board._laws(self.p)
        same = {k: sig[k] for k in ("image", "server", "session", "first", *(["key"] if timeline else []))}
        if timeline:
            return [r["wall_s"] - r["engine_s"] for r in self.past() if r.get("windows") == self._windows
                    and all(r["job"].get(k) == v for k, v in same.items()) and _lag(r["engine_s"]) >= 0.9 * _lag(engine_s)]
        return [r["wall_s"] - r["engine_s"] for r in self.past()
                if r.get("direct") and all(r["job"].get(k) == v for k, v in same.items())
                and r["values"] >= len(self.p.values) and r.get("tables", 0) >= tables and _lag(r["engine_s"]) >= 0.9 * _lag(engine_s)]

    def _engine_times(self, b) -> tuple[np.ndarray | None, int, str]:
        """Simulated times of the lanes for this job, the pilot's size, or the reason there are none."""
        L = b.lanes(self.p)
        per = max(SLOTS + 1, -(-self.n // L))                 # as Board._run_net rounds it
        need = max(MIN_PILOT, L * per + 1)                    # larger than the ensemble it promises
        base = _PILOT_SEED + (self.seed == _PILOT_SEED)       # streams the run does not use
        job = (self.prof["key"], L, per, base)
        if job not in _CALCULATED:
            ev, why = pilot_events(self.p, need, max(PILOT, need), self.prefs.pilot_s, base, self.prefs.threads,
                                   self.rates["board"].events_per_traj)
            if why:                                           # not kept: a larger budget may do
                return None, 0, why
            # record rate / drain rate if the lanes never waited, as MAX_LOAD was measured
            lanes_s = float(np.median(simulate(ev, L, per, 0.0, jobs=200, resamples=4)))
            load = L * per / lanes_s / b.drain_rate(self.p)
            if load > MAX_LOAD:
                return None, 0, (f"the ARM cannot drain the records fast enough (they would come at {load:.2g} x its "
                                 f"rate, at most {MAX_LOAD:g} x is allowed)")
            t = simulate(ev, L, per, 1 / b.drain_rate(self.p), threads=min(8, self.prefs.threads),
                         jobs=int(np.clip(2.2e7 / per, 4000, 20_000)))     # seconds of work at most
            _CALCULATED[job] = t, len(ev)
            while len(_CALCULATED) > 32:
                _CALCULATED.popitem(last=False)
        return *_CALCULATED[job], ""

    def _timeline_times(self, b) -> tuple[np.ndarray | None, int, str]:
        """The same in timeline mode."""
        from . import engines as E, job_time as J
        L = b.lanes(self.p)
        per = max(SLOTS + 1, -(-self.n // L))
        need = max(MIN_PILOT, L * per + 1)
        base = _PILOT_SEED + (self.seed == _PILOT_SEED)
        job = (self.prof["key"], L, per, base, E.window_eps(self.p, 0.0))
        if job not in _CALCULATED:
            pilot, why = J.pilot(self.p, need, max(PILOT, need), self.prefs.pilot_s, base, self.prefs.threads)
            if why:
                return None, 0, why
            t, why = J.simulate(pilot, self.p.N, [len(o.code) for o in self.p.ir.observables], L, per, threads=self.prefs.threads,
                                kb=J.moments_kb(b, self.p))
            if why:
                return None, 0, why
            _CALCULATED[job] = t, len(pilot), pilot.windows
            while len(_CALCULATED) > 32:
                _CALCULATED.popitem(last=False)
        t, n, self._windows = _CALCULATED[job]
        return t, n, ""

    # -- after the run

    def record(self, sig: dict | None, plan, chunks: list, wall_s: float) -> dict | None:
        """The run's times for the log; None if they say nothing about later runs."""
        self._seen().add((self.prof["key"], plan.label()))
        if sig is None or any(c.info.get("programmed") for c in chunks):
            return None
        out = dict(job=sig, wall_s=wall_s, calls=[[c.engine, int(c.n), c.wall_s] for c in chunks])
        if len(chunks) == 1 and chunks[0].info.get("drain_s"):
            i = chunks[0].info
            out.update(engine_s=i["drain_s"], values=len(self.p.values),
                       direct=i.get("path") == "10G" and "refill" in i and (i.get("mode") != "timeline" or bool(i.get("one_stop"))))
            if i.get("mode") == "timeline" and not out["direct"]:
                out["windows"] = i["windows"]
            if i.get("tables"):
                from .engines import Board
                out["tables"] = Board._laws(self.p)
        return out

    def outcome(self, pr: Promise | None, wall_s: float, engine_s: float | None) -> dict | None:
        """The promise with what happened: kept or late, on the same clocks."""
        if pr is None:
            return None
        d = dict(vars(pr), deadline_s=self.prefs.deadline_s, actual_s=wall_s,
                 met_deadline=wall_s <= self.prefs.deadline_s,
                 kept=None if pr.time_s is None else wall_s <= pr.time_s)
        if engine_s is not None:
            d.update(engine_actual_s=engine_s, engine_kept=None if pr.engine_s is None else engine_s <= pr.engine_s)
        return d


def pilot_events(p, need: int, want: int, budget_s: float, seed: int, threads: int,
                 events: float | None = None) -> tuple[np.ndarray | None, str]:
    """Events of single trajectories from the lane's C copy: `want` of them if the time budget allows,
    at least `need`, or the reason there are none. events: the expected number per trajectory, if known."""
    from .engines import LaneC
    if events and events / 5e6 > budget_s:                    # one trajectory alone would exceed the budget
        return None, f"one trajectory of about {events:.2g} events exceeds the pilot's budget of {budget_s:g} s"
    ev, n, t0 = [], max(1, threads), perf_counter()
    while len(ev) < want:
        t1, first = perf_counter(), len(ev)
        try:
            ev += LaneC().events(p, n, seed, first, threads, max(0.1, budget_s - (t1 - t0)))
        except subprocess.TimeoutExpired:
            if len(ev) >= need:
                break
            return None, f"a pilot of {need} single trajectories does not fit its budget of {budget_s:g} s"
        if len(ev) != first + n:
            return None, f"the pilot returned {len(ev) - first} trajectories of {n}"
        now = perf_counter()
        if now - t1 < 0.1 * budget_s:                         # mostly process start-up: no rate to go by yet
            n = min(want - len(ev), 8 * len(ev))
            continue
        rate = n / (now - t1)
        n = min(want - len(ev), int(rate * max(0.0, 0.9 * budget_s - (now - t0))))
        if len(ev) + n < need:
            return None, (f"a pilot of {need} single trajectories would take about {need / rate:.1f} s, "
                          f"the budget is {budget_s:g} s")
        if n == 0:
            break
    return np.array(ev, dtype=np.int64), ""
