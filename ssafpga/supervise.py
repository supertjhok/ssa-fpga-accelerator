"""The supervisor (docs/supervisor_scope.md, phase S0): take a model and a question, analyse the
model, choose methods and engines (board, GPU, CPU) for the user's preferences, farm the
trajectories out, merge the moments, check any approximation against exact trajectories, and
report what ran where with predicted and measured time and energy.

Preferences (decided 2026-12-16):
- accuracy: the tolerated bias, in standardized units, of every requested moment: the mean in
  standard deviations, the variance relative, skewness and excess kurtosis absolute. 0 = exact only.
- weight w in [0, 1]: 0 = fastest, 1 = least energy; plans are scored by
  (1 - w) ln(T / T_best) + w ln(E / E_best).
- order: moments 1..order (mean, variance, skewness, excess kurtosis); default 4.
- n trajectories, or precision: the target standard error in the same units as accuracy.
- optional deadline (s) and energy budget (J): hard limits. With deadline_p, the probability of meeting the
  deadline, only plans that can promise it are accepted (ssafpga/promise.py); a late job is never cut short.
One ensemble may be split across several engines at once (allowed, 2026-12-16).

Supervisor v2 (docs/work_plan.md W2, 2026-12-18): the problem carries the model IR v2 and an output
grid (`times`); results are moments at every grid time, the values being the species and then the
observables. Engines declare the features they run (engines.Engine.supports, .grid); the planner
uses only engines that cover the model, and lists the others with the reason, so a model one engine
cannot run is routed around it. The bias check tests every grid time; the result records which
engine ran which share with which features (Result.provenance).

    from ssafpga import Model, supervise
    r = supervise.run(Model.load("model.net"), T=10, prefs=supervise.Preferences(accuracy=0.05, weight=0.5))
    print(r.report())
"""
from __future__ import annotations

from contextlib import ExitStack
from copy import deepcopy
import hashlib
import json
import math
import os
import subprocess
import threading
import time
from dataclasses import asdict, dataclass, field, replace
from itertools import combinations
from pathlib import Path

import numpy as np

from . import config, gpp
from . import engines as E
from . import promise as Pr
from .moments import STATS, Moments, jackknife_se, regroup, scale
from .stopping import StopRule

LOG = config.ROOT / "logs" / "supervisor_runs.jsonl"
EXACT = ("lane_c", "rssa_cpu", "jump_cpu", "dm_gpu", "board", "board_b", "ir_ref")      # exact engines (jump_cpu counts no events)

# ---- cost and bias tables (seeds; measured values replace them, see _learned) ----------------
# Power, W: (marginal while busy, idle of the device), before a metered run of the model replaces it. CPU (RAPL)
# and GPU (NVML): docs/device_comparison.md; every CPU thread busy drew 85 to 154 W above idle. Board: its whole
# 12 V input per image family, without the host's share. direct, array and voxel: docs/board_energy.md; tables:
# docs/rational_lane.md.
BOARD_POWER = {"direct": (6.0, 12.3), "tables": (8.0, 12.3), "array": (2.5, 10.9), "voxel": (3.9, 12.4), "ddr": (0.5, 14.5)}
POWER = {"cpu": (125.0, 8.0), "gpu": (85.0, 4.0), "board": BOARD_POWER["direct"]}
GPU_LOW_W = 35.0           # the GPU's marginal power while a program starts, and with few trajectories


def board_power(eng, p=None) -> tuple[float, float]:
    """(marginal, idle) W of the image a board engine would run on."""
    if eng.name == "board_vx":
        return BOARD_POWER["voxel"]
    if eng.name == "board_b":
        from . import w7
        return BOARD_POWER["ddr" if getattr(eng, "variant", None) in w7.DDR_IMAGES else "array"]
    return BOARD_POWER["tables" if p is not None and E.rate_tables(p) else "direct"]


# GPU direct method, integer sums, full occupancy: reactions -> events/s (RTX 4060 Ti, 2026-12-24). EGFR (3,749):
# 4.2e8 to T = 0.5, and about 5.5e7 to T = 10, where an event costs nine times as much (from its smallest job's time)
GPU_IR_RATE = 3e8          # the general engine's order of magnitude, only to size its pilot
GPU_RATE = [(16, 1.96e9), (18, 2.30e9), (288, 1.72e8), (3749, 5.5e7)]
# Board, Design A: lane size -> events/s with every lane busy (stage 3); records drain at 2.8e6/s
BOARD_RATE = {size: lanes * 200e6 for size, lanes in E.BOARD_IMAGES.items()}
BOARD_DRAIN = 2.8e6
# Prior bias of the approximate engines, standardized units (study/hybrid.md, approximation_methods.md,
# spatial.md: provisional). A bias check measures it on every run and the log keeps the result.
BIAS_PRIOR = {"hybrid_cpu": dict(mean=0.03, var=0.05, skew=0.05, exkurt=0.10),
              "tauleap_cpu": dict(mean=0.03, var=0.06, skew=0.10, exkurt=0.20),
              "split_cpu": dict(mean=0.03, var=0.05, skew=0.05, exkurt=0.10)}
BIAS_PRIOR["tauleap_gpu"] = BIAS_PRIOR["tauleap_cpu"]      # W6: the same methods on the GPU
BIAS_PRIOR["split_gpu"] = BIAS_PRIOR["split_cpu"]
BIAS_PRIOR["board_vx"] = BIAS_PRIOR["split_cpu"]      # the voxel-slot lanes: the same splitting (W6)
# Every engine samples a rate law as written, so agreement between engines says nothing about the law itself.
LAW_NOTE = ("The nonlinear rate laws were used as written. If a law stands for faster steps that the model leaves out "
            "(Hill, Michaelis-Menten), its noise can be wrong on every engine: docs/rational_lane.md")
SE_FACTOR = dict(mean=1.0, var=2.0, skew=6.0, exkurt=24.0)    # n * SE^2 for a normal distribution


@dataclass
class Preferences:
    accuracy: float = 0.0
    weight: float = 0.5
    order: int = 4
    n: int | None = None
    precision: float | None = None
    deadline_s: float | None = None
    energy_j: float | None = None
    energy_basis: str = "marginal"         # or "gross": add the idle power of every device used
    devices: tuple = ("cpu", "gpu", "board")
    threads: int = 20
    pilot_s: float = 3.0                   # time budget per pilot
    fallback_exact: bool = True            # rerun exactly if the bias check fails ...
    fallback_max: float = 5.0              # ... unless that would take more than this x the plan's time
    cpu_alternatives: bool = True          # plans with every exact CPU engine (False: only the one with the
                                           # highest rate; a rate alone chose wrongly when per-call costs differ)
    split_cpu_kdt: float = 0.05
    split_cpu_levels: int | str = 0        # geometric cuts inside the first IR lattice step, or "auto"
    split_gpu_kdt: float = 0.05
    split_gpu_levels: int | str = 0
    board_vx_kdt: float = 0.05
    board_vx_levels: int | str = 0
    outputs: tuple[str, ...] | None = None  # report and validate only these values at every grid time
    check_stages: int = 1                  # 2 allows a predeclared interim check at half budget
    check_power: float | None = None       # target joint pass probability for zero bias under normal planning

    metering: str = "cached"              # cached, fresh, or off (host counters only)
    board_meter: str | None = None        # GPP-3323 USB port or "auto", CH1
    stopping: StopRule | None = None      # bounded exact means, n is the hard trajectory cap
    mfk_ssa: bool = False                 # opt in to the adaptive solver and independent check
    persistent_cuda: bool = True         # reuse the exact v19 CUDA worker when installed
    mfk_device: str = "cpu"              # cpu, gpu or gpu-auto (checked vs exact CUDA)
    board_image: str = "auto"             # v19 10G image policy
    board_runs: int = 1                   # planned reuse for image choice and Session DDR refinement
    deadline_p: float | None = None       # probability of meeting deadline_s that a plan must promise

    def __post_init__(self):
        if self.deadline_p is not None:
            if isinstance(self.deadline_p, bool) or not 0 < self.deadline_p < 1:
                raise ValueError("deadline_p must lie strictly between 0 and 1")
            if not self.deadline_s:
                raise ValueError("deadline_p needs a deadline (deadline_s)")

    @property
    def stats(self) -> list[str]:
        return list(STATS[:max(1, min(4, self.order))])


@dataclass
class Rate:
    engine: str
    device: str
    traj_per_s: float
    fixed_s: float
    events_per_traj: float | None
    source: str                            # pilot / table / log
    min_s: float = 0.0                     # run time of the smallest job, beyond fixed_s: a GPU chunk below
                                           # full occupancy lasts as long as its slowest trajectory
    power_w: float | None = None           # marginal power while busy, learned per model (else POWER)
    ddr_wave: int = 0                    # slots per launch for paged W7 only
    idle_w: float | None = None            # idle power of the board's image (else POWER)
    wave: int = 0                          # trajectories per round of the W7 array: a part takes as long as a whole
    host: float = 0.0                      # the PC's share of a board job's time (transfers); a busy CPU stretches it

    @property
    def round(self) -> int:
        return self.ddr_wave or self.wave


@dataclass
class Plan:
    engines: list[str]
    approx: str | None                     # the approximate engine, if any
    check: str | None                      # exact engine run after, as the bias check (None: in-plan)
    n: int
    n_check: int
    time_s: float
    energy_j: float
    bias: dict
    shares: dict
    score: float = 0.0
    feasible: bool = True
    why: str = ""
    check_time_s: float = 0.0              # sequential reference work included in time_s
    check_energy_j: float = 0.0
    promise: Pr.Promise | None = None      # only with Preferences.deadline_p

    def label(self) -> str:
        s = " + ".join(self.engines)
        if self.check:
            s += f", then check on {self.check}"
        return s


@dataclass
class Result:
    problem: str
    T: float
    prefs: dict
    plan: Plan
    alternatives: list[Plan]
    species: list[str]
    stats: dict                            # name -> array
    se: dict
    n: int
    chunks: list[dict]
    wall_s: float
    energy: dict
    bias_check: dict | None
    profile: dict
    notes: list[str] = field(default_factory=list)
    times: list[float] = field(default_factory=list)      # the output grid; stats are grid-time major
    provenance: dict = field(default_factory=dict)
    promise: dict | None = None            # the plan's promise and what happened (promise.Book.outcome)

    @property
    def values(self) -> list[str]:
        return self.species

    def at(self, t: float | None = None) -> dict:
        """{stat: array over values} at grid time t (default: the last); 'se' likewise."""
        G = max(1, len(self.times))
        K = len(self.species)
        g = G - 1 if t is None else min(range(G), key=lambda i: abs(self.times[i] - t))
        sl = slice(g * K, (g + 1) * K)
        return dict(t=self.times[g] if self.times else self.T,
                    stats={k: np.asarray(v)[sl] for k, v in self.stats.items()},
                    se={k: np.asarray(v)[sl] for k, v in self.se.items()})

    def report(self, top: int = 12) -> str:
        L = [f"{self.problem}, T = {self.T:g}: {self.n} trajectories in {self.wall_s:.1f} s",
             f"plan: {self.plan.label()}  (predicted {self.plan.time_s:.1f} s, {self.plan.energy_j:.0f} J)"]
        if self.plan.promise:
            L.append(f"promise: {self.plan.promise.describe()} (deadline {self.prefs['deadline_s']:g} s)")
        if self.promise:
            o = self.promise
            word = {None: "no promise to keep", True: "promise kept", False: "LATE for its promise"}
            L.append(f"took {o['actual_s']:.6g} s: {word[o['kept']]}, deadline {'met' if o['met_deadline'] else 'MISSED'}"
                     + (f"; the board's own time {o['engine_actual_s']:.6g} s: {word[o['engine_kept']]}"
                        if "engine_actual_s" in o else ""))
        if self.profile.get("gpu_policy"):
            policy = self.profile["gpu_policy"]
            L.append(f"GPU policy chose {policy['choice']} ({policy['reason']})")
        if self.profile.get("board_images"):
            candidate = self.profile["board_images"][0]
            L.append(f"10G candidate {candidate['image']} ({candidate['lanes']} lanes, "
                     f"estimated load {candidate['load_s']:.1f} s)")
        if self.profile.get("stopping"):
            stop = self.profile["stopping"]
            L[1] = (f"plan: {self.plan.label()} with up to {stop['cap']} trajectories "
                    f"(cap estimate {self.plan.time_s:.3g} s, {self.plan.energy_j:.3g} J)")
            if stop["looks"]:
                L.append(f"mean precision {stop['status']} ({stop['reason']}) after {len(stop['looks'])} looks, "
                         f"{stop['confidence']:.1%} simultaneous error bound {stop['max_error']:.5g}")
        if self.profile.get("mfk_ssa"):
            runs = self.profile["mfk_ssa"]
            L.append(f"MFK–SSA: {sum(c['mfk_steps'] for c in runs)} fast steps, "
                     f"{sum(c['repartitions'] for c in runs)} repartitions, "
                     f"{sum(c['ssa_events'] for c in runs)} SSA events in {sum(c['wall_s'] for c in runs):.3g} s")
        if self.plan.approx:
            L.append(f"planned reference budget {self.plan.n_check} trajectories "
                     f"({self.plan.check_time_s:.3g} s and {self.plan.check_energy_j:.3g} J beyond production)")
        if self.profile.get("outputs"):
            L.append(f"scope limited to {len(self.species)} requested outputs at each time")
        if not self.n and not self.chunks:
            L[0] = f"{self.problem}, T = {self.T:g} (plan only)"
            return "\n".join(L)
        mix = {}
        for c in self.chunks:
            mix[c["engine"]] = mix.get(c["engine"], 0) + c["n"]
        L.append("work: " + ", ".join(f"{k} {v} ({100 * v / max(1, self.n):.0f}%)" for k, v in mix.items()))
        runs = [c["w7"] for c in self.chunks if c.get("w7")]
        if runs:
            first = runs[0]
            L.append(f"W7 over 10G  {first['image_id']:08X}  repair on {first['repair'].upper()}")
            if first.get("selector") == "DDR":
                hits, misses = (sum(r[k] for r in runs) for k in ("hits", "misses"))
                L.append(f"DDR proposals on {first['proposals'].upper()}  resident blocks {first['pins']}"
                         f"  {hits:,} hits  {misses:,} misses")
                if first.get("cache"):
                    L.append(f"Model cache {first['cache']}  FPGA tables reused for "
                             f"{sum(r['warm_tables'] for r in runs)} groups")
        e = self.energy
        parts = []
        for dev in ("cpu", "gpu"):
            if f"{dev}_gross_J" in e:
                parts.append(f"{dev} {e[dev + '_gross_J']:.0f} J gross / {e[dev + '_net_J']:.0f} J net "
                             f"(idle {e[dev + '_idle_W'] or 0:.0f} W)")
        if "board_gross_J" in e:
            board = f"board CH1 {e['board_gross_J']:.4g} J gross at {e['board_W']:.3f} W"
            if e["board_J_per_event"] is not None:
                board += f", {1e9*e['board_J_per_event']:.3g} nJ/event"
            parts.append(board + (" (coarse)" if e["board_coarse"] else ""))
        if "board_predicted_J" in e:
            parts.append(f"board ~{e['board_predicted_J']:.2g} J (predicted)")
        L.append("Energy use  " + ", ".join(parts) if parts else "energy: not measured")
        if self.bias_check:
            b = self.bias_check
            if "looks" in b:
                L.append(f"reference cost {b['added_exact_n']} extra trajectories in {b['added_wall_s']:.3g} s "
                         f"({b['in_plan_exact_n']} already available, budget {b['budget']}, "
                         f"{len(b['looks'])} checks)")
            L.append(f"bias check ({b['exact_n']} exact vs {b['approx_n']} {b['engine']}): "
                     f"{b['status'].upper()} on {b['tested_species']} grid values "
                     f"({b['untested_rare_species']} sparse, {b['constant_outputs']} constant on either side); worst " +
                     ", ".join(f"{s} {v:.3g}" if v is not None else f"{s} unavailable" for s, v in b["worst"].items()) +
                     f" (limit {b['limit']:g})")
            if b["unresolved"]:
                L.append("  unresolved outputs for " + ", ".join(b["unresolved"]))
            weak = [f"{s} {d:.2g}" for s, d in b["detectable"].items() if d > b["limit"]]
            if weak:
                L.append("  the check cannot resolve biases at the limit for: " + ", ".join(weak)
                         + " (smallest detectable, standardized; more exact trajectories would)")
        for n in self.notes:
            L.append("note: " + n)
        if self.provenance:
            pv = self.provenance
            L.append("model features: " + (", ".join(pv["features"]) or "none") + "; ran on "
                     + ", ".join(f"{k} ({v['method']})" for k, v in pv["engines"].items()))
        sts = list(self.stats)
        last = self.at()
        if len(self.times) > 1:
            L.append(f"output grid: {len(self.times)} times, {self.times[0]:g} .. {self.times[-1]:g}; "
                     f"shown at t = {last['t']:g} (Result.at(t) for the others)")
        w = max(8, max(len(s) for s in self.species[:top]))
        L.append(f"{'species':<{w}}  " + "  ".join(f"{s:>18}" for s in sts))
        for i, sp in enumerate(self.species[:top]):
            L.append(f"{sp:<{w}}  " + "  ".join(f"{last['stats'][s][i]:>10.5g} ±{last['se'][s][i]:<7.2g}"
                                                for s in sts))
        if len(self.species) > top:
            L.append(f"... {len(self.species) - top} more species")
        return "\n".join(L)

    def save(self, path):
        """Save a completed ensemble to CSV or HDF5, selected by file extension."""
        from .results import save_result
        return save_result(self, path)

    def to_json(self) -> dict:
        d = dict(problem=self.problem, T=self.T, prefs=self.prefs, n=self.n, wall_s=self.wall_s,
                 plan=asdict(self.plan), alternatives=[asdict(p) for p in self.alternatives],
                 species=self.species, stats={k: np.asarray(v).tolist() for k, v in self.stats.items()},
                 se={k: np.asarray(v).tolist() for k, v in self.se.items()}, chunks=self.chunks,
                 energy=self.energy, bias_check=self.bias_check, profile=self.profile, notes=self.notes,
                 times=self.times, provenance=self.provenance)
        if self.promise:
            d["promise"] = self.promise
        return d


# ---- helpers ----------------------------------------------------------------------------------
def _key(p: E.Problem) -> str:
    """Plain models keep the key of the model text (so rates learned before v2 still apply); the
    others hash the IR. A grid of more than one time is part of the key."""
    if p.plain:
        from run_netstat import export
        # The parser retains at most two source templates. Reuse the
        # canonical text only when the caller's mutable copy still matches.
        snapshot = getattr(p.model, "_snapshot", None)
        if snapshot is not None and snapshot == p.network:
            text = getattr(snapshot, "_rate_text", None)
            if text is None:
                text = snapshot._rate_text = export(p.model)
        else:
            text = export(p.model)
    else:
        text = p.ir.dumps()
    grid = "" if len(p.times) == 1 else "|grid=" + ",".join(f"{t:g}" for t in p.times)
    return hashlib.sha1((text + f"|T={p.T:g}" + grid).encode()).hexdigest()[:16]


MIN_RATE_WALL_S = 1.0       # engine busy time a logged run needs to set that engine's rate
MIN_POWER_WALL_S = 2.0      # ... and its power (RAPL/NVML net of idle over 0.13 s gave 8.5 W)


def _learned(key: str) -> dict:
    """The latest measured rate and bias per engine for this problem, from the log."""
    out = {}
    if not LOG.exists():
        return out
    for line in LOG.read_text().splitlines():
        try:
            d = json.loads(line)
        except json.JSONDecodeError:
            continue
        if d.get("key") != key:
            continue
        for eng, r in d.get("rates", {}).items():
            if eng == "board_b":
                from . import images, w7
                if r.get("image_id") not in w7.SUPPORTED_IDS:
                    continue  # rates from ARM repair do not price FPGA repair
                if r.get("concurrent_cpu"):
                    continue  # do not discount a concurrent rate twice
                if r["image_id"] not in {images.RELEASES[x] for x in w7.DDR_IMAGES} and "host" not in r:
                    continue  # logged before 2026-12-24: may be a concurrent rate, not marked as one
            if "traj_per_s" in r:
                # a short run measures latency, not rate (100 Vilar trajectories on 20 threads: 726/s
                # against 2,600/s from long runs); it never replaces a rate from a run of >= 1 s
                old = out.get(eng, {}).get("rate")
                rank = lambda x: (x.get("wall_s", 0.0) >= MIN_RATE_WALL_S, not x.get("scaled_threads", False))
                if old is None or rank(r) >= rank(old):
                    out.setdefault(eng, {})["rate"] = r
            if "min_s" in r:
                out.setdefault(eng, {})["min_s"] = r["min_s"]
            # Subtracting an idle sample taken under load can produce
            # negative net energy. Keep the rate, never price a plan with it.
            power = r.get("busy_W")
            if power and 0 < power < math.inf and r.get("wall_s", 0.0) >= MIN_POWER_WALL_S:
                # a power measured with the device to itself is not replaced by one from a mixed run
                if not (r.get("power_shared") and out.get(eng, {}).get("busy_W_alone")):
                    out.setdefault(eng, {})["busy_W"] = r["busy_W"]
                    out[eng]["busy_W_alone"] = not r.get("power_shared", False)
        bc = d.get("bias_check")
        if bc and "worst_significant" in bc:        # checks made before the current rules are ignored
            out.setdefault(bc["engine"], {})["bias"] = bc["worst_significant"]
    return out


def _gpu_rate(M: int) -> float:
    xs = np.log([m for m, _ in GPU_RATE])
    ys = np.log([r for _, r in GPU_RATE])
    return float(np.exp(np.interp(math.log(max(M, 1)), xs, ys)))


def _mfk_solve(model, T: float, mode: str) -> dict:
    from mfk import MFK
    r = MFK(model).solve(T, mode=mode)
    return dict(success=bool(r["success"]), events=float(r["events"]))


def _mfk_isolated(model, T: float, mode: str, timeout: float = 600.0) -> dict:
    """MFK in a worker process. SciPy's LSODA (Fortran with Python callbacks) crashed the whole
    process twice with an access violation on Python 3.14, each time after hours of analyses
    (benchmark runs, 2026-12-16); in a worker, a crash costs only this advisory estimate."""
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=1, mp_context=mp.get_context("spawn")) as ex:
        return ex.submit(_mfk_solve, model, T, mode).result(timeout=timeout)


GPU_PROBE_N = 64          # trajectories in the GPU's latency probe: about the smallest job it is given


GPU_FLOOR_UP = 1.15       # a job of thousands waits for a slower slowest trajectory than the probe's 64
GPU_CACHE = 45e6          # bytes of trajectory state up to which the full rate holds (RTX 4060 Ti, 32 MB L2)


def _gpu_ir_rate(eng: E.Engine, p: E.Problem, prefs: Preferences, ev: float | None = None) -> float | None:
    """Trajectories/s of the general GPU engine, from one large job. GPU_RATE describes the plain one only:
    it priced 100,000 dividing cells at 2 ms, and they take 150. When a full job would outlast the pilot
    (ev events per trajectory), the job runs over the first part of the time span and gives events/s: the table
    put a repressilator with nonlinear laws at 17,000 trajectories/s, and it runs 2,600."""
    n = min(131072, _gpu_most(p))
    part = 0.5 * prefs.pilot_s * GPU_IR_RATE / (n * ev) if ev else 1.0
    try:
        if part < 1:
            c = eng.run(E.Problem(p.model, p.T * part), n, 7_000_124, timeout=2 * prefs.pilot_s)
            return c.work / max(c.wall_s - eng.fixed_s, 1e-3) / ev if c.work > 0 else None
        return n / max(eng.run(p, n, 7_000_124, timeout=prefs.pilot_s).wall_s - eng.fixed_s, 1e-3)
    except Exception:                          # too slow or too large: the table
        return None


def _gpu_most(p: E.Problem) -> int:
    """The largest GPU job at the full rate: 20,000 trajectories of 288 reactions ran at 0.8 of it, 32,768 at 0.45."""
    return max(E.DmGpu.full_occupancy, int(GPU_CACHE / (9 * p.M + 4 * p.N + 60)))


def _gpu_min_s(eng: E.Engine, p: E.Problem, prefs: Preferences, ev: float | None, learned: float | None) -> float:
    """The GPU's smallest job time: below full occupancy a chunk lasts as long as its slowest
    trajectory, each on one GPU thread (multisite2: 13 s for 64 trajectories, 17 s for 438, against
    0.5 s from the rate). From the log, else a probe; skipped when an optimistic estimate (direct
    method, about 1.5e7 events x reactions per second per thread) is negligible or already too long."""
    if learned is not None:
        return float(learned)
    est = (ev or 0.0) * p.M / 1.5e7
    if est < 0.02:
        return 0.0
    limit = 4 * prefs.pilot_s
    if est > limit:
        return est
    try:
        c = eng.run(p, GPU_PROBE_N, 7_000_123, timeout=limit)
        return GPU_FLOOR_UP * max(c.wall_s - eng.fixed_s, 0.0)
    except subprocess.TimeoutExpired:
        return limit
    except Exception:
        return est


def _pilot(eng: E.Engine, p: E.Problem, prefs: Preferences, ev_hint: float | None, n0: int | None = None,
           budget: float | None = None) -> tuple[Rate, list]:
    """Time the engine on growing ensembles until a run takes >= 1 s or the budget is spent."""
    n = n0 or prefs.threads
    budget = budget or prefs.pilot_s
    if ev_hint and eng.device == "cpu":
        # one trajectory per thread at ~5e6 events/s per thread: skip if even that is too long
        if ev_hint / 5e6 > prefs.pilot_s:
            return None, []
    spent, chunks = 0.0, []
    seed = 7_000_001
    try:
        eng.prepare(p, prefs.threads)           # one-time set-up is not part of the rate
    except Exception:
        return None, []
    while True:
        left = budget - spent
        if left <= 0.05:
            break
        try:                                    # pilot moments are not reused
            c = eng.run(p, n, seed, first=0, threads=prefs.threads, timeout=max(left, 0.5))
        except subprocess.TimeoutExpired:
            if not chunks:
                return None, []                 # not even `threads` trajectories within the budget
            break
        chunks.append(c)
        spent += c.wall_s
        if eng.name == "mfk_ssa" and eng.device == "gpu":
            break  # one representative batch, avoid scaling to millions of pilot trajectories
        if c.wall_s >= 1.0 or spent + 2.2 * c.wall_s > budget:
            break
        n *= 2
        seed += 1
    if not chunks:
        return None, []
    c = chunks[-1]
    rate, fixed = c.n / max(c.wall_s - eng.fixed_s, 0.2 * c.wall_s), eng.fixed_s
    if eng.name == "board" and c.info.get("path") == "10G":
        # as from the log: the lanes' own rate, and per call the PC's share and one more round of all slots
        # (the class's fixed_s is the JTAG path's 48 s)
        streams = c.info["streams"]
        rate = (c.n + streams) / c.info["drain_s"]
        fixed = eng.costs(p)[0] + streams / rate
    ev = c.work / c.n if (eng.exact or eng.name in ("ode_cpu", "ode_gpu")) and c.work > 0 else None
    return Rate(eng.name, eng.device, rate, fixed, ev, "pilot"), chunks


# ---- analysis ---------------------------------------------------------------------------------
def _windowed_lanes(p: E.Problem) -> list[str]:
    """The direct lanes average the rates that read a changing volume, by mass action or inside a nonlinear law."""
    if not ({"volume_linear", "volume_exponential"} & p.features):
        return []
    from .lane_w5 import volume_reactions
    return ["board", "lane_c"] if volume_reactions(p.ir) else []


def _startup_loss(p: E.Problem) -> tuple[float, str | None]:
    """Largest initial mass-action consumption rate per molecule able to hop.

    Use gross losses, so fast opposing channels cannot cancel in the estimate.
    Do not evaluate arbitrary programs, events or random draws during planning.
    """
    ir = p.ir
    if p.lattice is not None or ir is None or "lattice" not in p.features:
        return 0.0, None
    mobile = {i for r in ir.reactions if r.note == "hop" for i, v in r.net.items()
              if v < 0 and ir.x0[i] > 0}
    loss = {}
    for j, r in enumerate(ir.reactions):
        if r.note == "hop" or r.prop.form != "mass_action":
            continue
        targets = [(i, -v) for i, v in r.net.items() if i in mobile and v < 0]
        if targets:
            rate = ir.propensity(j, ir.x0)
            for i, amount in targets:
                loss[i] = loss.get(i, 0.0) + rate * amount / ir.x0[i]
    if not loss or max(loss.values()) <= 0:
        return 0.0, None
    i = max(loss, key=loss.get)
    return float(loss[i]), ir.species[i]


def _configure_splits(p: E.Problem, prefs: Preferences, engines: list[E.Engine]) -> dict:
    """Resolve startup levels once, before timing pilots or looking up learned costs."""
    schedules = {}
    initial = None
    for eng in engines:
        if not isinstance(eng, (E.SplitCpu, E.SplitGpu, E.BoardVx)):
            continue
        kdt = getattr(prefs, eng.name + "_kdt")
        requested = getattr(prefs, eng.name + "_levels")
        levels = requested
        detail = {}
        if requested == "auto":
            if initial is None:
                initial = _startup_loss(p)
            rate, species = initial
            eng.configure(kdt, 0)
            h = eng.dt(p) if rate > 0 else 0.0
            # Target 20% initial consumption in the shortest interval.
            # This caps extra work at 20 cuts and does not bound bias.
            levels = 0
            while levels < 20 and rate * h > 0.2 * (1 << levels):
                levels += 1
            detail = dict(initial_loss_rate=rate, limiting_species=species)
        eng.configure(kdt, levels)
        schedules[eng.name] = dict(kdt=eng.kdt, requested=requested, levels=eng.levels, **detail)
    return schedules


def _outputs(p, prefs):
    """Resolve the estimands before looking at any pilot or production samples."""
    names = p.values
    if prefs.outputs is None:
        return names, None
    requested = prefs.outputs
    if isinstance(requested, str) or not requested or len(set(requested)) != len(requested):
        raise ValueError("outputs must be a non-empty sequence of distinct names")
    positions = []
    for name in requested:
        if names.count(name) != 1:
            raise ValueError(f"unknown or ambiguous output {name!r}")
        positions.append(names.index(name))
    return list(requested), [g * len(names) + i for g in range(len(p.times)) for i in positions]


def _ddr_event_hint(eligible, learned):
    """Reuse a measured count when only the matching DDR engine is eligible."""
    if eligible.keys() != {"board_b"} or not eligible["board_b"].paged:
        return None
    rate = learned.get("board_b", {}).get("rate") or {}
    if rate.get("image_id") != eligible["board_b"].image_id or rate.get("width", 1) != 1:
        return None
    value = rate.get("events_per_traj")
    if isinstance(value, (float, int)) and math.isfinite(value) and value >= 0:
        return value
    return None


def analyze(p: E.Problem, prefs: Preferences, engines: list[E.Engine], fixed_cuda=False) -> tuple[dict, dict, dict]:
    """Structure, eligibility, pilots and rates. Returns (profile, rates, pilot moments)."""
    if prefs.board_meter is not None and (not isinstance(prefs.board_meter, str) or not prefs.board_meter.strip()):
        raise ValueError("board_meter must be a USB serial port or auto")
    if prefs.metering not in ("cached", "fresh", "off"):
        raise ValueError("metering must be cached, fresh or off")
    # A Session owns an isolated model, horizon and output grid. The
    # learned rates and device availability are still checked on each call.
    cache = getattr(p, "_session_cache", {})
    if "key" not in cache:
        cache["key"] = _key(p)
    key = cache["key"]
    outputs, idx = _outputs(p, prefs)
    if prefs.mfk_ssa and (not math.isfinite(prefs.accuracy) or prefs.accuracy <= 0):
        raise ValueError("mfk_ssa requires a positive accuracy for independent exact checks")
    if prefs.stopping and (prefs.mfk_ssa or prefs.accuracy != 0 or prefs.precision is not None):
        raise ValueError("stopping requires exact simulation, an explicit n cap and no fixed precision target")
    if idx is not None:
        key += "|outputs=" + json.dumps(outputs, separators=(",", ":"))
    if prefs.stopping or prefs.mfk_ssa or fixed_cuda:
        key += "|v19"  # keep IR-only and repeated-call costs out of the legacy planner
    if prefs.mfk_ssa and prefs.mfk_device == "gpu":
        key += "|mfk-gpu"
    if type(prefs.check_stages) is not int or prefs.check_stages not in (1, 2):
        raise ValueError("check_stages must be 1 or 2")
    if prefs.check_power is not None and not 0 < prefs.check_power < 1:
        raise ValueError("check_power must lie strictly between 0 and 1")
    schedules = {}
    if p.lattice is not None or "lattice" in p.features:
        schedules = _configure_splits(p, prefs, engines)
        for name, sched in sorted(schedules.items()):
            key += f"|{name}={sched['kdt']!r},{sched['levels']}"
    learned = {} if prefs.stopping else _learned(key)
    prof = dict(name=p.name, M=p.M, N=p.N, max_order=p.max_order, lane_size=p.lane_size, key=key,
                lattice=None, eligible={}, excluded={}, features=sorted(p.features), grid=len(p.times),
                values=len(outputs), windowed=_windowed_lanes(p), split_schedules=schedules)
    if idx is not None:
        prof["outputs"] = outputs
    if fixed_cuda:
        return prof, {}, {}
    if prefs.stopping:
        prof["stopping"] = prefs.stopping.design(p, outputs, prefs.n)
    if p.lattice is not None:
        V = int(np.prod(p.lattice.shape))
        prof["lattice"] = dict(shape=list(p.lattice.shape), voxels=V)
    for eng in engines:
        if eng.name == "mfk_ssa" and not prefs.mfk_ssa:
            continue
        if (prefs.stopping or prefs.mfk_ssa) and eng.name not in ("rssa_cpu", "ir_ref", "mfk_ssa"):
            continue
        if (prefs.stopping or prefs.mfk_ssa) and eng.name == "rssa_cpu" and not (E.STUDY / eng.exe).is_file():
            prof["excluded"][eng.name] = "compiled RSSA unavailable"
            continue
        # Avoid materializing the entire IR for devices the caller excluded.
        why = eng.capable(p) if eng.device in prefs.devices else f"device {eng.device} not allowed"
        why = why or eng.eligible(p)
        if eng.name in prof["windowed"] and prefs.accuracy <= 0:
            why = why or "window-averaged volume rates require a positive accuracy tolerance"
        numerical = eng.name in ("ir_ref", "ode_cpu", "ode_gpu") and "rate_rule" in p.features
        if numerical and prefs.accuracy <= 0:
            why = why or "rate rules require numerical integration and a positive accuracy tolerance"
        if not eng.exact and prefs.accuracy <= 0:
            why = why or "approximate, and only exact results were asked for"
        if why:
            prof["excluded"][eng.name] = why
        else:
            prof["eligible"][eng.name] = E.IrRef.ode_method if numerical and eng.name == "ir_ref" else eng.method
    # the IR reference engine is the engine of last resort: slow (Python), it runs only what no
    # faster exact engine covers (growth, events, rational laws, an output grid, ...)
    if "ir_ref" in prof["eligible"] and any(x in prof["eligible"] for x in EXACT
                                            if x != "ir_ref" and x not in prof["windowed"]):
        del prof["eligible"]["ir_ref"]
        prof["excluded"]["ir_ref"] = "a faster exact engine covers this model"
    elig = {e.name: e for e in engines if e.name in prof["eligible"]}
    if any(x in elig for x in prof["windowed"]):
        # measured once per model, output choice and limit; a Session keeps it
        want = ("window_error", prefs.accuracy, tuple(prefs.stats), tuple(outputs))
        if want not in cache:
            from . import window_error
            names = p.values
            cache[want] = window_error.measure(p, prefs.accuracy, prefs.stats, None if idx is None else [names.index(x) for x in outputs],
                                               max(prefs.pilot_s, 2.0), prefs.threads,
                                               worth=(1.0 if hasattr(p, "_session_cache") else 0.3) * _n_for(prefs, prof))
        prof["window_error"] = we = cache[want]
        p.window_eps = we["eps"]                                    # the lanes run the windows that were measured
        if we["status"] == "fail":
            for x in prof["windowed"]:
                if elig.pop(x, None):
                    del prof["eligible"][x]
                    prof["excluded"][x] = "averaging the volume over time windows changes the results by more than the accuracy limit"
    if prefs.stopping:
        # No pilot trajectories outside the cap. A single exact CPU backend
        # serves every look, regardless of timing, logs or realized values.
        return prof, {}, {}

    # events per trajectory: MFK if cheap (it also says how far apart scales are), then an exact pilot
    ev_hint = None
    if not prefs.mfk_ssa and p.plain and p.N <= 400 and p.max_order <= 2:
        try:
            # A session can already have a successful MFK estimate. For a
            # fresh model use the measured count only when the same logged
            # single-lane rate will be used below and no other engine needs MFK.
            if "events" not in cache:
                ev_hint = _ddr_event_hint(elig, learned)
            if ev_hint is not None:
                prof["event_hint_source"] = "W7 log"
            elif ("sweep_hint" in cache and prefs.n and elig.keys() == {"board_b"}
                  and elig["board_b"].paged and prefs.precision is None):
                # Advisory latency estimate only. A fixed ensemble with a
                # single execution path does not need a new MFK subprocess.
                ev_hint = cache["sweep_hint"]
                prof["event_hint_source"] = "previous W7 rate point"
            elif "events" not in cache:
                r = _mfk_isolated(p.model, p.T, "full" if p.N <= 150 else "diag")
                if r["success"]:
                    cache["events"] = r["events"]
            if "events" in cache:
                ev_hint = cache["events"]
                prof["mfk_events_per_traj"] = ev_hint
                prof["event_hint_source"] = "MFK"
        except Exception as ex:                       # MFK is advisory
            prof["mfk_error"] = str(ex)[:200]
    rates, pilot_moms = {}, {}
    event_sources = ("lane_c", "rssa_cpu", "ode_cpu", "ode_gpu", "ir_ref")
    # never refuse a model: the general exact CPU engine stays even when its pilot is over budget
    last_resort = next((n for n in ("rssa_cpu", "ir_ref") if n in elig), None)
    for name in list(elig):
        eng = elig[name]
        if prefs.mfk_ssa and name != "mfk_ssa":
            continue  # price exact work separately using the actual check schedule
        if name == "ir_ref" and "ode_cpu" in rates:
            # Keep the numerical reference available for explicit comparisons
            # without launching a second pool during every compiled CPU pilot.
            prof["excluded"][name] = "compiled ODE solver available"
            del prof["eligible"][name]
            del elig[name]
            continue
        lr = learned.get(name, {}).get("rate")
        if name == "board_b":
            from . import images
            # Price whole groups (64 resident slots or 16 DDR slots). Never change the
            # resident image for a pilot. Include cold-start cost even when
            # a previous run supplied the throughput.
            ready = eng.probe(p)
            if eng.paged:
                from . import w7
                prof["board_images"] = [dict(
                    image=eng.variant, family="ddr", lanes=eng.width,
                    load_s=0. if ready else E.Board.net_program_s,
                    bounds=w7.ddr_bounds(p.network.x0, eng.variant, profile=p.ddr_profile),
                    copy_profile=deepcopy(p.ddr_profile))]
            slots = eng.streams(p)
            width = min(eng.width, max(1, -(-(prefs.n or eng.width*slots)//slots)))
            host = 0.
            if lr and lr["image_id"] == eng.image_id and lr.get("width", 1) == width:
                tps = lr["traj_per_s"]
                events = lr.get("events_per_traj")
                host = lr.get("host", 0.)
                source = "log"
            elif ready and not eng.paged:
                try:
                    c = eng.run(p, slots*width, 7_000_001)
                except RuntimeError as ex:
                    prof["excluded"][name] = str(ex)
                    del prof["eligible"][name]
                    del elig[name]
                    continue
                pilot_moms[name] = c.parts
                tps, events, source = c.n / c.wall_s, c.work / c.n, "10G pilot"
                host = _host_share([c])
            else:
                events = next((rates[k].events_per_traj for k in event_sources
                               if k in rates and rates[k].events_per_traj), ev_hint)
                if events is None:
                    events = sum(r.propensity(eng.lane.initial) for r in eng.lane.channels) * p.T / (1 << eng.lane.frac)
                # Cold egfr_net estimates, in M events/s and seconds per
                # launch beyond simulation. Interpolate three active lanes on v8.
                # A warm pilot measures the actual model's exit frequency.
                speed, overhead = (122.21, .026)
                if eng.width == 4:
                    speed, overhead = {1: (121.92, .0273), 2: (243.40, .0370),
                                       3: (364.56, .0504), 4: (485.72, .0637)}[width]
                elif eng.width == 5:
                    # Mean accepted rate and median wall minus run per wave.
                    # w7_auto_{egfr,service} and w7_{five,service}_{private,shared}
                    if eng.variant == images.W7_AUTO:
                        speed, overhead = {1: (123.52, .0243), 2: (246.68, .0379), 3: (370.01, .0489),
                                           4: (493.37, .0583), 5: (616.53, .0982)}[width]
                    elif eng.private:
                        speed, overhead = {1: (121.89, .0272), 2: (243.32, .0402), 3: (364.79, .0506),
                                           4: (485.96, .0628), 5: (606.91, .0746)}[width]
                    else:
                        speed, overhead = {1: (121.88, .0274), 2: (243.29, .0379), 3: (364.76, .0469),
                                           4: (485.90, .0622), 5: (606.76, .0737)}[width]
                if eng.paged:
                    # 16-slot BCR with resident subtrees. Miss-heavy layouts
                    # can be slower. Learn a model-specific rate after use.
                    if eng.variant in images.FLOW_IMAGES:
                        # 16 slots per 50 cycles, calibrated on resident BCR.
                        speed, overhead = 50.702, .013 if ready and eng.program is not None else .052
                    elif eng.variant == images.W7_DDR_PIPE:
                        # Pipelined PL DDR3, four-block BCR (w7_pipe_16_host_bcr).
                        speed, overhead = 22.075, .013 if ready and eng.program is not None else .052
                    elif eng.variant == images.W7_DDR_MIG:
                        # PL DDR3, four-block BCR (w7_mig_15_bcr).
                        speed, overhead = 22.024, .013 if ready and eng.program is not None else .052
                    elif eng.variant == images.W7_DDR_HP:
                        # Direct HP0, four-block BCR (w7_hp_14_bcr20).
                        speed, overhead = 22.077, .012 if ready and eng.program is not None else .048
                    elif eng.variant == images.W7_DDR_AUTO:
                        # v13 BCR with warm tables vs the initial dependency load.
                        speed, overhead = 22.077, .030 if ready and eng.program is not None else .075
                    else:
                        speed, overhead = (21.225, .0457) if eng.variant == images.W7_DDR_PL else (.645, .018)
                counted = None
                if eng.paged:
                    from . import ddr_cost
                    if "ddr_launch" not in cache or cache["ddr_launch"][0] != eng.variant:
                        cache["ddr_launch"] = eng.variant, ddr_cost.launch(eng.lane, eng.program, eng.variant,
                                                                           budget=prefs.pilot_s)
                    counted = cache["ddr_launch"][1]
                if counted:
                    # this network's own work, counted by the C reference; the board is not used
                    launch_s, events = counted
                    tps, source = slots / launch_s, "counted work"
                else:
                    tps = slots*width / (overhead + slots*width*events/(speed*1e6))
                    source = "W7 estimate"
                host = 0. if eng.paged else overhead * tps / (slots*width)
            fixed = 0. if ready else E.Board.net_program_s
            if eng.paged and eng.program is None:
                fixed += 2.99 if eng.variant in (images.W7_DDR_PL, *images.AUTO_DDR_IMAGES) else 2.60  # BCR planning and upload
            elif eng.paged and not ready:
                fixed += .070  # Image switching always invalidates the staged payload.
            rates[name] = Rate(name, "board", tps, fixed,
                               events, source, min_s=slots*width/tps, ddr_wave=slots if eng.paged else 0,
                               wave=0 if eng.paged else slots*width, host=host)
            continue
        if lr and name == "board":
            # the board's per-call costs depend on the path (10G or JTAG) and on whether the image is loaded
            if lr.get("path", "jtag") != ("10G" if eng.net_image(p) else "jtag"):
                lr = None
            else:
                ready = eng.probe(p) if eng.net_image(p) else E.Board.loaded == eng.size(p)
                fx, prg, _ = eng.costs(p)
                tail = eng.streams(p) / lr["traj_per_s"] if lr.get("path") == "10G" else 0.0
                rates[name] = Rate(name, eng.device, lr["traj_per_s"],
                                   fx + (0.0 if ready else prg) + tail,
                                   lr.get("events_per_traj"), "log")
                continue
        if lr:
            fx_l = min(lr.get("fixed_s", eng.fixed_s), max(2 * eng.fixed_s, eng.fixed_s + 0.2))
            rates[name] = Rate(name, eng.device, lr["traj_per_s"], fx_l, lr.get("events_per_traj"), "log")
            continue
        if eng.device == "cpu":
            r, ch = (_pilot(eng, p, prefs, ev_hint, n0=1) if name == "mfk_ssa"
                     else _pilot(eng, p, prefs, ev_hint))
            if r is None and name == last_resort:
                # never refuse a model: the exact CPU engine stays, costed from MFK events (or a guess)
                tps = prefs.threads * 3e6 / ev_hint if ev_hint else prefs.threads / 600.0
                r = Rate(name, "cpu", tps, eng.fixed_s, ev_hint, "estimate (pilot over budget)")
            if r is None:
                prof["excluded"][name] = "its pilot did not finish one trajectory per thread within the budget"
                del elig[name]
                continue
            rates[name] = r
            pilot_moms[name] = [q for c in ch for q in c.parts]
        elif name == "board_vx" and not eng.probe(p):
            # the voxel image is not loaded: cost it from the lanes' cycles (loading it is ~100 s, worth it only
            # if the plan picks the board); once it serves, a pilot as below
            rates[name] = Rate(name, eng.device, eng.estimate_tps(p), eng.fixed_s + E.Board.net_program_s, None,
                               "cycle estimate (voxel image not loaded)")
        elif name != "dm_gpu" and (name != "board" or eng.probe(p)):
            # A tiny CUDA pilot mostly measures context creation. For ODEs
            # start with enough threads to cover several blocks per SM.
            initial = 16384 if name == "ode_gpu" else 1024
            if name == "mfk_ssa":
                initial = min(prefs.n or 4096, 4096)
            try:
                r, ch = _pilot(eng, p, prefs, ev_hint, n0=initial, budget=4 * prefs.pilot_s)
            except RuntimeError as ex:
                if name != "ode_gpu":
                    raise
                prof["excluded"][name] = f"CUDA rate-rule pilot failed: {str(ex)[:250]}"
                del prof["eligible"][name]
                del elig[name]
                continue
            if r is None:
                prof["excluded"][name] = f"its pilot did not finish {initial:,} trajectories within the budget"
                del prof["eligible"][name]
                del elig[name]
                continue
            rates[name] = r
            pilot_moms[name] = [q for c in ch for q in c.parts]
    ev = next((rates[n].events_per_traj for n in event_sources if n in rates and rates[n].events_per_traj), ev_hint)
    prof["events_per_traj"] = ev
    if "dm_gpu" in elig and "dm_gpu" not in rates:
        if ev:
            rates["dm_gpu"] = Rate("dm_gpu", "gpu", _gpu_rate(p.M) / ev, E.DmGpu.fixed_s, ev, "table")
        else:
            prof["excluded"]["dm_gpu"] = "no events-per-trajectory estimate to cost it"
    for name in rates:
        if learned.get(name, {}).get("busy_W"):
            rates[name] = replace(rates[name], power_w=float(learned[name]["busy_W"]))
    if "dm_gpu" in rates:
        rates["dm_gpu"] = replace(rates["dm_gpu"], min_s=_gpu_min_s(elig["dm_gpu"], p, prefs, ev,
                                                                    learned.get("dm_gpu", {}).get("min_s")))
        if rates["dm_gpu"].source == "table" and p.lattice is None and not E.DmGpu._old(p):
            tps = _gpu_ir_rate(elig["dm_gpu"], p, prefs, ev)
            if tps:
                rates["dm_gpu"] = replace(rates["dm_gpu"], traj_per_s=tps, source="pilot")
        prof["gpu_min_s"] = rates["dm_gpu"].min_s
    if "board" in elig and "board" not in rates:
        if ev:
            board = elig["board"]
            size = board.size(p)
            ready = board.probe(p) if board.net_image(p) else E.Board.loaded == size
            prof["lane_size"] = size
            fx, prg, per = board.costs(p)
            records = 1 + sum(0 < t < p.T for t in p.times)
            capacity = BOARD_RATE[size] * board.lanes(p) / E.BOARD_IMAGES[size]
            tps = 1.0 / (1.0 / min(capacity / ev, board.drain_rate(p) / records) + per)
            fixed = fx + (0.0 if ready else prg) + (board.streams(p) / tps if per == 0 else 0)
            rates["board"] = Rate("board", "board", tps, fixed, ev,
                                  "table + 10G job costs" if per == 0 else "table + measured JTAG overheads")
        else:
            prof["excluded"]["board"] = "no events-per-trajectory estimate to cost it"
    for name, r in rates.items():
        if r.device == "board":
            busy_w, idle_w = board_power(elig[name], p)
            rates[name] = replace(r, idle_w=idle_w, power_w=busy_w if r.power_w is None else r.power_w,
                                  host=(DIRECT_HOST_S + elig[name].costs(p)[0] - elig[name].net_fixed_s) / chunk_s(r)
                                  if name == "board" and elig[name].net_image(p) else DIRECT_HOST_S / chunk_s(r)
                                  if name == "board" else r.host)
    # kurtosis, for sizing n from a precision target
    if any(pilot_moms.values()):
        allm = Moments.merge_all([q for v in pilot_moms.values() for q in v])
        if idx is not None:
            allm = allm.select(idx)
        live = allm.var > 0
        prof["pilot_max_exkurt"] = float(np.max(allm.exkurt[live])) if live.any() else 0.0
        prof["pilot_exkurt_p90"] = float(np.quantile(allm.exkurt[live], 0.9)) if live.any() else 0.0
        prof["pilot_trajectories"] = int(allm.n)
    return prof, rates, pilot_moms


# ---- planning ---------------------------------------------------------------------------------
def _n_for(prefs: Preferences, prof: dict) -> int:
    if prefs.n:
        return int(prefs.n)
    prec = prefs.precision or (prefs.accuracy / 2 if prefs.accuracy > 0 else None)
    if not prec:
        return 10000
    f = dict(SE_FACTOR)                         # kurtosis: a robust high quantile, so one rare
    f["var"] = 2.0 + min(20.0, max(0.0, prof.get("pilot_exkurt_p90", 0.0)))   # species does not set n
    return int(math.ceil(max(f[s] for s in prefs.stats) / prec ** 2))


def _bias_of(name: str, learned: dict) -> dict:
    """The prior, raised wherever a bias check found a significant bias on this model."""
    pr = BIAS_PRIOR.get(name, {s: 0.0 for s in STATS})
    lb = learned.get(name, {}).get("bias") or {}
    return {s: max(pr.get(s, 0.0), lb.get(s, 0.0)) for s in STATS}


CHECK_VERIFIES = ("mean", "var")     # statistics the bias check is sized to verify at the limit
CHECK_POWER_Z = 0.84                  # one-sided normal quantile of the power wanted (80 %)


def _check_threshold(tests: int, groups: int = 32) -> float:
    """The bias check's significance threshold (Bonferroni-t, family-wise 0.01; see _bias_check)."""
    from scipy import stats as sst
    return float(sst.t.ppf(1 - 0.01 / (2 * max(tests, 1)), max(groups - 1, 2)))


def _n_check(prefs: Preferences, n: int, species: int = 64, *, approx_n: float | None = None) -> int:
    """Nominal sample budget for distinguishing a mean or variance shift from zero.
    This is a planning heuristic, not the probability of accepting equivalence. E5 found a
    check sized for the mean alone (max(1000, (3/a)^2)) caught a 0.13 variance bias 0 times in 20.
    Skewness and kurtosis would need 3-12x more; the report gives their detectable bias instead.
    `species` counts all requested outputs across grid times, including observables.

    With check_power, require enough room for both the interval radius
    and a simultaneous normal quantile of the observed absolute gaps at
    zero bias. This models all requested moments and caps exact work at n.
    Estimated standard errors, nonnormality and the cap can reduce power.
    """
    a = max(prefs.accuracy, 1e-3)
    stats = [s for s in prefs.stats if s in CHECK_VERIFIES] or ["mean"]
    tests = max(1, species * len(prefs.stats))
    thr = _check_threshold(tests * prefs.check_stages)
    margin = CHECK_POWER_Z
    if prefs.check_power is not None:
        from scipy.stats import norm
        stats = prefs.stats
        margin = float(norm.isf((1 - prefs.check_power) / (2 * tests)))
    approx_n = n if approx_n is None else approx_n
    need = 1000
    for s in stats:
        room = (a / (thr + margin)) ** 2 / SE_FACTOR[s] - 1.0 / max(approx_n, 1)
        need = max(need, math.ceil(1.0 / room) if room > 0 else n)
    return int(min(n, need))


def _check_targets(budget, stages):
    """Cumulative exact counts, fixed before examining the differences."""
    if stages == 2 and budget > 1:
        return [(budget + 1) // 2, budget]
    return [budget]


# Ablations of the execution model, for measuring what each part buys (paper experiment E10).
# Empty in normal use. "host_cores": CPU engines take every thread beside the GPU and board;
# "chunk_cost": plans ignore the per-call cost every chunk pays; "min_s": plans and dispatcher ignore
# an engine's smallest-job time; "tail": the dispatcher's tail rule is off (engines take full chunks
# until the work runs out).
ABLATE: set[str] = set()


def _min_s(r: Rate) -> float:
    return 0.0 if "min_s" in ABLATE else r.min_s


def _run_s(r: Rate, n: float) -> float:
    """Run time of n trajectories, without the per-call cost. A GPU job runs them all at once: it lasts as long
    as its slowest trajectory until the GPU fills up, then n over the rate, and in between somewhat longer than
    either (measured 2026-12-24 on four models, 64 to 200,000 trajectories: within 20 %)."""
    if r.device == "gpu":
        return (_min_s(r) ** 3 + (n / r.traj_per_s) ** 3) ** (1 / 3)
    return max(n / r.traj_per_s, _min_s(r))


def _count(r: Rate, s: float) -> float:
    """Trajectories an engine finishes in s seconds of run time (0 if a GPU job cannot end in time)."""
    if r.device == "gpu":
        return r.traj_per_s * max(0.0, max(s, 0.0) ** 3 - _min_s(r) ** 3) ** (1 / 3)
    return r.traj_per_s * max(s, 0.0)


def _finish(rates: list[Rate], start: list[float], n: float) -> float:
    """The time T at which engines that start computing at start[i] have done n trajectories together."""
    lo, hi = 0.0, min(s + _run_s(r, n) for r, s in zip(rates, start))
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if sum(_count(r, mid - s) for r, s in zip(rates, start)) >= n else (mid, hi)
    return hi


def _schedule(rates: list[Rate], n: float) -> tuple[float, dict]:
    """Finish time T with sum_i r_i (T - f_i)+ = n, and each engine's share."""
    # A concurrent CPU can take the remainder. Evaluate the two whole-wave
    # allocations bracketing the continuous optimum, including startup costs.
    board = next((r for r in rates if r.round), None)
    cpu = next((r for r in rates if r.device == "cpu"), None)
    if board and len(rates) == 1:
        rounded = math.ceil(n/board.round)*board.round
        return board.fixed_s + max(_min_s(board), rounded/board.traj_per_s), {board.engine: 1.}
    if board and cpu and len(rates) == 2:
        wave = board.round
        split = (n + cpu.traj_per_s*(cpu.fixed_s-board.fixed_s)) / (1+cpu.traj_per_s/board.traj_per_s)
        lo = max(0, math.floor(split/wave))
        choices = []
        for groups in (lo, lo+1):
            b = groups*wave
            if b >= n:
                continue
            t_cpu = cpu.fixed_s + max(_min_s(cpu), (n-b)/cpu.traj_per_s)
            t_board = board.fixed_s + max(_min_s(board), b/board.traj_per_s) if b else 0.
            choices.append((max(t_cpu, t_board), b))
        if not choices:
            return _schedule([board], n)
        elapsed, b = min(choices)
        return elapsed, {board.engine: b/n, cpu.engine: (n-b)/n}
    if len(rates) > 1 and any(r.device == "gpu" for r in rates):
        T = _finish(rates, [r.fixed_s for r in rates], n)
        sh = {r.engine: _count(r, T - r.fixed_s) / n for r in rates}
        return max([T] + [r.fixed_s + _min_s(r) for r in rates if sh[r.engine] > 0]), sh
    rs = sorted(rates, key=lambda r: r.fixed_s)
    for k in range(len(rs), 0, -1):
        act = rs[:k]
        R = sum(r.traj_per_s for r in act)
        T = (n + sum(r.traj_per_s * r.fixed_s for r in act)) / R
        if T > act[-1].fixed_s:
            sh = {r.engine: r.traj_per_s * (T - r.fixed_s) / n for r in act}
            # an engine whose share is shorter than its smallest job ends later than T
            return max([T] + [r.fixed_s + _min_s(r) for r in act]), sh
    r = rs[0]
    return r.fixed_s + _run_s(r, n), {r.engine: 1.0}


def _energy(rates: list[Rate], shares: dict, n: float, T: float, prefs: Preferences) -> float:
    J = 0.0
    for r in rates:
        busy_w, idle_w = POWER[r.device]
        if r.power_w is not None:
            busy_w = r.power_w
        if r.idle_w is not None:
            idle_w = r.idle_w
        s = shares.get(r.engine, 0.0)
        busy = _run_s(r, s * n) if s > 0 else 0.0
        start_w = busy_w
        if r.device == "gpu" and r.power_w is None:
            # measured 2026-12-24: 34 to 40 W above idle with 1,280 trajectories, 67 to 95 W with 16,384 or more
            start_w = GPU_LOW_W
            busy_w = GPU_LOW_W + (busy_w - GPU_LOW_W) * min(1.0, s * n / E.DmGpu.full_occupancy)
        J += busy_w * busy + start_w * (r.fixed_s if s > 0 else 0)
        if prefs.energy_basis == "gross" and s > 0:
            J += idle_w * T
    return J


def chunk_s(r: Rate) -> float:
    """A chunk's length in seconds: long enough that the per-call cost stays near 4 %."""
    return max(2.0, 25.0 * r.fixed_s)


def _shared(S: list[Rate], prefs: Preferences) -> list[Rate]:
    """The rates of a set of engines as they run together: a CPU engine leaves cores to the other
    devices' host processes and one more to the PC itself (HOST_CORES), or more when that lets the board run
    better (_others); the CPU's threads stretch the PC's share of a board job (_host_slowdown); and with more
    than one engine, every chunk pays the engine's per-call cost (the plan's schedule pays it once)."""
    k = _others(S, prefs)
    t = prefs.threads
    out = []
    for r in S:
        f = max(1, t - k) / t if r.device == "cpu" and k else 1.0
        tps = r.traj_per_s * f
        if len(S) > 1 and "chunk_cost" not in ABLATE:
            tps /= 1.0 + r.fixed_s / chunk_s(r)
        if r.ddr_wave and any(peer.device == "cpu" for peer in S) and "host_cores" not in ABLATE:
            # Concurrent 10G service sustained 0.63-0.68 of standalone W7
            # throughput on this host. Allow one round for dispatch jitter.
            tps *= .65
            r = replace(r, min_s=max(r.min_s, r.ddr_wave/tps),
                        fixed_s=r.fixed_s + r.ddr_wave/tps)
        if r.host and any(peer.device == "cpu" for peer in S) and "host_cores" not in ABLATE:
            slow = 1.0 + (_host_slowdown(k, prefs.threads) - 1.0) * r.host
            tps /= slow
            r = replace(r, min_s=r.min_s * slow)
        if r.device == "cpu":
            r = replace(r, power_w=(POWER["cpu"][0] if r.power_w is None else r.power_w) * f)
        out.append(replace(r, traj_per_s=tps))
    return out


# cores a device's host side needs while a CPU engine runs beside it. Measured 2026-12-16 on the
# 20-core PC, Vilar: with the GPU and the board both running, a CPU engine of up to 15 threads left
# the board's calls alone; at 16-17 threads each of the board's ~110 UDP round trips per call waited
# for a core, adding 0.1-0.4 s per call. The GPU's process keeps about 3 cores busy.
HOST_CORES = {"gpu": 3, "board": 1}
# Measured 2026-12-24 on the same PC, direct lanes and W7 array beside JumpProcesses and RSSA: free cores ->
# how much longer the PC's part of a board job takes. The lanes' own time does not change. A reply that finds
# every core busy waits up to 10 ms, and a job has hundreds; thread priority and busy waiting did not help.
HOST_FREE, HOST_SLOWDOWN = (2, 4, 6), (6.0, 3.5, 2.0)
DIRECT_HOST_S = 0.04          # the PC's part of one job on the direct lanes


def _host_slowdown(k: int, threads: int) -> float:
    spare = max(0, (os.cpu_count() or threads) - threads)
    return float(np.interp(k + spare, HOST_FREE, HOST_SLOWDOWN))


def _others(S: list[Rate], prefs: Preferences) -> int:
    """Cores a CPU engine leaves free: the least the other devices need, or HOST_FREE[-1] beside the board
    when that makes the set faster (short board rounds with many transfers)."""
    if "host_cores" in ABLATE:
        return 0
    k = sum(HOST_CORES.get(r.device, 1) for r in S if r.device != "cpu")
    if not k:
        return 0
    k, t = k + 1, prefs.threads
    if not any(r.device == "cpu" for r in S) or not any(r.host for r in S):
        return k

    def total(free):
        return sum(r.traj_per_s * max(1, t - free) / t if r.device == "cpu" else
                   r.traj_per_s / (1.0 + (_host_slowdown(free, t) - 1.0) * r.host) for r in S)
    return max((k, max(k, HOST_FREE[-1])), key=total)


def cpu_threads(names: list[str], rates: dict, prefs: Preferences) -> int:
    """rates: of the engines alone, not adjusted by _shared."""
    return max(1, prefs.threads - _others([rates[x] for x in names], prefs))


def _exact_plans(jobs, prof, rates, prefs, n, check, promises=None):
    production_s = production_j = 0.
    if prefs.mfk_ssa:
        if "mfk_ssa" not in rates:
            raise ValueError(f"mfk_ssa needs an eligible {prefs.mfk_device.upper()} and model: " + str(prof["excluded"]))
        hybrid = [rates["mfk_ssa"]]
        production_s, share = _schedule(hybrid, n)
        production_j = _energy(hybrid, share, n, production_s, prefs)
    made = {}
    if promises:
        for name in jobs.names:
            primary = "mfk_ssa" if prefs.mfk_ssa else name
            made[name] = promises(Plan([primary], "mfk_ssa" if prefs.mfk_ssa else None, name if check else None,
                                       n, check, 0., 0., {}, {primary: 1.}))
    late = {name: _late(pr, prefs) for name, pr in made.items()} if promises else None
    rows = jobs.rank(jobs.batches, extra_s=production_s, extra_j=production_j, late=late)
    prof["exact_costs"] = dict(batches=jobs.batches, candidates=rows, persistent_cuda=jobs.persistent)
    plans = []
    for row in rows:
        name = row["engine"]
        primary = "mfk_ssa" if prefs.mfk_ssa else name
        plans.append(Plan([primary], "mfk_ssa" if prefs.mfk_ssa else None, name if check else None,
                          n, check, production_s + row["time_s"], production_j + row["energy_j"],
                          {}, {primary: 1.}, score=row["score"], feasible=row["feasible"], why=row["why"],
                          check_time_s=row["time_s"] if check else 0.,
                          check_energy_j=row["energy_j"] if check else 0., promise=made.get(name)))
    return plans


def _late(pr: Pr.Promise, prefs: Preferences) -> str:
    """Why a plan with this promise cannot be accepted, or an empty string."""
    if pr.time_s is None:
        return f"no {100 * pr.p:g} % promise: {pr.reason}"
    return f"promises the deadline at less than {100 * pr.p:g} %" if pr.time_s > prefs.deadline_s else ""


def plan(prof: dict, rates: dict, prefs: Preferences, n: int, promises=None) -> list[Plan]:
    """promises: plan -> promise.Promise, used with prefs.deadline_p in place of the predicted time."""
    learned = _learned(prof["key"])
    st = prefs.stats
    windowed = prof.get("windowed", ())
    # Lanes whose volume averages were measured to stay within the limit need no second ensemble to check them, and
    # share an ensemble with exact engines. They are still no reference for an approximate method.
    we = prof.get("window_error", {})
    measured = windowed if we.get("status") == "pass" and prefs.accuracy > 0 else ()
    numerical = "rate_rule" in prof.get("features", ())
    exact = [r for r in rates.values() if r.engine in EXACT and r.engine not in windowed
             and not (numerical and r.engine == "ir_ref")]
    approx = [r for r in rates.values() if r.engine in BIAS_PRIOR or (r.engine in windowed and r.engine not in measured)]
    plans = []
    # One engine per device. Numerical ODE engines may share an ensemble,
    # but cannot serve as exact references or claim zero bias.
    def pooled(rs):
        cpus = [r for r in rs if r.device == "cpu"]
        if not prefs.cpu_alternatives:
            cpus = sorted(cpus, key=lambda r: -r.traj_per_s)[:1]
        return cpus + [r for r in rs if r.device != "cpu"]
    pool, together = pooled(exact), pooled(exact + [r for r in rates.values() if r.engine in measured])
    if numerical:
        pool = [rates[name] for name in ("ode_cpu", "ir_ref", "ode_gpu")
                if name in rates and prefs.accuracy > 0]
        together, approx = pool, []
    for k in range(1, len(together) + 1):
        for S in combinations(together, k):
            if len({r.device for r in S}) != len(S):
                continue                                    # one engine per device
            S = _shared(list(S), prefs)
            T, sh = _schedule(S, n)
            if any(sh.get(r.engine, 0.0) <= 0.0 for r in S):
                continue                    # an engine with no share: the same plan as a subset, mislabelled
            plans.append(Plan([r.engine for r in S], None, None, n, 0, T, _energy(S, sh, n, T, prefs),
                              {} if numerical else {s: we["upper"][s] * sum(sh[r.engine] for r in S if r.engine in measured)
                                                    if measured else 0.0 for s in st}, sh))
    # Standalone rates are additive only across distinct devices. Sequential checks
    # can still reuse the device after the approximate engine has finished.
    values = prof.get("values") or prof.get("N") or 64
    for a in approx:
        b = _bias_of(a.engine, learned)
        if prefs.accuracy <= 0 or any(b.get(s, 1.0) > prefs.accuracy for s in st):
            continue
        peers = [r for r in pool if r.device != a.device]
        for k in range(len(peers) + 1):
            for S in combinations(peers, k):
                if len({r.device for r in S}) != len(S):
                    continue
                grp = _shared([a, *S], prefs)
                T, sh = _schedule(grp, n)
                if any(sh.get(r.engine, 0.0) <= 0.0 for r in grp):
                    continue
                Ej = _energy(grp, sh, n, T, prefs)
                # the bias check needs n_check exact trajectories: from the exact engines in the plan,
                # and any shortfall run after the plan on the fastest exact engine
                share_a = sh[a.engine]
                n_check = _n_check(prefs, n, values * prof.get("grid", 1), approx_n=n * share_a)
                check = None
                production_s, production_j = T, Ej
                n_in = sum(sh.get(r.engine, 0) for r in S) * n
                if n_in < n_check:
                    # Price all calls, including a second startup if the interim look is inconclusive.
                    targets = [n_in] + [t for t in _check_targets(n_check, prefs.check_stages) if t > n_in]
                    calls = [b - a for a, b in zip(targets, targets[1:])]
                    ex = min(pool, key=lambda r: sum(_schedule([r], m)[0] for m in calls), default=None)
                    if ex is None:
                        continue
                    for m in calls:
                        Tc, shc = _schedule([ex], m)
                        T += Tc
                        Ej += _energy([ex], shc, m, Tc, prefs)
                    check = ex.engine
                bias = {s: share_a * b.get(s, 0.0) for s in st}
                plans.append(Plan([r.engine for r in grp], a.engine, check, n, n_check, T, Ej, bias, sh,
                                  check_time_s=T - production_s, check_energy_j=Ej - production_j))
    if not plans:
        return []
    for p in plans:
        why = []
        if promises:
            p.promise = promises(p)
            if late := _late(p.promise, prefs):
                why.append(late)
        elif prefs.deadline_s and p.time_s > prefs.deadline_s:
            why.append("misses the deadline")
        if prefs.energy_j and p.energy_j > prefs.energy_j:
            why.append("over the energy budget")
        p.feasible, p.why = not why, "; ".join(why)
    feas = [p for p in plans if p.feasible] or plans
    T0 = min(p.time_s for p in feas)
    E0 = min(p.energy_j for p in feas)
    w = min(1.0, max(0.0, prefs.weight))
    for p in plans:
        p.score = (1 - w) * math.log(p.time_s / T0) + w * math.log(max(p.energy_j, 1e-9) / E0)
    return sorted(plans, key=lambda p: (not p.feasible, p.score))


# ---- execution --------------------------------------------------------------------------------
class _Meter:
    """CPU package (RAPL) and GPU board (NVML) energy, with an idle baseline (stage0/energy.py)."""

    # Share only idle power, never cumulative counter readings. A change
    # of available meters or of the sampling interval forces a new sample.
    _baseline = None
    _lock = threading.Lock()
    TTL = 60.

    def __init__(self, idle_s: float = 1.5, *, policy="cached"):
        self.source, self.age_s = "unavailable", None
        self.m = {}
        if policy == "off":
            self.source = "off"
            return
        try:
            from energy import Rapl
            self.m["cpu"] = Rapl()
        except Exception:
            pass
        try:
            from energy import Nvml
            self.m["gpu"] = Nvml()
        except Exception:
            pass
        self.idle = {}
        if self.m and idle_s > 0:
            key = (idle_s, tuple((k, type(v)) for k, v in self.m.items()))
            with self._lock:
                prev = self._baseline
                age = time.monotonic()-prev[1] if prev else math.inf
                if policy == "cached" and prev and key == prev[0] and 0 <= age < self.TTL:
                    self.idle = prev[2].copy()
                    self.source, self.age_s = "cached", age
                else:
                    a = self._read()
                    start = time.monotonic()
                    time.sleep(idle_s)
                    b = self._read()
                    end = time.monotonic()
                    self.idle = {k: (b[k]-a[k])/(end-start) for k in a}
                    self.source, self.age_s = "fresh", 0.
                    if all(math.isfinite(w) and w >= 0 for w in self.idle.values()):
                        type(self)._baseline = key, end, self.idle.copy()
                    else:
                        type(self)._baseline = None

    def _read(self) -> dict:
        return {k: v.joules() for k, v in self.m.items()}

    def start(self):
        self.t0, self.e0 = time.perf_counter(), self._read()

    def stop(self) -> dict:
        wall = time.perf_counter() - self.t0
        e1 = self._read()
        out = {}
        for k in e1:
            g = e1[k] - self.e0[k]
            out[f"{k}_gross_J"] = g
            out[f"{k}_net_J"] = g - self.idle.get(k, 0.0) * wall
            out[f"{k}_idle_W"] = self.idle.get(k)
        return out


def _execute(p: E.Problem, pl: Plan, rates: dict, engines: dict, prefs: Preferences, seed: int,
             streams: dict, n: int, names: list[str]) -> list[E.Chunk]:
    """Run n trajectories on the engines `names`, pulling chunks from a shared pool. streams["next"]
    is the next unused xoroshiro stream of `seed` (lane_c, board); it is advanced in place."""
    lock = threading.Lock()
    state = dict(left=n, chunk_id=streams.get("chunk", 0), t0=streams.setdefault("t0", time.perf_counter()),
                 active=set(names), free_at={x: 0.0 for x in names})
    out, errors = [], []
    thr = cpu_threads(names, rates, prefs)
    rates = {**rates, **{r.engine: r for r in _shared([rates[x] for x in names], prefs)}}
    # Reserve the planned integral split regardless of worker start order.
    # A failed worker's residual work is retried by the survivor below.
    sharing = [rates[x] for x in names]
    quota = None
    if len(names) == 2 and any(r.round for r in sharing) and any(r.device == "cpu" for r in sharing):
        _, split = _schedule(sharing, n)
        quota = {x: round(split.get(x, 0)*n) for x in names}
    pending = set(names)
    started = threading.Event()

    def worker(name):
        eng, r = engines[name], rates[name]
        while True:
            with lock:
                if pending:
                    pending.discard(name)
                    if not pending:
                        started.set()
                if state["left"] <= 0:
                    return
                want = r.traj_per_s * chunk_s(r)
                if name == "dm_gpu":
                    most = _gpu_most(p)
                    want = max(want, E.DmGpu.full_occupancy)
                    want = min(want, state["left"] if state["left"] <= 1.25 * most else most)
                unit = eng.streams(p) if name in ("board", "board_b", "board_vx") else 1   # the board: whole slot rounds, lanes
                streams_unit, unit = unit, max(unit, r.wave)
                want = max(want, unit)
                now = time.perf_counter()
                act, left = state["active"], state["left"]
                # water-fill what is left over the engines still taking work: each starts its next chunk
                # when its current one ends (as predicted) plus its fixed cost; T is when all would end
                start = {x: max(state["free_at"][x] - now, 0.0) + rates[x].fixed_s for x in act}
                start[name] = r.fixed_s
                xs = sorted(act, key=start.get)
                gpu = any(rates[x].device == "gpu" for x in xs)
                for i in range(0 if gpu else len(xs)):
                    Rx = sum(rates[x].traj_per_s for x in xs[:i + 1])
                    T = (left + sum(rates[x].traj_per_s * start[x] for x in xs[:i + 1])) / Rx
                    if i + 1 == len(xs) or T <= start[xs[i + 1]]:
                        break
                if gpu:
                    T = _finish([rates[x] for x in xs], [start[x] for x in xs], left)
                    xs = [x for x in xs if _count(rates[x], T - start[x]) > 0]
                # as the plan did: an engine's first job lasts at least its smallest job, so it is not
                # dropped at the start of a plan that counted on it (later the tail rule decides)
                T = max([T] + [start[x] + _min_s(rates[x]) for x in (xs if gpu else xs[:i + 1]) if state["free_at"][x] == 0.0])
                # Avoid truncating a single engine's 127.999... share to 127
                # and assigning the last trajectory a different chunk seed.
                share = left if len(act) == 1 else _count(r, T - start[name]) if gpu else r.traj_per_s * (T - start[name])
                if gpu and share < 1:
                    act.discard(name)
                    return
                job_s = max(unit / r.traj_per_s, _min_s(r))        # the smallest job's run time
                if quota is None and share < want and "tail" not in ABLATE:
                    # tail: take this engine's share; the smallest job (the board's whole slot round, a GPU
                    # chunk's slowest trajectory) is worth taking only if it ends not much after T
                    if ((share < unit or share / r.traj_per_s < _min_s(r))
                            and not (r.fixed_s + job_s <= 1.25 * T or len(act) == 1)):
                        act.discard(name)
                        return
                    want = max(share, min(unit, left))
                    if gpu and left - want < 1:
                        want = left                  # rounding must not leave one trajectory for another job
                if r.wave:
                    want = math.ceil(want / unit) * unit          # a part of a round takes as long as a whole one
                k = int(max(1, min(want, state["left"])))
                if quota is not None:
                    k = min(quota[name], max(unit, int(r.traj_per_s*chunk_s(r))//unit*unit))
                    if not k:
                        return
                    quota[name] -= k
                state["left"] -= k
                state["free_at"][name] = now + r.fixed_s + _run_s(r, max(k, unit))
                first = None
                if eng.uses_streams:
                    first = streams["next"]
                    if name == "board_b":
                        streams["next"] += -(-k // streams_unit) * streams_unit
                    else:
                        streams["next"] += eng.streams(p) if name == "board" else k
                cid = state["chunk_id"]
                state["chunk_id"] += 1
                streams["chunk"] = state["chunk_id"]
            cseed = (seed * 1_000_003 + cid * 7919 + 1) % (1 << 62) if not eng.uses_streams else seed
            ts = time.perf_counter() - state["t0"]
            try:
                c = eng.run(p, k, cseed, first=first, threads=thr)
                c.info["t"] = (round(ts, 3), round(time.perf_counter() - state["t0"], 3))
                if eng.device == "cpu":
                    c.info["threads"], c.info["of_threads"] = thr, prefs.threads
            except Exception as ex:
                with lock:
                    state["left"] += k
                    errors.append(f"{name}: {ex}"[:500])
                return
            with lock:
                out.append(c)
                if c.n > k:                     # the board rounds up to whole lanes
                    state["left"] -= c.n - k
            # A fast worker can finish before a peer's thread even starts.
            # Let every peer request its first share before anyone refills.
            started.wait()

    ths = [threading.Thread(target=worker, args=(x,)) for x in names]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    if state["left"] > 0:
        survivors = [x for x in names if not any(e.startswith(x + ":") for e in errors)]
        if not survivors:
            raise RuntimeError("every engine failed: " + "; ".join(errors))
        if not errors:
            # the tail rule left a remainder no engine would take: the one that finishes it soonest does
            # (alone, so the rule no longer applies)
            survivors = [min(survivors, key=lambda x: rates[x].fixed_s + state["left"] / rates[x].traj_per_s)]
        out += _execute(p, pl, rates, engines, prefs, seed, streams, state["left"], survivors)
    for e in errors:
        print("engine error:", e)
    return out


def _bias_check(approx: list[Moments], exact: list[Moments], prefs: Preferences, name: str,
                times: tuple = ()) -> dict:
    """Compare independent ensembles with approximate simultaneous t intervals.

    Decisions follow the grid-major order of the result arrays. A sample with
    no observed variation cannot establish population equivalence. It can
    still contradict the other sample on a mean or variance.
    """
    approx, exact = regroup(approx), regroup(exact)
    if not approx or not exact:
        raise ValueError("the bias check requires both approximate and exact samples")
    A, X = Moments.merge_all(approx), Moments.merge_all(exact)
    size, G = X.mean.size, len(times) or 1
    if not size or size % G or A.mean.shape != X.mean.shape:
        raise ValueError("incompatible bias check outputs or grid")
    sa, sx = jackknife_se(approx, prefs.stats), jackknife_se(exact, prefs.stats)
    groups = min(len(approx), len(exact))
    thr = _check_threshold(size * len(prefs.stats) * prefs.check_stages, groups)
    norm = scale(X)
    # No relative scale exists at a constant reference. Use absolute units.
    for s in ("mean", "var"):
        norm[s] = np.where(X.var == 0, 1.0, norm[s])

    def sparse(parts, total):
        return (total.var > 0) & (np.mean([q.M2 > 0 for q in parts], axis=0) < 0.75)

    rare = sparse(approx, A) | sparse(exact, X)
    constant = (A.var == 0) | (X.var == 0)
    both = (A.var == 0) & (X.var == 0)
    tested = np.zeros(size, dtype=bool)
    worst, upper, sig, decisions = {}, {}, {}, {}
    per_time = {} if G > 1 else None
    failed, unresolved, verified = [], [], []
    for s in prefs.stats:
        gap = np.abs(A.stat(s) - X.stat(s)) / norm[s]
        radius = thr * np.hypot(sa[s], sx[s]) / norm[s]
        finite = np.isfinite(gap) & np.isfinite(radius)
        usable = finite & ~rare & (radius > 0) & (groups >= 4)
        if s in ("skew", "exkurt"):
            usable &= ~constant
        if s == "mean":
            # Unequal constants have zero jackknife error on both sides.
            usable |= finite & both & (gap > prefs.accuracy)
        tested |= usable
        bad = usable & (gap - radius > prefs.accuracy)
        good = usable & ~constant & (gap + radius <= prefs.accuracy)
        decisions[s] = np.where(bad, "fail", np.where(good, "pass", "unresolved")).tolist()
        if bad.any():
            failed.append(s)
        if (~(good | bad)).any():
            unresolved.append(s)
        if good.all():
            verified.append(s)
        worst[s] = float(gap[finite].max()) if finite.any() else None
        upper[s] = float((gap + radius).max()) if usable.all() else None
        sig[s] = float(np.max(gap[usable & (gap > radius)], initial=0))
        if per_time is not None:
            per_time[s] = [float(row.max()) if np.isfinite(row).all() else None for row in gap.reshape(G, -1)]

    status = "fail" if failed else "unresolved" if unresolved else "pass"
    det = {s: float((thr + CHECK_POWER_Z) * math.sqrt(SE_FACTOR[s] * (1 / X.n + 1 / A.n))) for s in prefs.stats}
    return dict(engine=name, exact_n=int(X.n), approx_n=int(A.n), tested_species=int(tested.sum()),
                untested_rare_species=int(rare.sum()), constant_outputs=int(constant.sum()),
                worst=worst, worst_upper=upper, worst_significant=sig, threshold_z=thr, failed=failed,
                limit=prefs.accuracy, detectable=det, verified=verified, unresolved=unresolved,
                status=status, decisions=decisions, times=list(times), worst_per_time=per_time,
                **{"pass": status == "pass"})


class Session:
    """Reuse one private model snapshot for serial runs with different seeds.

    Load a file once or copy an existing Model. Use update_rates for
    indexed .net rate changes. Recreate the session for topology changes. Plans still respond to current device and rate data.
    """

    def __init__(self, model, T: float, prefs: Preferences | None = None, *, times=None, allow_board=True):
        from .model import Model
        snapshot = Model.load(model) if isinstance(model, (str, Path)) else deepcopy(model)
        self._problem = E.Problem(snapshot, T, times=times)
        self._problem._session_cache = {}
        self._prefs = deepcopy(prefs or Preferences())
        self._allow = allow_board
        self._board = E.BoardB(allow_board)
        self._lock = threading.Lock()
        self._closed = False

    def update_rates(self, changes):
        """Apply {zero-based reaction index: stochastic constant} to a plain .net session.

        Keep the compiled W7 ordering for common-seed comparisons. Each run
        restarts at the original populations. Other backends replan as usual.
        """
        from .model import Model
        from . import images
        with self._lock:
            if self._closed:
                raise RuntimeError("Session is closed")
            p = self._problem
            if not isinstance(p.model, Model) or not hasattr(p.model, "_snapshot") or not p.plain:
                raise ValueError("rate updates require a plain .net session")
            if not changes:
                return
            reactions = p.network.reactions.copy()
            edited = {}
            for index, value in changes.items():
                if type(index) is not int or not 0 <= index < len(reactions):
                    raise ValueError("invalid reaction index")
                c = float(value)
                if not math.isfinite(c) or c < 0:
                    raise ValueError("rates must be finite and nonnegative")
                r = reactions[index]
                k = c / math.prod(math.factorial(v) for v in r.reactants.values())
                reactions[index] = edited[index] = replace(r, c=c, k_bng=k, rate_expr=repr(k))
            network = replace(p.network, reactions=reactions)
            problem = E.Problem(Model(network, p.model.path, _snapshot=network), p.T, times=p.times)
            problem._session_cache = {}
            board = E.BoardB(self._allow)
            base = self._board.program
            if self._board.problem is p and base and base.variant in (images.W7_DDR_QUAD, *images.BURST_IMAGES):
                problem._execution_metadata = {}
                profile = problem.ddr_profile if base.variant in images.SPARSE_IMAGES else None
                board.program = base.reprice(edited, profile=profile)
                board.problem, board.variant, board.lane = problem, base.variant, board.program.lane
                # Hash the full base model once. Preserve *unquantized* edits
                # in the planner key, even if their FPGA words happen to match.
                previous = p._session_cache
                original = previous.get("sweep_base", p.network)
                base_key = previous.get("sweep_key") or previous.get("key") or _key(p)
                rates = previous.get("sweep_rates", {}).copy()
                for i, r in edited.items():
                    if r.c == original.reactions[i].c:
                        rates.pop(i, None)
                    else:
                        rates[i] = r.c.hex()
                key = base_key
                if rates:
                    content = json.dumps([base_key, sorted(rates.items())]).encode()
                    key = "sweep-" + hashlib.sha256(content).hexdigest()[:24]
                problem._session_cache.update(key=key, sweep_base=original,
                                              sweep_key=base_key, sweep_rates=rates)
                if "sweep_hint" in previous:
                    problem._session_cache["sweep_hint"] = previous["sweep_hint"]
                problem._execution_metadata.update({k: v for k,v in getattr(p, "_execution_metadata", {}).items()
                                                    if k in ("plain", "features", "max_order", "lane_size")})
            for key in ("cuda_mfk", "v19_devices"):
                worker = p._session_cache.pop(key, None)
                if worker is not None:
                    worker.close()
            self._problem, self._board = problem, board

    def close(self):
        """Release any resident CUDA worker and board link after the last run."""
        with self._lock:
            self._closed = True
            hybrid = self._problem._session_cache.pop("cuda_mfk", None)
            if hybrid is not None:
                hybrid.close()
            devices = self._problem._session_cache.pop("v19_devices", None)
            if devices is not None:
                devices.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    async def run_async(self, seed=1, *, verbose=False, plan_only=False, force=None):
        """Submit a serial run without blocking an asyncio event loop."""
        import asyncio
        return await asyncio.to_thread(self.run, seed, verbose=verbose, plan_only=plan_only, force=force)

    def run(self, seed=1, *, verbose=False, plan_only=False, force=None):
        with self._lock:
            if self._closed:
                raise RuntimeError("Session is closed")
            result = _run(self._problem, self._prefs, seed, plan_only, self._allow, verbose, force, self._board)
            if not plan_only and result.n and result.chunks and all("w7" in c for c in result.chunks):
                self._problem._session_cache["sweep_hint"] = sum(c["work"] for c in result.chunks)/result.n
            return result


def run(model, T: float, prefs: Preferences | None = None, lattice: E.Lattice | None = None, seed: int = 1,
        plan_only: bool = False, allow_board: bool = True, verbose: bool = True, force: str | None = None,
        times=None) -> Result:
    """force: run the plan with this label (as Plan.label() prints it) instead of the best one, e.g.
    to measure what the planner turned down. times: the output grid (ending at T; default (T,))."""
    return _run(E.Problem(model, T, lattice, times), prefs or Preferences(), seed,
                plan_only, allow_board, verbose, force)


def _run(p, prefs, seed, plan_only, allow_board, verbose, force, board=None):
    with ExitStack() as resources:
        return _run_scoped(p, prefs, seed, plan_only, allow_board, verbose, force, board, resources)


def _run_scoped(p, prefs, seed, plan_only, allow_board, verbose, force, board, resources):
    T = p.times[-1]
    if prefs.stopping or prefs.mfk_ssa:
        if not isinstance(seed, (int, np.integer)) or not 0 <= seed < 2**32:
            raise ValueError("use an unsigned 32-bit seed for stopping or MFK–SSA")
        seed = int(seed)
        if prefs.threads < 1:
            raise ValueError("threads must be positive")
        if prefs.mfk_ssa and prefs.n is not None and (type(prefs.n) is not int or not 2 <= prefs.n < 2**31):
            raise ValueError("MFK–SSA requires n in [2, 2**31)")
    if not hasattr(p, "_execution_metadata"):
        p._execution_metadata = {}
    engines = {c.name: c(allow_board) if c in (E.Board, E.BoardB, E.BoardVx) else c() for c in E.ALL}
    if prefs.board_image not in ("auto", "loaded", "direct", "array", "ddr") or (
            type(prefs.board_runs) is not int or prefs.board_runs < 1):
        raise ValueError("invalid v19 board image policy or reuse count")
    if prefs.mfk_device not in ("cpu", "gpu", "gpu-auto") or (prefs.mfk_device != "cpu" and not prefs.mfk_ssa):
        raise ValueError("mfk_device must be cpu, gpu or gpu-auto and GPU modes require mfk_ssa=True")
    original = prefs
    auto = None
    if prefs.mfk_device == "gpu-auto":
        from .gpu_policy import choose
        worker = getattr(p, "_session_cache", {}).get("cuda_mfk")
        prefs, auto = choose(p, prefs, len(_outputs(p, prefs)[0])*len(p.times), bool(worker and worker.ready))
    fixed_cuda = auto is not None and not prefs.mfk_ssa
    if prefs.mfk_ssa and prefs.mfk_device == "gpu":
        from .cuda_mfk import CudaMfk
        cache = getattr(p, "_session_cache", None)
        if cache is None:
            engines["mfk_ssa"] = resources.enter_context(CudaMfk())
        else:
            if "cuda_mfk" not in cache:
                cache["cuda_mfk"] = CudaMfk()
            engines["mfk_ssa"] = cache["cuda_mfk"]
    if board is not None and board.name in engines:
        board.reuse = prefs.board_runs
        engines[board.name] = board
    if force == "ir_ref" and "rate_rule" in p.features:
        engines.pop("ode_cpu", None)
        engines.pop("ode_gpu", None)
    say = print if verbose else (lambda *a, **k: None)
    t_an = time.perf_counter()
    prof, rates, pilot = analyze(p, prefs, list(engines.values()), fixed_cuda)
    if auto:
        prof["gpu_policy"] = auto
    outputs, idx = _outputs(p, prefs)
    n = _n_for(prefs, prof)
    jobs = None
    if prefs.stopping or prefs.mfk_ssa or fixed_cuda:
        from .v19 import Devices, ExactJobs
        if not 2 <= n < 2**31:
            raise ValueError("v19 requires a trajectory count in [2, 2**31)")
        if hasattr(p, "_session_cache"):
            if "v19_devices" not in p._session_cache:
                p._session_cache["v19_devices"] = Devices()
            devices = p._session_cache["v19_devices"]
        else:
            devices = Devices()
            resources.callback(devices.close)
        check = _n_check(prefs, n, len(outputs) * len(p.times)) if prefs.mfk_ssa else 0
        targets = [n] if fixed_cuda else (_check_targets(check, prefs.check_stages)
                                          if check else prof["stopping"]["targets"])
        jobs = ExactJobs(devices, engines, p, prefs, prof, _learned(prof["key"]), allow_board, n, targets)
        book = Pr.Book(p, prof, prefs, n, seed, engines, rates, LOG)
        plans = _exact_plans(jobs, prof, rates, prefs, n, check, book if prefs.deadline_p else None)
    else:
        book = Pr.Book(p, prof, prefs, n, seed, engines, rates, LOG)
        plans = plan(prof, rates, prefs, n, book if prefs.deadline_p else None)
    prof["analysis_s"] = time.perf_counter() - t_an
    say(f"analysis {prof['analysis_s']:.1f} s: {p.M} reactions, {p.N} species, features "
        + ",".join(prof["features"]) + (f", {len(p.times)} grid times" if len(p.times) > 1 else "") + "; eligible "
        + ", ".join(prof["eligible"]) + "; excluded " + "; ".join(f"{k} ({v})" for k, v in prof["excluded"].items()))
    for r in rates.values():
        say(f"  {r.engine:12s} {r.traj_per_s:12.4g} traj/s  fixed {r.fixed_s:5.2f} s  ({r.source})")
    if not plans:
        for x in prof.get("windowed", ()):
            if x in rates:
                prof["excluded"][x] = ("the effect of averaging the volume over time windows was not pinned down within the accuracy "
                                       "limit, and no exact engine is allowed to check it")
        raise RuntimeError("no engine can run this problem: " + json.dumps(prof["excluded"]))
    best = plans[0]
    if force is not None:
        pick = [q for q in plans if q.label() == force]
        if not pick:
            raise ValueError(f"no plan labelled {force!r}; plans: " + "; ".join(q.label() for q in plans))
        plans = pick + [q for q in plans if q is not pick[0]]
        best = plans[0]
    description = f"sequential plan with cap {n}" if prefs.stopping else f"plan for n = {n}"
    say(f"{description}: {best.label()} -> {best.time_s:.3g} s, {best.energy_j:.3g} J"
        + ("" if best.feasible else f" (no plan meets the limits: {best.why})"))
    if best.promise and best.feasible:
        say(f"promise: {best.promise.describe()}")
    for q in plans[1:6]:
        say(f"   alt: {q.label():45s} {q.time_s:9.1f} s {q.energy_j:9.0f} J  score {q.score:.3f}")
    if plan_only:
        if prof.get("board_images"):
            candidate = prof["board_images"][0]
            say(f"10G candidate {candidate['image']} ({candidate['lanes']} lanes, "
                f"estimated load {candidate['load_s']:.1f} s)")
        if auto:
            say(f"GPU policy chose {auto['choice']} ({auto['reason']})")
        return Result(p.name, T, asdict(original), best, plans[1:], outputs, {}, {}, 0, [], 0.0, {}, None, prof,
                      times=list(p.times))
    timed = book.signature(best)[0]
    t_set = time.perf_counter()
    selected_engines = set(best.engines) | ({best.check} if best.check else set())
    for x in selected_engines:
        if jobs and x in jobs.names:
            jobs.prepare(x)
        else:
            engines[x].prepare(p, prefs.threads)
    prof["setup_s"] = time.perf_counter() - t_set
    t_meter = time.perf_counter()
    meter = _Meter() if prefs.metering == "cached" else _Meter(policy=prefs.metering)
    prof.update(meter_s=time.perf_counter()-t_meter, baseline=getattr(meter, "source", "unavailable"),
                baseline_age_s=getattr(meter, "age_s", None))
    supply = None
    if prefs.board_meter and any(engines[x].device == "board" for x in selected_engines):
        opened = time.perf_counter()
        supply = resources.enter_context(gpp.GPP3323(prefs.board_meter))
        prof["board_meter_setup_s"] = time.perf_counter()-opened
    meter.start()
    t0 = time.perf_counter()
    supply_start = t0
    streams = dict(next=0, chunk=0)

    def dispatch(count, names):
        if jobs and names[0] in jobs.names:
            result = [jobs.batch(names[0], count, seed)]
        else:
            result = _execute(p, best, rates, engines, prefs, seed, streams, count, names)
        if idx is not None:
            for c in result:
                c.parts = [q.select(idx) for q in c.parts]
        return result

    if prefs.stopping:
        design = prof["stopping"]
        chunks, total = [], Moments.empty(design["cells"])
        for target in design["targets"]:
            chunk, = dispatch(target - int(total.n), best.engines)
            chunks.append(chunk)
            total = total.merge(chunk.mom)
            if prefs.stopping.observe(design, total):
                break
    else:
        chunks = dispatch(n, best.engines)
    if prefs.mfk_ssa:
        prof["mfk_ssa"] = [dict(c.info, n=c.n, seed=c.seed, first=c.first, wall_s=c.wall_s) for c in chunks]
    discarded = []
    bc, notes = None, []
    if "rate_rule" in p.features:
        notes.append("Rate rules use numerical integration. Solver tolerances control local ODE error. "
                     "There is no independent check of statistical bias for this model.")
    exact_names = set(EXACT).difference(prof.get("windowed", ()))
    if best.approx and any(c.engine == best.approx for c in chunks):
        ap = [q for c in chunks if c.engine == best.approx for q in c.parts]
        ex = [q for c in chunks if c.engine in exact_names for q in c.parts]
        # Dispatcher shares may differ from the plan, especially in the tail.
        needed = _n_check(prefs, n, len(outputs) * len(p.times), approx_n=sum(q.n for q in ap))
        budget = max(needed, best.n_check)
        in_plan = int(sum(q.n for q in ex))
        checks, looks = [], []
        added_wall = 0.0
        for target in _check_targets(budget, prefs.check_stages):
            short = target - int(sum(q.n for q in ex))
            if short > 0:
                ck = best.check or max((x for x in exact_names if x in rates), key=lambda x: rates[x].traj_per_s)
                start = time.perf_counter()
                if ck not in best.engines and not best.check and not checks:
                    engines[ck].prepare(p, prefs.threads)
                chk = dispatch(short, [ck])
                added_wall += time.perf_counter() - start
                ex += [q for c in chk for q in c.parts]
                for c in chk:
                    c.info["role"] = "bias check"
                checks += chk
            bc = _bias_check(ap, ex, prefs, best.approx, p.times)
            looks.append(dict(exact_n=bc["exact_n"], status=bc["status"], threshold_z=bc["threshold_z"]))
            if bc["status"] != "unresolved" or bc["exact_n"] >= budget:
                break
        bc.update(budget=budget, in_plan_exact_n=in_plan, added_exact_n=bc["exact_n"] - in_plan,
                  added_wall_s=added_wall, looks=looks, alpha_per_look=0.01 / prefs.check_stages,
                  check_chunks=[dict(engine=c.engine, n=c.n, seed=c.seed, first=c.first, work=c.work,
                                     wall_s=c.wall_s, **({"details": c.info} if jobs else {})) for c in checks])
        if prefs.check_power is not None:
            bc["target_power"] = prefs.check_power
            if budget == n:
                notes.append("Reference budget reached the ensemble size. The requested check power may be unattainable.")
        # Do not mix a data-dependent number of validation samples into production moments.
        if prefs.check_stages == 1 and not prefs.mfk_ssa:
            chunks += checks
        else:
            discarded = checks
        if not bc["pass"]:
            kept = [c for c in chunks + discarded if c.engine in exact_names]
            left = n - sum(c.n for c in kept)
            if jobs:
                # Keep a homogeneous ensemble. A switch requires all n fresh
                # paths, while the reference backend only needs a top-up.
                sizes = {x: ([left] if left else []) if x == best.check else [n] for x in jobs.names}
                choices = jobs.rank(sizes, extra_s=best.time_s, extra_j=best.energy_j)
                engine, cost = choices[0]["engine"], choices[0]["time_s"]
                bc.update(fallback_costs=choices, fallback_engine=engine)
            else:
                cost, engine = min((_schedule([r], left)[0] if left > 0 else 0.0, x)
                                   for x, r in rates.items() if x in exact_names)
            bc["fallback_used"] = prefs.fallback_exact and cost <= prefs.fallback_max * best.time_s
            if bc["fallback_used"]:
                discarded = [c for c in chunks if c.engine == best.approx]
                if jobs and engine != best.check:
                    discarded.extend(kept)
                    kept, left = [], n
                if left > 0:
                    if jobs:
                        if prefs.board_meter and engines[engine].device == "board" and not supply:
                            supply = resources.enter_context(gpp.GPP3323(prefs.board_meter))
                            supply_start = time.perf_counter()
                        jobs.prepare(engine)
                    else:
                        engines[engine].prepare(p, prefs.threads)
                    kept += dispatch(left, [engine])
                chunks = kept
                notes.append("The returned ensemble uses only exact trajectories after the bias check.")
            else:
                reason = f"estimated fallback {cost:.1f} s exceeds budget" if prefs.fallback_exact else "fallback disabled"
                notes.append(f"Approximate results retained without validation ({reason}).")
    end = time.perf_counter()
    wall = end - t0
    energy = meter.stop()
    # Charge discarded work to the run, but never merge it into fallback statistics.
    executed = chunks + discarded
    board_chunks = [c for c in executed if engines[c.engine].device == "board"]
    if board_chunks and supply:
        # Voxel work includes diffusion draws. Count accepted reactions only.
        events = sum(int(c.info.get("events", c.work)) for c in board_chunks)
        energy.update(supply.measure(supply_start, end, events))
        if energy["board_coarse"]:
            notes.append("Short or sparsely sampled board energy window. Use a longer ensemble for nJ/event.")
    elif board_chunks:
        energy["board_predicted_J"] = sum(board_power(engines[c.engine], p)[0] * c.wall_s for c in board_chunks)
        if prefs.energy_basis == "gross":
            energy["board_predicted_J"] += max(board_power(engines[c.engine], p)[1] for c in board_chunks) * wall
    resources.close()
    parts = regroup([q for c in chunks for q in c.parts])
    allm = Moments.merge_all(parts)
    se = jackknife_se(parts, prefs.stats)
    st = {s: allm.stat(s) for s in prefs.stats}
    prec = prefs.precision or (prefs.accuracy / 2 if prefs.accuracy > 0 else None)
    if prec:
        sc, live = scale(allm), allm.var > 0
        met = {s: float(np.mean((se[s] / sc[s])[live] <= prec)) if live.any() else 1.0 for s in prefs.stats}
        prof["precision_met"] = met
        short = [f"{s} {100 * (1 - v):.0f}%" for s, v in met.items() if v < 1]
        if short:
            notes.append(f"precision {prec:g} not reached for some species (share short: " + ", ".join(short)
                         + "); usually rare species, whose higher moments need far more trajectories")
    flags = {}
    for c in chunks:
        for k, v in c.info.get("flags", {}).items():
            flags[k] = flags.get(k, 0) + v
    if any(flags.values()):
        notes.append("lane flags: " + json.dumps(flags))
    cl = [dict(engine=c.engine, n=c.n, seed=c.seed, first=c.first, wall_s=round(c.wall_s, 3), work=c.work,
               **({"cuda": c.info.copy()} if jobs and c.engine == "dm_gpu" else {}),
               **({"role": c.info["role"]} if "role" in c.info else {}), **({"t": c.info["t"]} if "t" in c.info else {}),
               **({"drain_s": round(c.info["drain_s"], 3)} if "drain_s" in c.info else {}),
               **({"direct": c.info.copy()} if jobs and c.engine == "board" else {}),
               **({"w7": c.info.copy()} if c.engine == "board_b" else {})) for c in chunks]
    timing = book.record(timed, best, executed, wall)
    single = executed[0].info.get("drain_s") if len(executed) == 1 else None
    kept = book.outcome(best.promise, wall, single)
    if timing and kept:
        timing["promise"] = kept
    if kept and kept["kept"] is False:
        notes.append("The job took longer than promised. It was not cut short: unfinished trajectories tend to be "
                     "those with the most events, and leaving them out would bias the result.")
    if not best.approx and any(c.engine in prof.get("windowed", ()) for c in chunks):
        we = prof["window_error"]
        notes.append("The lanes average the changing volume over short time windows. Effect on these results, measured on "
                     f"{we['n']:,} trajectories: below " + ", ".join(f"{v:.2g} ({s})" for s, v in we["upper"].items())
                     + f"; limit {we['limit']:g}, in the units of the accuracy check.")
    if E.rate_tables(p):
        notes.append(LAW_NOTE)
    prov = _provenance(p, chunks, engines)
    positions = range(len(outputs)) if idx is None else idx[:len(outputs)]
    prov.update(seed=int(seed), time_unit="model time",
                units=["count" if i < p.N else "unspecified" for i in positions])
    res = Result(p.name, T, asdict(original), best, plans[1:], outputs, st, se, int(allm.n), cl, wall, energy, bc, prof,
                 notes, list(p.times), prov, kept)
    _log(prof, executed, bc, best, wall, energy, res.n if prefs.stopping else n, prov, timing)
    return res


def _provenance(p: E.Problem, chunks: list, engines: dict) -> dict:
    """Which engine ran which share of the ensemble, with which method, on which model features."""
    out = dict(features=sorted(p.features), grid=list(p.times), unsupported=[f"{u.what}: {u.why}" for u in
                                                                            (p.ir.unsupported if "unsupported" in p.features else [])],
               engines={})
    total = sum(c.n for c in chunks) or 1
    windowed = _windowed_lanes(p)
    for c in chunks:
        e = engines[c.engine]
        d = out["engines"].setdefault(c.engine, dict(method=e.method, exact=e.exact and c.engine not in windowed,
                                                     windowed_rates=c.engine in windowed, device=e.device,
                                                     trajectories=0, roles=[],
                                                     features=sorted(p.features & set(e.supports))))
        if c.engine == "ir_ref" and "rate_rule" in p.features:
            from .ir_engine import ODE_ATOL, ODE_RTOL
            d.update(method=E.IrRef.ode_method, exact=False, rtol=ODE_RTOL, atol=ODE_ATOL)
        elif c.engine in ("ode_cpu", "ode_gpu"):
            d.update(rtol=c.info["ode_rtol"], atol=c.info["ode_atol"])
            if c.engine == "ode_gpu":
                d["gpu"] = c.info["gpu"]
        d["trajectories"] += c.n
        role = c.info.get("role", "ensemble")
        if role not in d["roles"]:
            d["roles"].append(role)
    for d in out["engines"].values():
        d["share"] = d["trajectories"] / total
    return out


def _host_share(cs) -> float:
    """The PC's share of the time of W7 array chunks: everything but the lanes' own run."""
    wall = sum(c.wall_s for c in cs)
    return min(1.0, max(0.0, 1.0 - sum(c.info.get("run_s", 0.0) for c in cs) / wall)) if wall > 0 else 0.0


def _log(prof, chunks, bc, best, wall, energy, n, prov=None, timing=None):
    devices = {c.name: c.device for c in E.ALL}
    for chunk in chunks:
        if chunk.engine == "mfk_ssa":
            devices[chunk.engine] = chunk.info.get("device", "cpu")
    rates = {}
    for name in {c.engine for c in chunks}:
        cs = [c for c in chunks if c.engine == name]
        extra = {}
        if name == "dm_gpu" and "exact_costs" not in prof:
            small = [c for c in cs if c.n < E.DmGpu.full_occupancy]
            if small:
                extra["min_s"] = max(0.0, max(c.wall_s - E.DmGpu.fixed_s for c in small))
            cs = [c for c in cs if c.n >= E.DmGpu.full_occupancy]
            if not cs:
                rates[name] = extra
                continue
        tot_n, tot_w = sum(c.n for c in cs), sum(c.wall_s for c in cs)
        fx = next(c for c in E.ALL if c.name == name).fixed_s
        if "exact_costs" in prof and name == "dm_gpu":
            extra.update(exact_ir=True, persistent=cs[0].info["persistent"])
            fx = 0. if extra["persistent"] else .125
        if "exact_costs" in prof and name == "rssa_cpu":
            fx = .012
        if "exact_costs" in prof and "threads" in cs[0].info:
            extra["threads"] = cs[0].info["threads"]
        busy = max(tot_w - fx * len(cs), 0.2 * tot_w)
        if name == "board" and "exact_costs" in prof:
            busy = tot_w
            extra.update(path="10G", fresh_streams=True, image_id=cs[0].info["image_id"])
        elif name == "board":
            # the lanes' own time: the ARM's drain on the 10G path; on the JTAG path the wall time less
            # the per-call overheads (and the image load, when the chunk did it)
            ten = all(c.info.get("path") == "10G" for c in cs)
            if ten:
                tot_n = sum(c.n + c.info["streams"] for c in cs)
            busy = sum(c.info["drain_s"] if ten else
                       max(c.wall_s - E.Board.fixed_s - (E.Board.program_s if c.info.get("programmed") else 0.0),
                           0.2 * c.wall_s) for c in cs)
            extra["path"] = "10G" if ten else "jtag"
        elif name == "board_b":
            extra["image_id"] = cs[0].info["image_id"]
            if any(devices.get(c.engine) == "cpu" for c in chunks):
                extra["concurrent_cpu"] = True
            extra["width"] = max(max(c.info["active_lanes"]) for c in cs)
            if cs[0].info.get("selector") != "DDR":
                extra["host"] = _host_share(cs)
                tot_n = sum(len(c.info["active_lanes"]) for c in cs) * 64 * extra["width"]     # whole rounds
            if "service_s" in cs[0].info:
                extra["service_s"] = sum(c.info["service_s"] for c in cs)
        ev = sum(c.work for c in cs) / sum(c.n for c in cs) if name in ("lane_c", "rssa_cpu", "ode_cpu", "ode_gpu", "dm_gpu", "board", "board_b", "ir_ref") \
            else None
        tps = tot_n / busy
        if name != "board" and "host" not in extra and len({c.n for c in cs}) > 1:
            # chunks of different sizes: fit wall = fixed + n / rate (kept only if both are sane)
            A = np.array([[1.0, c.n] for c in cs])
            (f, s), *_ = np.linalg.lstsq(A, np.array([c.wall_s for c in cs]), rcond=None)
            # (a fitted per-call cost far above the engine's own came from tail chunks: RSSA 0.75 s)
            if 0.0 <= f <= max(2 * fx, fx + 0.2) and s > 0 and 0.5 < (1 / s) / tps < 2.0:
                extra["fixed_s"], tps = float(f), float(1 / s)
        if all("threads" in c.info for c in cs):
            # a CPU engine that gave cores to other devices: its rate on all the threads
            f_thr = sum(c.n * c.info["of_threads"] / c.info["threads"] for c in cs) / sum(c.n for c in cs)
            if f_thr > 1.0:
                # scaled linearly to all threads: an overestimate on this CPU (8 P + 12 E cores: RSSA on
                # multistate 11.3k/s scaled from 15 threads, 7.5k/s measured on 20), so it is marked and
                # never replaces a rate measured on all threads
                tps *= f_thr
                extra["scaled_threads"] = True
        dev = devices[name]
        ran = {c.engine for c in chunks}
        on_dev = [x for x in ran if devices[x] == dev]
        net_j = energy.get(f"{dev}_net_J")
        if (on_dev == [name] and dev in ("cpu", "gpu") and net_j and 0 < net_j < math.inf
                and tot_w >= MIN_POWER_WALL_S):
            # the device's measured energy over the engine's busy time: its marginal power on this model.
            # Learned whenever the engine is the only one on its device (E11: the hybrid never ran alone,
            # so the plan priced it at the 60 W default and predicted half its energy). With other
            # devices running, the CPU figure includes their host processes: marked, and a figure from
            # a run on the device alone wins over it
            extra["busy_W"] = float(net_j) / max(tot_w, 1e-9)
            if len(ran) > 1:
                extra["power_shared"] = True
        rates[name] = dict(traj_per_s=tps, trajectories=tot_n, wall_s=tot_w, chunks=len(cs),
                           events_per_traj=ev, **extra)
    rec = dict(time=time.strftime("%Y-%m-%dT%H:%M:%S"), key=prof["key"], model=prof["name"], n=n, plan=best.label(),
               baseline=prof.get("baseline"), baseline_age_s=prof.get("baseline_age_s"),
               predicted_s=best.time_s, predicted_J=best.energy_j, wall_s=wall, energy=energy, rates=rates,
               bias_check=bc, features=prof.get("features"), grid=prof.get("grid", 1),
               provenance={k: dict(share=v["share"], features=v["features"]) for k, v in (prov or {}).get("engines", {}).items()})
    if "stopping" in prof:
        rec.update(stopping={k: prof["stopping"][k] for k in
                   ("cap", "status", "confidence", "max_error", "looks")})
    if timing:
        rec["timing"] = timing             # the run's times and what identifies the job (promise.Book)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    with LOG.open("a") as f:
        f.write(json.dumps(rec, default=float) + "\n")
