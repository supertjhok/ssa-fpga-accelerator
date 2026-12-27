"""The engines the supervisor farms work out to. Each runs a chunk of trajectories of one problem
and returns merge-ready moments (ssafpga/moments.py).

| name        | device | method                                   | exact |
|-------------|--------|------------------------------------------|-------|
| lane_c      | cpu    | direct method, the bit-exact lane C copy | yes   |
| rssa_cpu    | cpu    | RSSA (study/hybrid.c with theta 0)       | yes   |
| hybrid_cpu  | cpu    | HRSSA-style hybrid, CLE fast part        | no    |
| tauleap_cpu | cpu    | Cao-Gillespie-Petzold tau-leaping        | no    |
| split_cpu   | cpu    | operator-split RDME (lattices only)      | no    |
| dm_gpu      | gpu    | direct method, CUDA (stage 0)            | yes*  |
| split_gpu   | gpu    | operator-split RDME, CUDA (IR lattices)  | no    |
| tauleap_gpu | gpu    | tau-leaping, CUDA (model IR)             | no    |
| board       | board  | Design A lanes on the ZC706              | yes   |
| board_b     | board  | Design B shared-bound RSSA over 10G       | yes   |
| board_vx    | board  | operator-split RDME, voxel-slot lanes    | no    |
| ir_ref      | cpu    | direct method + exact thinning, model IR | yes   |

* propensities rounded once, to 64-bit integers (the smallest rate constant within 2^-13, usually 2^-21 or
  better), and summed exactly. Float sums, used before 2026-12-24, lost small propensities in large networks:
  on EGFR (3,749 reactions, T = 10) some means were wrong by up to 10 times.

Capabilities (work_plan.md W2): every engine declares the model features it runs (`supports`,
the names of compiler/ir.py ModelIR.features) and whether it records an output grid (`grid`).
`capable()` compares them with the problem before `eligible()` looks at anything else, so a model
one engine cannot run is routed to the others, with the reason, instead of failing. ir_ref
(ssafpga/ir_engine.py) covers growth, division, rational and general laws and events; it is slow,
the reference the faster engines are checked against, and the engine of last resort.

Streams: lane_c and board draw from the xoroshiro128** streams of one seed, in disjoint ranges
handed out by the supervisor (`first`); the other engines get one derived seed per chunk.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, field
from functools import wraps
from pathlib import Path

import numpy as np

from . import config, images
from .moments import Moments

STUDY = config.ROOT / "study"
if str(STUDY) not in sys.path:
    sys.path.insert(0, str(STUDY))
STAGE0 = config.ROOT / "stage0"
if str(STAGE0) not in sys.path:
    sys.path.insert(0, str(STAGE0))

GPU_EXE = config.ROOT / "stage0" / "cuda" / "ssa_dm_fx.exe"      # plain networks: exact integer sums
GPU_DOUBLE_EXE = config.ROOT / "stage0" / "cuda" / "ssa_dm.exe"  # rates too far apart for 64-bit integers
GPU_IR_EXE = config.ROOT / "stage0" / "cuda" / "ssa_ir.exe"      # the model IR v2 (W4)
GPU_ODE_EXE = config.ROOT / "stage0" / "cuda" / "ssa_ode.exe"
BOARD_IMAGES = {(16, 16): 9, (24, 16): 7, (32, 16): 5}         # lane size -> lanes in the image (W5: 16 x 16 went 10 -> 9)


TABLE_IMAGE = ("img_8x16x16_rt6_net", 0x55A40810, 8, (16, 16))       # lanes with rate tables (docs/rational_lane.md)
SUM_IMAGE = ("img_7x16x16_ws6_net", 0x55A50710, 7, (16, 16))         # tables of weighted sums of two counts


def rate_tables(p) -> int:
    """Rate tables per lane that p's nonlinear laws need the lane to have (0: mass action only)."""
    from .lane_w5 import TABLE_LAWS, TABLES
    return TABLES if p.ir is not None and TABLE_LAWS & p.features else 0


def window_eps(p, usual: float) -> float:
    """Relative volume change per time window: the lane's usual one, or what window_error.measure chose for p."""
    return getattr(p, "window_eps", None) or usual


def windows_refused(p) -> str | None:
    """Why the lane compiler refuses p once every time window is worked out (too many of them, or a law that its table does
    not follow in one of them); compiled once per problem."""
    known = p.__dict__.setdefault("_windows_refused", {})
    if "why" not in known:
        from .lane_w5 import Refused, compile_tl
        try:
            compile_tl(p.ir, p.T, p.times, eps=LaneC.eps, tables=rate_tables(p))
            known["why"] = None
        except Refused as e:
            known["why"] = str(e)
    return known["why"]


def ring_log2(lanes: int, rec_words: int, tl) -> int:
    """Size of the record ring (2^k bytes) of a timeline job. The ARM frees the ring only after a batch of records, and in a
    batch it waits for a lane to take each answer to a pause. A lane that finds the ring full cannot take it: both would wait
    for ever. So the ring must hold all that the slots can add in one batch: each has at most one pause in it, so what it wrote
    up to that pause and up to the next one, at most every grid time, T and the pause itself, twice."""
    if not any(tl.pause) and tl.trigger is None:
        return 20
    return max(20, (2 * 64 * lanes * (tl.GN + 2) * ((rec_words + 1) // 2) * 8 - 1).bit_length())


def one_stop(p) -> bool:
    """A model with rate tables whose slots stop only at T, as in plain refill mode: one output time, fixed
    volumes, no events, forcing or observables."""
    return bool(rate_tables(p)) and len(p.times) == 1 and not p.ir.events and not p.ir.observables and \
        "time_dependent" not in p.features and not any(c.varies for c in p.ir.compartments)


def table_image(p) -> tuple:
    """The image for p's nonlinear laws: tables of one count if they do, else tables of weighted sums."""
    from .lane_w5 import refuse
    return TABLE_IMAGE if refuse(p.ir, p.times, TABLE_IMAGE[3], rate_tables(p), sums=False) is None else SUM_IMAGE


BATCHES = 32                   # jackknife groups per chunk (SSA_MOMENT_BATCHES): >= 20 keeps the
                               # standard errors of the 3rd and 4th moments trustworthy from one chunk


def _env(**extra) -> dict:
    return dict(config.tool_env(), SSA_MOMENTS="1", SSA_MOMENT_BATCHES=str(BATCHES), **extra)


def _parts(d: dict) -> list[Moments]:
    """The chunk's batches (non-empty ones), or the whole chunk as one part."""
    if "mom_b" in d:
        parts = [Moments.from_json(b) for b in d["mom_b"]]
        parts = [q for q in parts if q.n > 0]
        if parts:
            return parts
    return [Moments.from_json(d["mom"])]


def _last_json(text: str) -> dict:
    for line in reversed(text.strip().splitlines()):
        line = line.strip()
        if line.startswith("{"):
            return json.loads(line)
    raise RuntimeError("no JSON in the engine's output:\n" + text[-2000:])


def _tmp(text: str, suffix: str = ".txt") -> str:
    fd, path = tempfile.mkstemp(suffix=suffix, prefix="ssa_sup_")
    with os.fdopen(fd, "w") as f:
        f.write(text)
    return path


@dataclass
class Lattice:
    """A spatial problem: a base network on a lattice of voxels (study/spatial.py conventions)."""
    base: object                         # bngnet.Network
    shape: tuple[int, ...]
    hop: dict[str, float]                # per-link hop rate per species (D / h^2)
    init: object = "uniform"
    where: dict | None = None


def _execution_property(fn):
    # Direct engine users may edit the IR between probes. Only memoize
    # within a supervisor call or an isolated Session snapshot.
    @property
    @wraps(fn)
    def get(self):
        memo = getattr(self, "_execution_metadata", None)
        if memo is None:
            return fn(self)
        if fn.__name__ not in memo:
            memo[fn.__name__] = fn(self)
        return memo[fn.__name__]
    return get


@dataclass
class Problem:
    """What to simulate. model: an ssafpga Model, or anything with .network/.name/.species (a
    study/spatial.Spatial for lattices, then `lattice` is set too). times: the output grid (sorted,
    ending at T; default (T,)): moments are reported at every grid time."""
    model: object
    T: float
    lattice: Lattice | None = None
    times: tuple | None = None

    def __post_init__(self):
        g = tuple(sorted(float(t) for t in (self.times or (self.T,))))
        if not g or g[-1] != float(self.T) or g[0] < 0:
            raise ValueError(f"output grid {g} must be non-negative and end at T = {self.T:g}")
        self.times = g

    @property
    def ir(self):
        """The model IR (compiler/ir.py), or None for legacy lattice problems."""
        return getattr(self.model, "ir", None)

    @_execution_property
    def features(self) -> set[str]:
        from .model import Model
        if isinstance(self.model, Model):
            return self.model.features
        ir = self.ir
        return set(ir.features) if ir is not None else {"mass_action"}

    @_execution_property
    def plain(self) -> bool:
        from .model import Model
        if isinstance(self.model, Model):
            return self.model.plain
        return self.ir is None or self.ir.plain

    @property
    def values(self) -> list[str]:
        """What one grid time reports: the species, then the observables."""
        ir = self.ir if "observables" in self.features else None
        return self.species + ([o.id for o in ir.observables] if ir is not None else [])

    @property
    def network(self):
        return self.model.network

    @property
    def name(self) -> str:
        return self.model.name

    @property
    def species(self) -> list[str]:
        return list(self.model.species)

    @property
    def M(self) -> int:
        return len(self.network.reactions) if self.plain else len(self.ir.reactions)

    @property
    def N(self) -> int:
        return len(self.network.species) if self.plain else len(self.ir.species)

    @_execution_property
    def max_order(self) -> int:
        if not self.plain:
            return self.ir.max_order()
        return max((r.order() for r in self.network.reactions), default=0)

    @_execution_property
    def ddr_profile(self):
        from .w7_activity import classify
        return classify(self.network, self.T)

    @_execution_property
    def lane_size(self):
        from .model import Model
        return self.model.lane_size if isinstance(self.model, Model) else None


@dataclass
class Chunk:
    engine: str
    n: int
    seed: int
    first: int | None
    parts: list[Moments]           # batches: independent groups of trajectories, merged = the chunk
    work: float                    # events (exact engines), else the engine's own unit
    wall_s: float
    info: dict = field(default_factory=dict)

    @property
    def mom(self) -> Moments:
        return Moments.merge_all(self.parts)


class Engine:
    name = "?"
    device = "cpu"
    method = "?"
    exact = True
    uses_streams = False           # draws from the shared xoroshiro stream ranges
    fixed_s = 0.05                 # per-call overhead (process start, model load)
    supports = frozenset({"mass_action"})      # model features (compiler/ir.py) the engine runs
    grid = False                   # records moments at an output grid (else only at T)

    def capable(self, p: Problem) -> str | None:
        """None if the engine covers every feature of p and its output grid, else the reason."""
        miss = p.features - self.supports
        if miss:
            return "does not run " + ", ".join(sorted(miss))
        if len(p.times) > 1 and not self.grid:
            return f"records only the final time (asked for {len(p.times)} grid times)"
        return None

    def eligible(self, p: Problem) -> str | None:
        """None if the engine can run p, else the reason it cannot."""
        return None

    def prepare(self, p: Problem, threads: int = 20) -> None:
        """One-time set-up for p before any timed run (compiling, starting a worker)."""

    def run(self, p: Problem, n: int, seed: int, first: int | None = None, threads: int = 20,
            timeout: float | None = None) -> Chunk:
        """timeout (s): kill the run and raise subprocess.TimeoutExpired (used by the pilots)."""
        raise NotImplementedError


class LaneC(Engine):
    """The lane's bit-exact C copy (stage1/c/lane_a.c). Plain models at one time run as before;
    everything else in timeline mode (docs/board_tier1.md, ssafpga/lane_w5.py): the output grid,
    growth and division, time events, parameter changes, nonlinear laws of the forms in docs/rational_lane.md (rate tables), exactly
    what the board's lanes run."""
    name, device, method, exact, uses_streams = "lane_c", "cpu", "direct method (lane C copy)", True, True
    fixed_s = 0.1
    grid = True
    eps = 0.01                     # relative volume change per window (lane_w5)

    @property
    def supports(self):
        from .lane_w5 import OK_FEATURES, TABLE_LAWS
        return frozenset(OK_FEATURES) | TABLE_LAWS

    @staticmethod
    def _old(p) -> bool:
        return p.plain and len(p.times) == 1

    def capable(self, p):
        why = super().capable(p)
        if why or self._old(p) or p.ir is None:
            return why
        from .lane_w5 import refuse
        return refuse(p.ir, p.times, tables=rate_tables(p)) or windows_refused(p)

    def eligible(self, p):
        if p.lattice is not None:
            return "lattice problems run expanded on the general engines"
        if self._old(p) and p.lane_size is None:
            return "does not fit a lane (max 32 reactions x 16 species, order <= 2)"
        return None

    def run(self, p, n, seed, first=0, threads=20, timeout=None):
        if not self._old(p):
            return self._run_tl(p, n, seed, first or 0, threads, timeout)
        from .simulate import _run
        os.environ["SSA_MOMENTS"] = "1"
        os.environ["SSA_MOMENT_BATCHES"] = str(BATCHES)
        t0 = time.perf_counter()
        out, _ = _run(p.model, p.T, n, seed, first or 0, threads, "moments", 17)
        d = _last_json(out)
        flags = {k: d[k] for k in ("stalls", "truncated_to_zero", "negative", "overflow")}
        return Chunk(self.name, n, seed, first, _parts(d), float(d["events"]),
                     time.perf_counter() - t0, dict(flags=flags))

    def events(self, p, n, seed, first=0, threads=20, timeout=None) -> list[int]:
        """Events of n single trajectories, one per stream, of a model whose slots stop only at T."""
        if self._old(p):
            from .simulate import _run
            out, _ = _run(p.model, p.T, n, seed, first, threads, "traj", 17, timeout=timeout)
            return [int(line.split(None, 2)[1]) for line in out.splitlines()]
        from .lane_w5 import compile_tl
        from ssa_model.lane_a import LaneConfig, export_text_tl
        cfg = LaneConfig(count_bits=17)
        cm, tl, _ = compile_tl(p.ir, p.T, p.times, eps=window_eps(p, self.eps), cfg=cfg, tables=rate_tables(p))
        path, counts = _tmp(export_text_tl(cm, cfg, tl, p.T)), _tmp("1 " * n)
        try:
            r = subprocess.run([str(config.lane_exe()), path, str(seed), str(first), str(n), "recs", counts, str(threads)],
                               capture_output=True, text=True, env=_env(), timeout=timeout)
        finally:
            Path(path).unlink()
            Path(counts).unlink()
        if r.returncode != 0:
            raise RuntimeError(f"lane_a.exe failed: {r.stderr[-2000:]}")
        rows = (line.split(None, 5) for line in r.stdout.splitlines())
        return [int(v[4]) for v in rows if v[1] == "0"]

    def _run_tl(self, p, n, seed, first, threads, timeout):
        from .lane_w5 import compile_tl
        from ssa_model.lane_a import LaneConfig, export_text_tl
        cfg = LaneConfig(count_bits=17)
        cm, tl, grid = compile_tl(p.ir, p.T, p.times, eps=window_eps(p, self.eps), cfg=cfg, dseed=seed, tables=rate_tables(p))
        path = _tmp(export_text_tl(cm, cfg, tl, p.T))
        t0 = time.perf_counter()
        try:
            r = subprocess.run([str(config.lane_exe()), path, str(seed), str(first), str(n), "moments", str(threads)],
                               capture_output=True, text=True, env=_env(), timeout=timeout)
        finally:
            Path(path).unlink()
        if r.returncode != 0:
            raise RuntimeError(f"lane_a.exe failed: {r.stderr[-2000:]}")
        d = _last_json(r.stdout)
        parts = tl_parts(d, grid, p.ir.x0)            # t = 0: before any event at 0 (hybrid.c)
        info = {k: v for k, v in d.items() if not isinstance(v, (list, dict))}
        info["windows"] = len(tl.D)
        return Chunk(self.name, n, seed, first, parts, float(d["events"]), time.perf_counter() - t0, info)


def tl_parts(d: dict, grid, x0) -> list[Moments]:
    """Timeline-mode moments (lane grid points, then T) as the problem's grid: the point at t = 0,
    if asked for, is the initial state."""
    return tl_parts_from(_parts(d), grid, x0)


def tl_parts_from(parts: list[Moments], grid, x0) -> list[Moments]:
    if not grid.zero:
        return parts
    x0 = [*x0, *grid.initial_obs]
    z = np.zeros(len(x0))
    out = []
    for q in parts:
        out.append(Moments(q.n, np.concatenate([np.asarray(x0, float), q.mean]), np.concatenate([z, q.M2]),
                           np.concatenate([z, q.M3]), np.concatenate([z, q.M4])))
    return out


class _StudyEngine(Engine):
    """A study/ tool that takes the netstat model text."""
    exe = ""

    def _text(self, p):
        from run_netstat import export
        return export(p.model)

    def _args(self, p, n, seed, threads) -> list[str]:
        raise NotImplementedError

    def _work(self, d, n) -> float:
        return float(d.get("events", 0))

    def _exe(self, p) -> str:
        return self.exe

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        path = _tmp(self._text(p))
        exe = self._exe(p)
        t0 = time.perf_counter()
        try:
            r = subprocess.run([str(STUDY / exe), path, *self._args(p, n, seed, threads)],
                               capture_output=True, text=True, env=_env(), timeout=timeout)
        finally:
            Path(path).unlink()
        if r.returncode != 0:
            raise RuntimeError(f"{exe} failed: {r.stderr[-2000:]}")
        d = _last_json(r.stdout)
        info = {k: v for k, v in d.items() if not isinstance(v, (list, dict))}
        return Chunk(self.name, n, seed, None, _parts(d), self._work(d, n),
                     time.perf_counter() - t0, info)


# Model IR v2 features study/hybrid.c runs (its `ssair 1` input, compiler/ir.py to_text; W3)
HYBRID_SUPPORTS = frozenset({"mass_action", "order3", "parameter_scales", "rational", "general_law", "time_dependent",
                             "volume_exponential", "volume_linear", "division", "time_event", "state_event",
                             "observables", "continuous_trigger", "draws", "lattice"})   # lattice: hops run as reactions (W6)


class _IrStudyEngine(_StudyEngine):
    """A study/ tool that also reads the model IR v2 (`ssair 1`): the plain format for plain models at one
    time (unchanged, so earlier results reproduce), the IR text with the grid otherwise."""
    supports = HYBRID_SUPPORTS
    grid = True
    rate_rules = False

    def capable(self, p):
        why = super().capable(p)
        if why or p.plain:
            return why
        if any(c.law.kind not in ("constant", "exponential", "linear") for c in p.ir.compartments):
            return "volume laws given as programs"
        if any(a.target == "compartment" for e in p.ir.events for a in e.assignments):
            return "an event assigns a compartment"
        return None

    @staticmethod
    def _old(p) -> bool:
        """the plain format (the study tools' original input) suffices"""
        return p.ir is None or (p.plain and len(p.times) == 1 and p.ir.max_order() <= 2 and not p.ir.observables)

    def _text(self, p):
        if self._old(p):
            return super()._text(p)
        if p.ir is None:
            return super()._text(p)
        sys.path.insert(0, str(config.ROOT / "compiler")) if str(config.ROOT / "compiler") not in sys.path else None
        import ir as _ir
        return _ir.to_text(p.ir, p.times, rate_rules=self.rate_rules)


class RssaCpu(_IrStudyEngine):
    """Exact RSSA: study/hybrid.c with theta = 0 (no fast set). Not study/netstat.c: its per-event
    instrumentation made BCR trajectories several hundred times slower (measured 2026-12-16)."""
    name, device, method, exact, exe = "rssa_cpu", "cpu", "RSSA (exact)", True, "hybrid.exe"

    def _args(self, p, n, seed, threads):
        return [repr(float(p.T)), str(n), str(seed), "0", "100", "100", "1", "0.1", "0.005", "0.01", str(threads)]

    def _work(self, d, n):
        return float(d["slow_events"]) if "slow_events" in d else float(d.get("slow_events_per_traj", 0)) * n


class OdeCpu(_IrStudyEngine):
    """Compiled W3b solver for coupled ODEs and stochastic jumps, ssair 2 only."""
    name, device, exact, exe = "ode_cpu", "cpu", False, "hybrid.exe"
    rate_rules = True
    method = "Dormand-Prince 5(4) with integrated stochastic hazard (IR v3)"
    supports = frozenset({"rate_rule", "mass_action", "order3", "parameter_scales", "rational",
                          "general_law", "time_dependent", "observables"})

    def capable(self, p):
        if p.lattice is not None or "rate_rule" not in p.features:
            return "requires a model with rate rules"
        from .ir_engine import why_not
        return super().capable(p) or why_not(p.ir)

    def eligible(self, p):
        # Older builds also implement RSSA and tau-leaping. Probe before
        # scheduling any ssair 2 job so stale binaries leave ir_ref available.
        try:
            r = subprocess.run([str(STUDY / self._exe(p)), "--rate-rules"], capture_output=True,
                               text=True, env=_env(), timeout=5)
            if r.returncode == 0 and r.stdout.strip() == "ssair 2":
                return None
        except (OSError, subprocess.TimeoutExpired):
            pass
        return f"rebuild {self.exe} with rate-rule support"

    def _args(self, p, n, seed, threads):
        return [repr(float(p.T)), str(n), str(seed), "0", "100", "100", "0", "0.1", "0.005", "0.01", str(threads)]

    def _work(self, d, n):
        if d.get("mode") != "rate_rules" or not {"ode_rtol", "ode_atol", "ode_events"} <= d.keys():
            raise RuntimeError(f"{self.exe} did not report rate-rule integration")
        return float(d["ode_events"])


class OdeGpu(OdeCpu):
    """One double-precision integrated-hazard trajectory per CUDA thread."""
    name, device, exe = "ode_gpu", "gpu", "ssa_ode.exe"
    method = OdeCpu.method + ", CUDA float64"
    fixed_s = 0.13  # process and CUDA startup, measured on the RTX 4060 Ti

    def _exe(self, p):
        return str(GPU_ODE_EXE)

    def _args(self, p, n, seed, threads):
        return [repr(float(p.T)), str(n), str(seed)]

    def capable(self, p):
        why = super().capable(p)
        if why:
            return why
        if len(p.ir.rate_rules) > 16:
            return "CUDA supports at most 16 rate rules"
        if len(p.ir.compartments) > 8:
            return "CUDA supports at most 8 compartments"
        from .ir_engine import _ir
        programs = [r.code for r in p.ir.rate_rules] + [o.code for o in p.ir.observables]
        programs.extend(r.prop.code for r in p.ir.reactions if isinstance(r.prop, _ir.Program))
        for code in programs:
            depth = 0
            for op in code:
                k = op[0]
                if k in ("n", "c", "V", "p", "t"):
                    depth += 1
                elif k in _ir._BIN:
                    depth -= 1
                elif k in ("and", "or", "pw"):
                    depth -= 2 * op[1] if k == "pw" else op[1] - 1
                elif k not in _ir._UN:
                    return f"unsupported CUDA expression operation {k}"
                if not 1 <= depth <= 64:
                    return "CUDA expression stack exceeds 64 entries or has missing operands"
            if depth != 1:
                return "invalid CUDA expression stack"
        return None


class JumpCpu(Engine):
    """Exact SSA with JumpProcesses.jl (Catalyst's benchmark setup; stage0/julia), the strongest
    published CPU code on these models: SortingDirect up to 100 reactions, RSSACR above (stage 0's
    best methods). A persistent Julia worker (jump_server.jl) is started once per session; prepare()
    loads the model and compiles it, outside any timing.

    Models that are not plain (growth, division, rate laws, events, draws, observables) go to the worker
    as the model IR's JSON (jump_ir.jl: ConstantRateJumps, bounded VariableRateJumps under Coevolve,
    callbacks; W3); plain .net models keep the Catalyst path, so earlier results reproduce."""
    name, device, method, exact, uses_streams = "jump_cpu", "cpu", "JumpProcesses (exact)", True, False
    supports = HYBRID_SUPPORTS
    grid = True                    # saveat (W3)
    fixed_s = 0.02
    _proc = None
    _lines = None
    _prepared: set = set()
    JULIA = Path(os.path.expandvars(r"%LOCALAPPDATA%\Microsoft\WindowsApps\julia.exe"))
    PROJECT = config.ROOT / "stage0" / "julia"
    SERVER = Path(__file__).with_name("jump_server.jl")

    @staticmethod
    def _use_ir(p) -> bool:
        path = getattr(p.model, "path", None)
        return p.ir is not None and (not p.plain or path is None or Path(path).suffix != ".net")

    def capable(self, p):
        why = super().capable(p)
        if why or p.ir is None or p.plain:
            return why
        if any(c.law.kind not in ("constant", "exponential", "linear") for c in p.ir.compartments):
            return "volume laws given as programs"
        if any(a.target == "compartment" for e in p.ir.events for a in e.assignments):
            return "an event assigns a compartment"
        return None

    def eligible(self, p):
        if p.lattice is not None:
            return "lattices are expanded in memory; this engine reads a .net file or the model IR"
        if not self._use_ir(p):
            path = getattr(p.model, "path", None)
            if path is None or Path(path).suffix != ".net":
                return "needs the model as a BioNetGen .net file or the model IR"
        if not self.JULIA.exists():
            return "julia not found"
        return None

    def aggregator(self, p) -> str:
        if self._use_ir(p):
            return "Coevolve"
        return "SortingDirect" if p.M <= 100 else "RSSACR"

    @staticmethod
    def _ir_file(p) -> str:
        """The IR's JSON in a file named by its hash (the worker caches compiled problems by path)."""
        import hashlib
        import tempfile
        txt = p.ir.dumps()
        f = Path(tempfile.gettempdir()) / f"ssafpga_ir_{hashlib.sha1(txt.encode()).hexdigest()[:16]}.json"
        if not f.exists():
            f.write_text(txt)
        return str(f)

    @classmethod
    def _start(cls, threads: int):
        import queue
        import threading
        import atexit
        if cls._proc is not None and cls._proc.poll() is None:
            return
        log = config.ROOT / "logs" / "jump_server.log"          # Julia's warnings and errors, for diagnosis
        log.parent.mkdir(parents=True, exist_ok=True)
        cls._proc = subprocess.Popen([str(cls._binary()), f"--project={cls.PROJECT}", "-t", str(threads), str(cls.SERVER)],
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log.open("a"),
                                     text=True, bufsize=1)
        cls._lines = queue.Queue()
        cls._prepared = set()

        def pump(f, q):
            for line in f:
                if line.startswith("@@"):
                    q.put(line[2:])
            q.put(None)
        threading.Thread(target=pump, args=(cls._proc.stdout, cls._lines), daemon=True).start()
        atexit.register(cls.stop)
        cls._reply(600.0)                       # the "ready" line, after Catalyst has loaded

    _bin = None

    @classmethod
    def _binary(cls) -> Path:
        """The Julia binary itself. JULIA is juliaup's launcher (a Windows app alias), which may check
        for updates before starting Julia; a long-lived worker behind it hung once for 900 s and once
        exited without a word (2026-12-16), so the worker runs the binary the launcher points at."""
        if cls._bin is None:
            cls._bin = cls.JULIA
            try:
                r = subprocess.run([str(cls.JULIA), "-e", 'print(joinpath(Sys.BINDIR, "julia.exe"))'],
                                   capture_output=True, text=True, timeout=120)
                b = Path(r.stdout.strip())
                if r.returncode == 0 and b.exists():
                    cls._bin = b
            except (OSError, subprocess.TimeoutExpired):
                pass
        return cls._bin

    @classmethod
    def stop(cls):
        if cls._proc is not None and cls._proc.poll() is None:
            try:
                cls._proc.stdin.write('{"op": "quit"}\n')
                cls._proc.stdin.flush()
                cls._proc.wait(10)
            except Exception:
                cls._proc.kill()
        cls._proc = None

    @classmethod
    def _reply(cls, timeout: float) -> dict:
        import queue
        try:
            line = cls._lines.get(timeout=timeout)
        except queue.Empty:
            cls._proc.kill()
            cls._proc = None
            raise subprocess.TimeoutExpired("jump_server.jl", timeout)
        if line is None:
            code = cls._proc.wait(10) if cls._proc is not None else None
            cls._proc = None
            raise RuntimeError(f"jump_server.jl exited (code {code}; see logs/jump_server.log)")
        return json.loads(line)

    @classmethod
    def _ask(cls, req: dict, timeout: float) -> dict:
        cls._proc.stdin.write(json.dumps(req) + "\n")
        cls._proc.stdin.flush()
        return cls._reply(timeout)

    restarts = 0                   # of the worker after it died while compiling a model

    def prepare(self, p, threads: int = 20):
        """Compile the model in the worker. Julia's compiler crashed there twice in a day (access violation,
        2026-12-24 and 25), on models it compiled before and after. Nothing has run yet, so try once more."""
        try:
            self._prepare(p, threads)
        except RuntimeError:
            if JumpCpu._proc is not None:          # alive: it reported an error of the model
                raise
            JumpCpu.restarts += 1
            print("jump_server.jl died while compiling a model; starting it again", file=sys.stderr)
            self._prepare(p, threads)

    def _prepare(self, p, threads: int):
        self._start(threads)
        if self._use_ir(p):
            key = (self._ir_file(p), "ir", p.T)
            req = dict(op="prepare_ir", ir=key[0], T=p.T)
        else:
            key = (str(p.model.path), self.aggregator(p), p.T)
            req = dict(op="prepare", net=key[0], method=key[1], T=p.T)
        if key not in JumpCpu._prepared:
            d = self._ask(req, 900.0)
            if not d.get("ok"):
                raise RuntimeError("jump_server.jl: " + str(d.get("error"))[:500])
            JumpCpu._prepared.add(key)

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        self.prepare(p, threads)
        t0 = time.perf_counter()
        common = dict(T=p.T, n=n, seed=seed, batches=BATCHES, threads=threads, deadline_s=timeout,
                      times=list(p.times) if len(p.times) > 1 else None)
        req = dict(op="run_ir", ir=self._ir_file(p), **common) if self._use_ir(p) else \
            dict(op="run", net=str(p.model.path), method=self.aggregator(p), **common)
        d = self._ask(req, (timeout or 86400.0) + 120.0)
        if d.get("timeout"):
            raise subprocess.TimeoutExpired("jump_server.jl", timeout)
        if not d.get("ok"):
            raise RuntimeError("jump_server.jl: " + str(d.get("error"))[:500])
        parts = [q for q in (Moments.from_json(b) for b in d["mom_b"]) if q.n > 0]
        return Chunk(self.name, n, seed, None, parts, 0.0, time.perf_counter() - t0,
                     dict(sim_wall_s=d.get("sim_wall_s"), aggregator=self.aggregator(p)))


class HybridCpu(_IrStudyEngine):
    name, device, method, exact, exe = "hybrid_cpu", "cpu", "hybrid RSSA + CLE (theta 100)", False, "hybrid.exe"
    theta, fmin, npart, epsc, stab = 100.0, 100.0, 100, 0.005, 0.01

    def _args(self, p, n, seed, threads):
        return [f"{p.T:g}", str(n), str(seed), f"{self.theta:g}", f"{self.fmin:g}", str(self.npart), "1",
                "0.1", f"{self.epsc:g}", f"{self.stab:g}", str(threads)]

    def _work(self, d, n):
        return float(d.get("slow_events_per_traj", 0) + d.get("steps_per_traj", 0)) * n


class TauLeapCpu(_IrStudyEngine):
    """Adaptive explicit tau-leaping (Cao 2006): study/tauleap.c for plain models at one time (its results
    reproduce), study/hybrid.c MODE 2 (the same leap on the IR model layer: growth, division, rate laws,
    events, draws, observables, any order, output grid) otherwise (W3)."""
    name, device, method, exact, exe = "tauleap_cpu", "cpu", "tau-leaping (eps 0.03)", False, "tauleap.exe"
    eps = 0.03

    def _exe(self, p) -> str:
        return "tauleap.exe" if self._old(p) else "hybrid.exe"

    def _args(self, p, n, seed, threads):
        if self._old(p):
            return [f"{p.T:g}", str(n), str(seed), f"{self.eps:g}", str(threads), "0"]
        return [f"{p.T:g}", str(n), str(seed), "0", "0", "1", "2", "0.1", f"{self.eps:g}", "0", str(threads)]

    def _work(self, d, n):
        return float(d.get("leaps", 0) + d.get("ssa_steps", 0))


class _SplitSchedule:
    """Parameters shared by the CPU, CUDA and voxel-lane operator splitters."""
    kdt = 0.05

    def __init__(self, kdt=0.05, levels=0):
        self.configure(kdt, levels)

    def configure(self, kdt, levels):
        if not np.isfinite(kdt) or kdt <= 0:
            raise ValueError(f"{self.name} kdt must be finite and positive")
        if type(levels) is not int or not 0 <= levels <= 20:
            raise ValueError(f"{self.name} levels must be an integer from 0 to 20")
        self.kdt, self.levels = float(kdt), levels
        backend = {"gpu": ", CUDA", "board": ", voxel-slot lanes"}.get(self.device, "")
        self.method = f"operator-split RDME{backend} (k dt {kdt:g}, startup levels {levels})"

    @staticmethod
    def max_hop(p) -> float:
        """The largest hop rate to one neighbour, at the initial volumes."""
        if p.lattice is not None:
            return max(p.lattice.hop.values()) if p.lattice.hop else 0.0
        size = {c.id: c.size for c in p.ir.compartments}
        k = 0.0
        for r in p.ir.reactions:
            if r.note != "hop":
                continue
            a = r.prop.c
            for key, e in r.prop.scales.items():
                kind, sid = key.split(":", 1)
                a *= (size[sid] if kind == "V" else p.ir.parameters[sid]) ** e
            k = max(k, a)
        return k

    def dt(self, p) -> float:
        k = self.max_hop(p)
        return min(p.T, self.kdt / k) if k > 0 else p.T


class SplitCpu(_SplitSchedule, _StudyEngine):
    """Operator splitting of a lattice (Strang steps, binomial diffusion, exact reactions per voxel).
    Lattices in the model IR (compiler/lattice.py, W6): study/hybrid.c MODE 3, which keeps every IR feature
    inside the voxels (growth, division, rate laws, events, observables, the output grid). The older
    `Lattice` problems (a plain base network, study/spatial.py): study/spatial_os.c, unchanged."""
    name, device, method, exact, exe = "split_cpu", "cpu", "operator-split RDME (k dt 0.05)", False, "spatial_os.exe"
    supports = HYBRID_SUPPORTS
    grid = True

    @staticmethod
    def _ir_lattice(p) -> bool:
        return p.lattice is None and p.ir is not None and "lattice" in p.ir.features

    def capable(self, p):
        if p.lattice is not None:
            if self.levels:
                return "startup refinement requires an IR lattice (Model.on_lattice)"
            return None if len(p.times) == 1 else "spatial_os records only the final time"
        if not self._ir_lattice(p):
            return "not a lattice problem"
        why = super().capable(p)
        if why:
            return why
        if any(c.law.kind not in ("constant", "exponential", "linear") for c in p.ir.compartments):
            return "volume laws given as programs"
        if any(a.target == "compartment" for e in p.ir.events for a in e.assignments):
            return "an event assigns a compartment"
        return None

    def eligible(self, p):
        return None if p.lattice is not None or self._ir_lattice(p) else "not a lattice problem"

    def _exe(self, p) -> str:
        return "spatial_os.exe" if p.lattice is not None else "hybrid.exe"

    def _text(self, p):
        if p.lattice is not None:
            from spatial import os_input
            L = p.lattice
            return os_input(L.base, L.shape, L.hop, L.init, L.where)
        sys.path.insert(0, str(config.ROOT / "compiler")) if str(config.ROOT / "compiler") not in sys.path else None
        import ir as _ir
        return _ir.to_text(p.ir, p.times)

    def _args(self, p, n, seed, threads):
        if p.lattice is not None:
            return [f"{p.T:g}", str(n), str(seed), f"{self.dt(p):g}", str(threads)]
        return [repr(float(p.T)), str(n), str(seed), "0", "100", "100", "3", "0.1",
                repr(self.dt(p)), "0", str(threads), str(self.levels)]

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        if self.levels and p.lattice is not None:
            raise ValueError(self.capable(p))
        chunk = super().run(p, n, seed, first, threads, timeout)
        if self.levels and chunk.info.get("split_levels") != self.levels:
            raise RuntimeError("rebuild study/hybrid.exe from hybrid.c for startup refinement")
        return chunk

    def _work(self, d, n):
        ev = d.get("reaction_events_per_traj", d.get("slow_events_per_traj", 0))
        return float(ev + d.get("binomial_draws_per_traj", 0)) * n


class DmGpu(Engine):
    """CUDA ensemble SSA, one thread per trajectory. Plain mass-action models at one time: stage0/cuda/ssa_dm.cu
    with -DFIXED (exact 64-bit integer sums; double sums when the rates span too wide a range). Everything else (growth, division, rate laws, events,
    draws, observables, an output grid): stage0/cuda/ssa_ir.cu on the model IR v2, the direct method with exact
    thinning for propensities that read t or a varying volume (double precision; W4)."""
    name, device, method, exact = "dm_gpu", "gpu", "direct method, CUDA (integer sums plain / float64 IR)", True
    fixed_s = 0.25                 # process start + CUDA context: 0.23 s measured 2026-12-24 (0.41 s on EGFR)
    full_occupancy = 16384         # trajectories for the full rate (small models)
    supports = HYBRID_SUPPORTS
    grid = True

    @staticmethod
    def _old(p) -> bool:
        return p.ir is None or p.lattice is not None or (p.plain and len(p.times) == 1 and not p.ir.observables
                                                          and all(len(r.reactants) <= 2 for r in p.network.reactions))

    def capable(self, p):
        why = super().capable(p)
        if why or self._old(p):
            return why
        if any(c.law.kind not in ("constant", "exponential", "linear") for c in p.ir.compartments):
            return "volume laws given as programs"
        if any(a.target == "compartment" for e in p.ir.events for a in e.assignments):
            return "an event assigns a compartment"
        if len(p.ir.compartments) > 8:
            return "more than 8 compartments"
        return None

    def eligible(self, p):
        if p.M > 5000:
            return "more than 5000 reactions (stage 0 never ran one on the GPU)"
        if not self._old(p):
            return None if GPU_IR_EXE.exists() else f"{GPU_IR_EXE.name} not built (stage0/cuda/build.bat)"
        if not GPU_EXE.exists():
            return f"{GPU_EXE.name} not built (stage0/cuda/build.bat)"
        if p.lattice is None and any(len(r.reactants) > 2 for r in p.network.reactions):
            return "a reaction with more than 2 distinct reactants (the kernel has 2 entries)"
        return None

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        if not self._old(p):
            return self._run_ir(p, n, seed, timeout)
        path = _tmp(p.network.to_flat())
        t0 = time.perf_counter()
        try:
            for exe in (GPU_EXE, GPU_DOUBLE_EXE):
                left = None if timeout is None else max(0.01, timeout - (time.perf_counter() - t0))
                r = subprocess.run([str(exe), path, repr(float(p.T)), str(n), str(seed)], capture_output=True, text=True,
                                   env=_env(), timeout=left)
                if r.returncode != 3:          # 3: the rates span too wide a range for 64-bit sums
                    break
        finally:
            Path(path).unlink()
        if r.returncode != 0:
            raise RuntimeError(f"{exe.stem} failed ({r.returncode}): {(r.stdout + r.stderr)[-2000:]}")
        d = _last_json(r.stdout)
        return Chunk(self.name, n, seed, None, _parts(d), float(d["events"]), time.perf_counter() - t0,
                     dict(launches=d.get("launches"), sim_wall_s=d.get("sim_wall_s"), sums=d.get("acc")))

    def _mode_env(self, p) -> dict:
        return {}

    def _run_ir(self, p, n, seed, timeout):
        sys.path.insert(0, str(config.ROOT / "compiler")) if str(config.ROOT / "compiler") not in sys.path else None
        import ir as _ir
        # Standalone benchmark settings must never turn an exact reference
        # into a split or tau-leaping run.
        env = _env()
        for key in ("SSA_IR_SPLIT", "SSA_IR_SPLIT_LEVELS", "SSA_IR_TAU"):
            env.pop(key, None)
        env.update(self._mode_env(p))
        path = _tmp(_ir.to_text(p.ir, p.times))
        t0 = time.perf_counter()
        try:
            r = subprocess.run([str(GPU_IR_EXE), path, repr(float(p.T)), str(n), str(seed)],
                               capture_output=True, text=True, env=env, timeout=timeout)
        finally:
            Path(path).unlink()
        if r.returncode != 0:
            raise RuntimeError(f"ssa_ir failed ({r.returncode}): {(r.stdout + r.stderr)[-2000:]}")
        d = _last_json(r.stdout)
        info = {k: v for k, v in d.items() if not isinstance(v, (list, dict))}
        return Chunk(self.name, n, seed, None, _parts(d), self._gpu_work(d), time.perf_counter() - t0, info)

    def _gpu_work(self, d) -> float:
        return float(d["events"])


class SplitGpu(_SplitSchedule, DmGpu):
    """Operator splitting of an IR lattice on the GPU (W6; stage0/cuda/ssa_ir.cu with SSA_IR_SPLIT): one
    block per trajectory, one thread per voxel, when every reaction stays in one voxel and there are no state
    events; one thread per trajectory otherwise. The same schedule and sampler as split_cpu (the sampler in
    single precision)."""
    name, device, method, exact = "split_gpu", "gpu", "operator-split RDME, CUDA (k dt 0.05)", False
    full_occupancy = 8192

    def capable(self, p):
        if p.lattice is not None or "lattice" not in p.features:
            return "not a lattice problem in the model IR"
        return Engine.capable(self, p) or DmGpu.capable(self, p)

    def eligible(self, p):
        return None if GPU_IR_EXE.exists() else f"{GPU_IR_EXE.name} not built (stage0/cuda/build.bat)"

    def _mode_env(self, p):
        return {"SSA_IR_SPLIT": repr(self.dt(p)), "SSA_IR_SPLIT_LEVELS": str(self.levels)}

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        chunk = self._run_ir(p, n, seed, timeout)
        if chunk.info.get("mode") != "split" or chunk.info.get("split_levels", 0) != self.levels:
            raise RuntimeError("rebuild stage0/cuda/ssa_ir.exe for the requested split schedule")
        return chunk

    def _gpu_work(self, d):
        return float(d["events"]) + float(d.get("binomial_draws_per_traj", 0)) * d["trajectories"]


class TauLeapGpu(DmGpu):
    """Adaptive explicit tau-leaping on the GPU (W6; ssa_ir.cu with SSA_IR_TAU), line for line study/hybrid.c
    MODE 2 on the model IR (every IR feature), one thread per trajectory."""
    name, device, method, exact = "tauleap_gpu", "gpu", "tau-leaping, CUDA (eps 0.03)", False
    eps = TauLeapCpu.eps

    def capable(self, p):
        if p.lattice is not None or p.ir is None:
            return "lattice problems outside the model IR"
        return Engine.capable(self, p) or DmGpu.capable(self, p)

    def eligible(self, p):
        if p.M > 5000:
            return "more than 5000 reactions"
        return None if GPU_IR_EXE.exists() else f"{GPU_IR_EXE.name} not built (stage0/cuda/build.bat)"

    def _mode_env(self, p):
        return {"SSA_IR_TAU": f"{self.eps:g} 0"}

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        return self._run_ir(p, n, seed, timeout)

    def _gpu_work(self, d):
        return float(d.get("leaps", 0)) + float(d.get("ssa_steps", 0))


LINGER_S = 45.0                # hw_server and cs_server stop after 20 idle seconds


def own_tools_linger() -> bool:
    """Did this process load an image so recently that the JTAG tools still running can be its own?"""
    from . import net
    return time.monotonic() - net.jtag_done < LINGER_S


def await_own_tools() -> None:
    """Before loading an image: let the tools of this process's last load stop, so that any tool found then is
    another user's."""
    while own_tools_linger() and foreign_board_tools():
        time.sleep(1.0)


def foreign_board_tools() -> list[str]:
    """JTAG tools that are running (another project may be using the board): hw_server, xsdb,
    Vitis' java server. Empty when the board is free."""
    try:
        out = subprocess.run(["tasklist", "/fo", "csv", "/nh"], capture_output=True, text=True).stdout
    except OSError:
        return []
    names = set()
    for line in out.splitlines():
        nm = line.split(",")[0].strip('"').lower()
        if nm in ("hw_server.exe", "xsdb.exe", "rdi_xsdb.exe", "cs_server.exe") or nm.startswith("vitis"):
            names.add(nm)
    return sorted(names)


class Board(Engine):
    """Design A lanes on the ZC706 (stage 3 images, refill + record DMA, ARM-run). The first chunk
    of a session programs the image for the model's lane size (the board is shared with FDFD_PE,
    which loads its own image); later chunks reuse it.

    Two paths. With a 10G image (stage3/build/img_<L>x<M>x<N>_net) the job goes over UDP to the
    ARM job server (ssafpga/net.py, stage3/arm/ssajob.c), which reduces the records to moments on
    the board; JTAG is used once, to load the image and start the server. Without one, the
    stage-3 JTAG path (run_board.py: xsdb per call, every record read back)."""
    name, device, method, exact, uses_streams = "board", "board", "direct method, Design A lanes", True, True
    # JTAG bring-up path (the stage-3 images have no 10G link yet; docs/supervisor_scope.md 8.4):
    # measured 2026-12-16 (vilar, 10x16x16): per call ~48 s of xsdb work (ps7_init, ELF and bus-program
    # download, status polling, output readback set-up); ~0.106 ms per record of JTAG readback;
    # ~69 s more when the image is loaded. The PL itself ran at the table's 1.99e9 events/s.
    fixed_s = 48.0
    program_s = 69.0
    readback_s = 1.06e-4
    # 10G path, measured 2026-12-16: a whole job call from the PC (program build and upload, polling,
    # results) costs net_fixed_s beyond the lanes' own time; system reset + image load + job-server
    # start over JTAG 100 s; the ARM's time to fold a record into moments is record_s below. The lanes' own time for a job of n
    # trajectories is about (n + 64 L) / rate: every slot starts one trajectory, and the last of
    # them finish with few slots busy (fitted on Vilar: 0.047 s + n / 13,950 per s on 10x16x16).
    net_fixed_s = 0.05
    net_program_s = 100.0
    loaded: tuple | None = None    # lane size of the image this session loaded
    link = None                    # net.Link of the session (10G path)
    table_load_s = 0.006           # per rate table and call: compiling, upload (six: 35 ms, 2026-12-26)
    grid = True
    eps = LaneC.eps
    MOM_W = (0x40000 - 0x10000) // 4       # the job server's largest moment area (ssajob.c MOM_BIG_W)

    @property
    def supports(self):
        from .lane_w5 import OK_FEATURES, TABLE_LAWS
        return frozenset(OK_FEATURES) | TABLE_LAWS

    @staticmethod
    def _old(p) -> bool:
        return LaneC._old(p)

    def size(self, p):
        """The lane size (reactions, species) of the image that runs p, or None."""
        if self._old(p) or p.ir is None:
            return p.lane_size
        from .model import IMAGES
        if rate_tables(p):
            from .lane_w5 import refuse
            size = table_image(p)[3]
            return None if refuse(p.ir, p.times, size, rate_tables(p)) else size
        M, N = len(p.ir.reactions), len(p.ir.species)
        if "time_dependent" in p.features:
            from .lane_w5 import Refused, lane_reactions
            try:
                M = len(lane_reactions(p.ir, p.T)[0])
            except Refused:
                return None
        return next(((m, n) for (m, n) in IMAGES if M <= m and N <= n), None)

    def tl_batches(self, p) -> int:
        """Jackknife groups of a timeline job: as many as the moment area holds, at most BATCHES."""
        G = len([t for t in p.times if 0 < t < p.times[-1]]) + 1
        return min(BATCHES, self.MOM_W // (10 * G * len(p.values)))

    def capable(self, p):
        why = super().capable(p)
        if why or self._old(p) or p.ir is None:
            return why
        from .lane_w5 import refuse
        why = refuse(p.ir, p.times, table_image(p)[3], rate_tables(p)) if rate_tables(p) else refuse(p.ir, p.times)
        if why:
            return why
        if (why := windows_refused(p)):
            return why
        if self.tl_batches(p) < 8:
            return "grid times x outputs too many for the job server's moment memory"
        return None

    @staticmethod
    def _needs_rev3(p):
        return bool({"time_dependent", "state_event"} & p.features)

    def _direct_image(self, p):
        """Find the largest compatible build, keeping previous images intact.

        Return its directory, expected live identity and lane count. A missing
        marker is allowed only for the original revision 1 directory.
        """
        m, n = size = self.size(p)
        root = config.ROOT / "stage3" / "build"
        full = BOARD_IMAGES[size]
        if rate_tables(p):
            name, code, lanes, _ = table_image(p)
            try:
                img = images.installed(root / name)
                ok = (img / "ssa_zc706_ps7_init.tcl").is_file() and (img / "ssa_zc706.bit").is_file() and \
                    int((img / "image_id.txt").read_text().strip(), 16) == code
            except (ValueError, OSError):
                ok = False
            return (img, code, lanes) if ok else (None, 0, lanes)
        rev3 = self._needs_rev3(p)
        legacy = root / f"img_{full}x{m}x{n}_net"
        current = root / f"img_{full}x{m}x{n}_w5b_net"
        smaller = root / f"img_{full-1}x{m}x{n}_w5b_net"
        candidates = [(legacy, full), (current, full), (smaller, full-1)]
        for img, lanes in candidates:
            original = img == legacy
            try:
                img = images.installed(img)
            except (ValueError, OSError):
                continue
            if not (img / "ssa_zc706.bit").is_file() or not (img / "ssa_zc706_ps7_init.tcl").is_file():
                continue
            geom = lanes << 8 | m
            try:
                found = int((img / "image_id.txt").read_text().strip(), 16)
            except FileNotFoundError:
                if rev3 or not original:
                    continue
                found = 0x55A10000 | geom
            except (ValueError, OSError):
                continue
            if found == (0x55A30000 | geom) or (original and not rev3 and found == (0x55A10000 | geom)):
                return img, found, lanes
        return None, 0, full

    def net_image(self, p) -> Path | None:
        if self.size(p) is None:
            return None
        img = self._direct_image(p)[0]
        return img if img and images.server(img).is_file() else None

    _compiled = (None, None)            # (model path and mtime, CompiledModel) of the last job

    def image_id(self, p) -> int:
        return self._direct_image(p)[1]

    def probe(self, p) -> bool:
        """Is the board already serving this lane size's 10G image? (one quick UDP request; a
        session that finds it so skips the bring-up.)"""
        if self.size(p) is None or not self.net_image(p):
            return False
        from . import net
        link = Board.link or net.Link(timeout=0.2, tries=2)
        try:
            ok = (link.info()["image_id"] == self.image_id(p) and net.serving(link)
                  and ("observables" not in p.features or link.words(net.A_VERSION, 1)[0] >= 5))
        except net.NetError:
            ok = False
        if ok:
            Board.loaded, Board.link = self.size(p), link
            link.tries = 8
        elif link is not Board.link:
            link.close()
        return ok

    @staticmethod
    def record_s(values: int, timeline: bool = False) -> float:
        """The ARM's time per record on the 10G path. Measured on networks limited by the drain, 1 to 16
        species, 108,000 trajectories per job (study/board_timing_check.py drain): within 3.1 % of
        0.302 + 0.106 us per value, in timeline mode with an output grid 0.304 + 0.117 us per value."""
        return 0.304e-6 + 0.117e-6 * values if timeline else 0.302e-6 + 0.106e-6 * values

    @staticmethod
    def _laws(p) -> int:
        from .lane_w5 import I, TABLE_LAWS
        return sum(not isinstance(r.prop, I.MassAction) and r.prop.kind != "time" for r in p.ir.reactions) if rate_tables(p) else 0

    def drain_rate(self, p) -> float:
        """Records per second the ARM can take from the record DMA."""
        if self.size(p) is not None and self.net_image(p):
            return 1.0 / self.record_s(len(p.values), not self._old(p))
        return 2.8e6

    def costs(self, p) -> tuple[float, float, float]:
        """(fixed per call, extra for loading the image, per record) in seconds."""
        if self.size(p) is not None and self.net_image(p):
            return Board.net_fixed_s + self.table_load_s * self._laws(p), Board.net_program_s, 0.0
        return Board.fixed_s, Board.program_s, Board.readback_s

    def __init__(self, allow: bool = True):
        self.allow = allow

    def lanes(self, p) -> int:
        return self._direct_image(p)[2]

    def eligible(self, p):
        if not self.allow:
            return "board not allowed for this job"
        if p.lattice is not None or self.size(p) is None:
            return "does not fit a lane (max 32 reactions x 16 species, order <= 2)"
        from .model import Model
        if self._old(p) and (not isinstance(p.model, Model) or not Path(p.model.path).exists()):
            return "the board runs a model loaded from a .net file"
        size = self.size(p)
        img = config.ROOT / "stage3" / "build" / "img_{}x{}x{}".format(BOARD_IMAGES[size], *size)
        if not self._old(p) and not self.net_image(p):
            if rate_tables(p):
                return f"nonlinear rate laws need the rate-table image {table_image(p)[0]} (docs/fpga_images.md)"
            if self._needs_rev3(p):
                return f"ramps and thresholds require a revision 3 direct image ({img.name}_net) and ssajob.elf"
            return f"timeline mode runs over the 10G path: no image {img.name}_net (or no ssajob.elf)"
        if not (img / "ssa_zc706.bit").exists() and not self.net_image(p):
            return f"no image {img.name}"
        if "observables" in p.features:
            marker = images.server(self.net_image(p)).with_suffix(".version")
            try:
                installed = int(marker.read_text())
            except (OSError, ValueError):
                installed = 0
            if installed < 5 and not self.probe(p):
                return "timeline observables require ssajob version 5 or later (rebuild with mk_ssarun.py)"
        busy = foreign_board_tools()
        if busy and not own_tools_linger() and not self.probe(p):
            # JTAG is needed only to load an image. With this lane size's 10G image already serving,
            # jobs go over UDP; and a JTAG server our own image load started lingers for a while
            # (paper E7: Vilar's analysis right after its load excluded the board); run() waits for it
            return "JTAG tools already running (" + ", ".join(busy) + "): the board may be in use"
        return None

    def run(self, p, n, seed, first=0, threads=20, timeout=None):
        if self.net_image(p):
            return self._run_net(p, n, seed, first or 0, timeout)
        if not self._old(p):
            raise RuntimeError("timeline mode requires a compatible 10G image and job server")
        from . import hw
        L = self.lanes(p)
        per_lane = -(-n // L)
        refill = max(0, per_lane - 64)
        program = Board.loaded != p.lane_size
        lanes = [hw.LaneSpec(p.model.path, p.T, seed, (first or 0) + 64 * l) for l in range(L)]
        fd, jname = tempfile.mkstemp(suffix=".json", prefix="ssa_board_")
        os.close(fd)                       # Windows: an open handle blocks the unlink below
        jf = Path(jname)
        t0 = time.perf_counter()
        r = hw.run_board(lanes, p.lane_size, L, program=program, refill=refill, dma=20, no_check=True,
                         json_out=jf, echo=False, pl_reset=program)
        wall = time.perf_counter() - t0
        if not r.passed:
            raise RuntimeError("board run failed: " + r.summary + "\n" + r.log[-3000:])
        Board.loaded = p.lane_size
        res = json.loads(jf.read_text())
        jf.unlink()
        X = []
        for line in (config.arm_work() / "run" / "board_traj.txt").read_text().splitlines():
            v = line.split()
            if len(v) > 9:
                X.append([int(x) for x in v[9:9 + p.N]])
        X = np.array(X, dtype=float)
        parts = [Moments.from_samples(X[b::BATCHES]) for b in range(min(BATCHES, len(X)))]
        return Chunk(self.name, len(X), seed, first, parts, float(res.get("events", 0)), wall,
                     dict(run_s=res.get("run_s"), programmed=program, streams=64 * L, refill=refill,
                          log=[l for l in r.log.splitlines() if "PC wait" in l or "PASS" in l][-3:]))

    def _run_net(self, p, n, seed, first, timeout):
        from . import net
        s2 = str(config.ROOT / "stage2")
        if s2 not in sys.path:
            sys.path.insert(0, s2)
        import host
        import sim_top
        from ssa_model.lane_a import CompiledModel, LaneConfig
        img, want, L = self._direct_image(p)
        if img is None:
            raise RuntimeError("no compatible direct-lane image")
        t0 = time.perf_counter()
        if Board.link is None:
            Board.link = net.Link()
        programmed = False
        try:
            ok = net.serving(Board.link) and Board.link.info()["image_id"] == want
            restart = ok and "observables" in p.features and Board.link.words(net.A_VERSION, 1)[0] < 5
        except net.NetError:
            ok = restart = False
        if not ok or restart:
            await_own_tools()
            busy = foreign_board_tools()
            if busy:
                raise RuntimeError("JTAG tools already running (" + ", ".join(busy) + ")")
            net.bring_up(img, Board.link, program=not ok)
            programmed = not ok
        if not want or Board.link.info()["image_id"] != want:
            kind = "rate-table" if rate_tables(p) else "revision 3 timeline" if self._needs_rev3(p) else "direct-lane"
            raise RuntimeError(f"running FPGA image does not match the {kind} image")
        Board.loaded = self.size(p)
        per_lane = -(-n // L)
        refill = max(1, per_lane - 64)        # refill mode: records go through the DMA to the moment drain
        g = host.Geometry(*self.size(p))
        if not self._old(p):
            return self._run_tl(p, seed, first, timeout, L, g, refill, programmed, t0)
        key = (str(p.model.path), Path(p.model.path).stat().st_mtime)
        if Board._compiled[0] != key:
            Board._compiled = (key, CompiledModel.from_net_file(key[0]))
        m = Board._compiled[1]
        specs = [dict(path=str(p.model.path), T=p.T, seed=seed, first=first + 64 * l, m=m) for l in range(L)]
        prog = sim_top.build_program(specs, g, LaneConfig(count_bits=g.CB), L, refill, (0x10000000, 20), 2)
        r = net.run_job(Board.link, net.encode(prog.ops), nsp=p.N, cb=g.CB, batches=BATCHES,
                        timeout=timeout or 3600.0)
        if r.status != net.ST_DONE:
            raise RuntimeError(f"board job failed: error {r.err[0]} at program word {r.err[1]}")
        if r.records != L * (64 + refill):
            raise RuntimeError(f"board job returned {r.records} records, expected {L * (64 + refill)}")
        parts = [Moments(float(b[0, 0]), b[:, 1].copy(), b[:, 2].copy(), b[:, 3].copy(), b[:, 4].copy())
                 for b in r.mom if b[0, 0] > 0]
        return Chunk(self.name, r.records, seed, first, parts, float(r.events), time.perf_counter() - t0,
                     dict(path="10G", programmed=programmed, streams=64 * L, refill=refill, drain_s=r.drain_s,
                          job_s=r.job_s, wall_s=r.wall_s, flagged=r.flagged, udp=r.udp))

    def _run_tl(self, p, seed, first, timeout, L, g, refill, programmed, t0):
        """Timeline mode (docs/board_tier1.md): the model compiled to windows (lane_w5, as LaneC),
        loaded once to every lane; the ARM answers pauses with the window's actions and folds grid
        and final records into moments per grid time (species followed by observables)."""
        from . import net
        import host
        from .lane_w5 import compile_tl
        from ssa_model.lane_a import LaneConfig, action_blob, observable_blob
        if p.ir.observables and Board.link.words(net.A_VERSION, 1)[0] < 5:
            raise RuntimeError("timeline observables require ssajob version 5 or later")
        cfg = LaneConfig(count_bits=g.CB)
        cm, tl, grid = compile_tl(p.ir, p.T, p.times, eps=window_eps(p, self.eps), cfg=cfg, dseed=seed, tables=rate_tables(p))
        used = (1 << L) - 1
        # rate tables first, in jobs of their own and on every call: nothing tells whether the lanes still hold them
        t1 = time.perf_counter()
        for q in host.table_programs(cm, tl, used, bool(cm.args), net.encode, net.PROG_MAX_W):
            r = net.run_job(Board.link, net.encode(q.ops), timeout=timeout or 3600.0)
            if r.status != net.ST_DONE:
                raise RuntimeError(f"loading the rate tables failed: error {r.err[0]} at program word {r.err[1]}")
        tables_s = time.perf_counter() - t1
        aoff, blob = action_blob(tl)

        def program(windows):
            prog = host.Program()
            prog.w(host.A_RUN, 0)
            prog.poll(host.A_IDLE, used, used)
            host.load_timeline(prog, g, cm, tl, cfg, p.T, used, tables=False, windows=windows)
            for l in range(L):
                host.load_slots(prog, g, list(cm.x0), l, seed, first + 64 * l)
                host.set_refill(prog, g, list(cm.x0), l, refill)
            prog.w(host.A_SEL, used)
            prog.cmd(host.OP_SET_MODE, host.MODE_REFILL | host.MODE_TL)
            host.dma_setup(prog, 0x10000000, ring_log2(L, g.rec_words, tl))
            prog.w(host.A_RUN, used)
            prog.arm_tl_drain(used, g.rec_words, 2, tl.GN, tl.dseed, [first + 64 * l for l in range(L)], aoff, blob,
                              observable_blob(tl))
            prog.w(host.A_RUN, 0)
            prog.poll(host.A_IDLE, used, used)
            prog.w(host.A_DMA_CTL, 0)
            return net.encode(prog.ops)
        words = program(True)
        if len(words) > net.PROG_MAX_W:                  # many windows: load them first, in jobs of their own
            for q in host.window_programs(g, cm, tl, used, net.encode, net.PROG_MAX_W):
                r = net.run_job(Board.link, net.encode(q.ops), timeout=timeout or 3600.0)
                if r.status != net.ST_DONE:
                    raise RuntimeError(f"loading the time windows failed: error {r.err[0]} at program word {r.err[1]}")
            words = program(False)
        B = self.tl_batches(p)
        nval = (tl.GN + 1) * len(p.values)
        r = net.run_job(Board.link, words, nsp=p.N, cb=g.CB, batches=B, nval=nval,
                        timeout=timeout or 3600.0)
        if r.status != net.ST_DONE:
            raise RuntimeError(f"board job failed: error {r.err[0]} at program word {r.err[1]}")
        fin = r.mom[:, -len(p.values), 0].sum() if r.mom is not None else 0     # records at T
        if fin != L * (64 + refill):
            raise RuntimeError(f"board job finished {fin:.0f} trajectories, expected {L * (64 + refill)}")
        if not np.all(r.mom[:, :, 0] == r.mom[:, :1, 0]) or not np.isfinite(r.mom).all():
            raise RuntimeError("incomplete or nonfinite timeline moments")
        parts = [Moments(float(b[0, 0]), b[:, 1].copy(), b[:, 2].copy(), b[:, 3].copy(), b[:, 4].copy())
                 for b in r.mom if b[0, 0] > 0]
        parts = tl_parts_from(parts, grid, p.ir.x0)
        return Chunk(self.name, int(fin), seed, first, parts, float(r.events), time.perf_counter() - t0,
                     dict(path="10G", mode="timeline", programmed=programmed, streams=64 * L, refill=refill,
                          windows=len(tl.D), batches=B, drain_s=r.drain_s, job_s=r.job_s, wall_s=r.wall_s,
                          flagged=r.flagged, udp=r.udp,
                          **(dict(tables=len(cm.tables), tables_s=tables_s, one_stop=one_stop(p)) if cm.tables else {})))

    def streams(self, p) -> int:
        return 64 * self.lanes(p)


class BoardB(Engine):
    """Resident W7 arrays or a PS DDR-backed coupled network over 10G."""
    name, device, method = "board_b", "board", "shared-bound RSSA, Design B over 10G"
    uses_streams = True
    supports = frozenset({"mass_action", "order3"})
    fixed_s = 0.0   # Each group pays its own transfer cost, included in throughput.

    def __init__(self, allow=True):
        self.allow = allow
        self.problem = self.lane = None
        self.width = 1
        self.private = False
        self.variant = self.program = self.staged_link = None
        self._programmed = False

    @property
    def paged(self):
        from . import w7
        return self.variant in w7.DDR_IMAGES

    @property
    def image_id(self):
        from . import images, w7
        return images.RELEASES[w7.release(self.width, self.private, self.variant)]

    def streams(self, p):
        return 16 if self.paged else 64

    def capable(self, p):
        why = super().capable(p)
        if why:
            return why
        if p.lattice is not None or not p.plain:
            return "requires a static non-lattice mass-action network"
        if not (0 < p.M <= 61440 and 0 < p.N <= 4096):
            return "W7 supports up to 61440 reactions and 4096 species with the extended DDR image"
        if p.max_order > 4:
            return "W7 supports at most fourth-order reactions"
        return None

    def compile(self, p):
        from ssa_model.lane_b import LaneB, MAX_RATE
        if self.problem is not p:
            from . import ddr, ddr_cache, images
            self.program = self.staged_link = None
            profile = p.ddr_profile if self.variant in images.SPARSE_IMAGES else None
            if self.variant in images.AUTO_DDR_IMAGES and os.environ.get("SSA_MODEL_CACHE") != "off":
                key = ddr_cache.key(p.network, p.T, 4096)
                self.program = ddr_cache.lookup(key, self.variant, profile=profile)
            lane = self.program.lane if self.program else LaneB.compile(p.network, p.T)
            lane = ddr.with_bounds(lane, self.variant, profile=profile)
            high = [lane.upper(v) for v in lane.initial]
            if sum(r.propensity(high) for r in lane.channels) > MAX_RATE:
                raise OverflowError("W7 initial upper rate sum overflows")
            self.lane, self.problem = lane, p
        return self.lane

    def probe(self, p):
        from . import net, w7
        link = Board.link or net.Link(timeout=.2, tries=2)
        try:
            if w7.serving(link, self.width, self.private, self.variant) and w7.idle(link):
                Board.link = link
                link.tries = 8
                return True
        except net.NetError:
            pass
        if link is not Board.link:
            link.close()
        return False

    def eligible(self, p):
        from . import images, w7
        if not self.allow:
            return "board not allowed for this job"
        if p.lane_size is not None:
            return "fits the direct-lane images"
        try:
            # The supervisor only upgrades to a board-tested bundle. The
            # benchmark can load a candidate directly from its build tree.
            previous = self.variant
            self.width, self.private, self.variant = 1, False, None
            large = p.M > 4096 or p.N > 512
            options = [(1, False, name) for name in w7.ddr_candidates(
                p.network.x0, profile=p.ddr_profile)] if large else (
                (5, False, images.W7_AUTO), (5, False, None), (5, True, None), (4, False, None))
            for width, private, variant in options:
                if large and (p.M > w7.ddr_limit(variant) or p.N > w7.species_limit(variant)):
                    continue
                if not (images.store() / w7.release(width, private, variant)).is_dir():
                    continue
                try:
                    w7.image(width, private, variant)
                    self.width, self.private, self.variant = width, private, variant
                    break
                except (ValueError, OSError):
                    continue
            else:
                if large:
                    return "requires a verified W7 DDR image"
                w7.image()
            if previous != self.variant:
                self.problem = None
            self.compile(p)
        except (ValueError, OverflowError, OSError) as exc:
            return str(exc)
        # No programming is required when this exact release is already idle.
        # w7.activate checks availability again at the point of dispatch.
        if self.variant in images.AUTO_DDR_IMAGES and self.probe(p):
            return None
        if foreign_board_tools() and not own_tools_linger() and not self.probe(p):
            return "board tools in use"
        return None

    def prepare(self, p, threads=20):
        from . import net, w7
        if not self.allow:
            raise RuntimeError("board not allowed for this job")
        self.compile(p)
        if self.paged and (self.program is None or self.program.variant != self.variant):
            from . import ddr, images
            # Only the initial eligibility compile retains input channel
            # order. A cached program has already applied its permutation.
            if self.variant in images.AUTO_DDR_IMAGES and self.program is None:
                self.program = ddr.compile_model(p, p.T, 4096, self.variant, lane=self.lane)
            else:
                self.program = ddr.compile_model(p, p.T, 4096, self.variant)
            self.staged_link = None
        if Board.link is None:
            Board.link = net.Link()
        changed = w7.activate(Board.link, self.width, self.private, variant=self.variant)
        # The supervisor calls prepare before dispatch. Preserve that load
        # through the second idle check in run, once per first chunk.
        self._programmed |= changed
        return changed

    def _run_paged(self, p, n, seed, first, timeout, t0, programmed):
        from . import ddr, images, w7, w7_refine

        refinement = w7_refine.begin(self, p, n, getattr(self, "reuse", 1))
        uploads = []

        def stage():
            self.staged_link = None
            upload = ddr.upload(Board.link, self.program)
            uploads.append(upload)
            self.staged_link = Board.link
            return upload["wall_s"]

        auto = self.variant in images.AUTO_DDR_IMAGES
        # v13+ checks the content tag before starting any stream, including
        # across supervisor processes. Re-stage only on explicit rejection.
        upload_s = stage() if programmed or (not auto and self.staged_link is not Board.link) else 0.
        parts, rows = [], []
        pending = []
        for offset in range(0, n, 16):
            if timeout and offset and time.perf_counter()-t0 >= timeout:
                raise subprocess.TimeoutExpired("board_b", timeout)
            if not pending:
                try:
                    pending = ddr.run_groups(Board.link, self.program, seed, 16*((n-offset+15)//16), first=first+offset)
                except ddr.StaleModel:
                    # Only firmware error 43 guarantees no streams were started.
                    upload_s += stage()
                    pending = ddr.run_groups(Board.link, self.program, seed, 16*((n-offset+15)//16), first=first+offset)
            row, counts = pending.pop(0)
            parts.append(np.asarray(counts).reshape(16, p.N))
            rows.append(row)
        samples = np.concatenate(parts)
        moments = [Moments.from_samples(samples[i::BATCHES]) for i in range(min(len(samples), BATCHES))]
        totals = {k: sum(r[k] for r in rows) for k in
                  ("hits", "misses", "barriers", "scans", "updates", "run_s")}
        chunk = Chunk(self.name, len(samples), seed, first, moments, float(sum(r["events"] for r in rows)),
                     time.perf_counter()-t0, dict(path="10G", programmed=programmed, streams=len(samples),
                     image_id=self.image_id, active_lanes=[1]*len(rows), selector="DDR",
                     bounds=self.program.policy,
                     pinned=next(iter(rows[0].get("pins", self.program.pins)), None),
                     blocks=len(self.program.sizes), upload_s=upload_s, uploads=uploads,
                     pins=rows[0].get("pins",self.program.pins),
                     pin_history=[r.get("pins",self.program.pins) for r in rows],
                     cache=self.program.cache_status, warm_tables=sum(r.get("warm_tables",0) for r in rows),
                     load_s=sum(r.get("load_s",0) for r in rows), repair_s=sum(r.get("repair_s",0) for r in rows),
                     patches=sum(r.get("patches",0) for r in rows),
                     setup_bytes=sum(r.get("setup_bytes",0) for r in rows),
                     reused_lists=sum(r.get("reused_list",0) for r in rows),
                     dram=[{k: r[k] for k in ("thermal_before", "thermal_after", "edge_reads",
                                              "written_lines", "recalibrated", "thermal_replay", "peak_reads", "scheduler_cycles",
                                              "metadata_reads", "early_searches", "overlap_rounds",
                                              "peak_metadata_reads", "mixed_reads", "metadata_stall_cycles", "repair_cycles") if k in r}
                           for r in rows if "thermal_after" in r],
                     descriptor_reads=sum(r.get("descriptor_reads",0) for r in rows),
                     cold_refreshes=sum(r.get("cold_refreshes",0) for r in rows),
                     proposals="fpga" if self.variant in w7.PROPOSAL_IMAGES else "arm",
                     repair="fpga" if auto else "arm", **totals))
        w7_refine.finish(self, refinement, chunk.info, rows)
        return chunk

    def run(self, p, n, seed, first=0, threads=20, timeout=None):
        from . import w7
        t0 = time.perf_counter()
        self.prepare(p)
        programmed, self._programmed = self._programmed, False
        first = first or 0
        if self.paged:
            return self._run_paged(p, n, seed, first, timeout, t0, programmed)
        groups, work = [], 0
        totals = dict.fromkeys(("run_s", "service_s", "scan_s", "repair_s", "flush_s",
                                "barriers", "species_scans", "recomputed", "mass_and_node_writes"), 0)
        if self.width > 1:
            totals["servicing_s"] = 0.
        widths = []
        for offset in range(0, n, w7.SLOTS*self.width):
            if timeout and offset and time.perf_counter()-t0 >= timeout:
                raise subprocess.TimeoutExpired("board_b", timeout)
            active = min(self.width, -(-(n-offset)//w7.SLOTS))
            widths.append(active)
            if self.width == 1:
                row, counts = w7.run(Board.link, self.lane, seed, first+offset)
            else:
                row, counts = w7.run_array(Board.link, self.lane, seed, first+offset, active,
                                           width=self.width, private=self.private, variant=self.variant)
                row.update(flush_s=0., mass_and_node_writes=0)
            groups.append(np.asarray(counts).reshape(active*w7.SLOTS, p.N))
            work += row["events"]
            for key in totals:
                totals[key] += row[key]
        samples = np.concatenate(groups)
        parts = [Moments.from_samples(samples[i::BATCHES]) for i in range(BATCHES)]
        return Chunk(self.name, len(samples), seed, first, parts, float(work), time.perf_counter()-t0,
                     dict(path="10G", programmed=programmed, streams=len(samples),
                          image_id=self.image_id, active_lanes=widths, reduction="fpga", repair="fpga",
                          service="fpga" if self.variant else "arm", **totals))


class BoardVx(_SplitSchedule, Engine):
    """IR lattices on the ZC706's voxel-slot lanes (W6; docs/voxel_lane.md, image img_vx4x16x16_net): a
    lane's 64 slots are the voxels of one trajectory, the diffusion unit runs the Strang half steps at the
    barriers in integrated diffusion time and the divisions' thin passes. Each lane runs its
    trajectories one after another (stage3/arm/ssajob.c op 11, ssafpga/board_vx.py); the model is loaded once
    per session (timeline and tables), each chunk then loads only the jobs' RNG states. Mass action in the
    voxels, growth and division, time events that change parameters; rational laws stay on the CPU and GPU
    (by decision), and so do state events, species assignments, observables and moves."""
    name, device, method, exact = "board_vx", "board", "operator-split RDME, voxel-slot lanes (k dt 0.05)", False
    lanes_n = 4
    grid = True
    supports = frozenset({"mass_action", "parameter_scales", "volume_exponential", "volume_linear", "division",
                          "time_event", "lattice"})
    image = config.ROOT / "stage3" / "build" / "img_vx4x16x16_net"
    refined_image = image.with_name("img_vx4x16x16_refined_net")
    image_id = 0x55A20410
    legacy_id = 0x55A10410
    MIN_BATCHES = 8
    _setup = None                     # compiled job currently on the lanes

    def accepts_image(self, image_id):
        return image_id == self.image_id or (self.levels == 0 and image_id == self.legacy_id)

    def local_image(self):
        """Prefer the separate banked build for refinement, retaining the original level-zero path."""
        for path in ((self.refined_image, self.image) if self.levels else (self.image, self.refined_image)):
            try:
                path = images.installed(path)
            except (ValueError, OSError):
                continue
            if not (path / "ssa_zc706.bit").is_file() or not (path / "ssa_zc706_ps7_init.tcl").is_file():
                continue
            marker = path / "image_id.txt"
            if not marker.is_file():
                if not self.levels and path == self.image:
                    return path  # original image predates the marker
                continue
            if marker.read_text().strip() == f"{self.image_id:08X}" or (
                    not self.levels and path.name == self.image.name and
                    marker.read_text().strip() == f"{self.legacy_id:08X}"):
                return path
        return None

    def job(self, p):
        """The compiled voxel job of p, or the reason it does not compile (a string)."""
        key = (p.T, tuple(p.times), self.kdt, self.levels)
        if self._ir is not p.ir or self._job_key != key:
            from .lane_vx import compile_vx, Refused
            from ssa_model.lane_a import LaneConfig
            try:
                self._job = compile_vx(p.ir, p.T, p.times, k_dt=self.kdt, levels=self.levels,
                                       cfg=LaneConfig(count_bits=17))
            except Refused as e:
                self._job = str(e)
            self._ir, self._job_key = p.ir, key
        return self._job

    def batches(self, p) -> int:
        G = len([t for t in p.times if 0 < t < p.times[-1]]) + 1
        return min(BATCHES, Board.MOM_W // (10 * G * p.N))

    def capable(self, p):
        if p.lattice is not None or "lattice" not in p.features:
            return "not a lattice problem in the model IR"
        why = super().capable(p)
        if why:
            return why
        if p.ir.observables:
            return "observables (the board reports the voxels' counts)"
        j = self.job(p)
        if isinstance(j, str):
            return j
        if self.batches(p) < self.MIN_BATCHES:
            return "grid times x voxels x species too many for the job server's moment memory"
        return None

    def __init__(self, allow: bool = True, *, kdt=0.05, levels=0):
        super().__init__(kdt, levels)
        self.allow = allow
        self._ir = self._job_key = None

    def eligible(self, p):
        if not self.allow:
            return "board not allowed for this job"
        image = self.local_image()
        if image is None or not images.server(image).is_file():
            if self.levels:
                return None if self.probe(p) else "startup refinement requires a 55A20410 voxel image and job server"
            return f"no image {self.image.name} (or no ssajob.elf)"
        busy = foreign_board_tools()
        if busy and not own_tools_linger() and not self.probe(p):
            return "JTAG tools already running (" + ", ".join(busy) + "): the board may be in use"
        return None

    def probe(self, p=None) -> bool:
        """Is the board serving the voxel image with a job server that runs voxel ensembles?"""
        from . import net
        link = Board.link or net.Link(timeout=0.2, tries=2)
        try:
            ok = (self.accepts_image(link.info()["image_id"]) and net.serving(link)
                  and link.words(net.A_VERSION, 1)[0] >= 4)
        except net.NetError:
            ok = False
        if ok:
            Board.loaded, Board.link = "vx", link
            link.tries = 8
        elif link is not Board.link:
            link.close()
        return ok

    def streams(self, p) -> int:
        return self.lanes_n

    # a lane's time per barrier (PL cycles): 913 (10^3 copies per voxel and species) .. 1,941 (10^5) on the
    # 4^3 harness, measured in XSIM (docs/voxel_lane.md §4); the larger, for a cost before any pilot
    CYC_PER_BARRIER = 2000

    def estimate_tps(self, p) -> float:
        j = self.job(p)
        return self.lanes_n * 200e6 / (j.nbar * self.CYC_PER_BARRIER)

    def prepare(self, p, threads: int = 20) -> bool:
        """The voxel image serving (loaded over JTAG if not) and p's model on the lanes. True if the image
        was loaded."""
        from . import board_vx as BV, net
        import host
        from ssa_model.lane_a import LaneConfig
        programmed = False
        if Board.link is None:
            Board.link = net.Link()
        j = self.job(p)
        if isinstance(j, str):
            raise RuntimeError(j)
        if (Board.loaded != "vx" or BoardVx._setup is not j) and not self.probe(p):
            image = self.local_image()
            if image is None:
                raise RuntimeError("no compatible voxel image available")
            await_own_tools()
            busy = foreign_board_tools()
            if busy:
                raise RuntimeError("JTAG tools already running (" + ", ".join(busy) + ")")
            net.bring_up(image, Board.link, program=True)
            Board.loaded, programmed, BoardVx._setup = "vx", True, None
            if not self.probe(p):
                Board.loaded = None
                raise RuntimeError("voxel image or job server does not support the requested schedule")
        if BoardVx._setup is not j:
            g, cfg, L = host.Geometry(16, 16), LaneConfig(count_bits=17), self.lanes_n
            for piece in BV.pieces(net.encode, BV.setup_program(j, g, cfg, L, (1 << L) - 1).ops, net.PROG_MAX_W):
                r = net.run_job(Board.link, piece, timeout=600.0)
                if r.status != net.ST_DONE:
                    raise RuntimeError(f"board_vx set-up failed: error {r.err[0]} at program word {r.err[1]}")
            BoardVx._setup = j
        return programmed

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        from . import board_vx as BV, net
        import host
        j = self.job(p)
        if isinstance(j, str):
            raise RuntimeError(f"board_vx cannot run this problem: {j}")
        L, t0 = self.lanes_n, time.perf_counter()
        programmed = self.prepare(p)
        g = host.Geometry(16, 16)
        ntraj = max(1, -(-n // L))
        f0 = first or 0
        firsts = [f0 + l * ntraj for l in range(L)]
        B = self.batches(p)
        nval = (j.tl.GN + 1) * p.N
        r = net.run_job(Board.link, net.encode(BV.ensemble_program(j, g, L, ntraj, seed, firsts, 2).ops), nsp=len(j.species),
                        cb=g.CB, batches=B, nval=nval, timeout=timeout or 3600.0)
        if r.status != net.ST_DONE:
            raise RuntimeError(f"board_vx job failed: error {r.err[0]} at program word {r.err[1]}")
        lanes = {}
        i = 0
        while i < len(r.out):
            if r.out[i] == 0x56:
                lanes[r.out[i + 1]] = r.out[i + 2:i + 8]
                i += 8
            elif r.out[i] == 0x43:
                i += 66
            else:
                raise RuntimeError(f"board_vx: bad output tag {r.out[i]:#x}")
        bad = sum(v[1] for v in lanes.values())
        if len(lanes) != L or bad or any(v[0] != ntraj for v in lanes.values()):
            raise RuntimeError(f"board_vx: {bad} trajectories missed their barriers or flagged an error")
        parts = [Moments(float(b[0, 0]), b[:, 1].copy(), b[:, 2].copy(), b[:, 3].copy(), b[:, 4].copy())
                 for b in r.mom if b[0, 0] > 0]
        parts = tl_parts_from(parts, j.grid, p.ir.x0)
        draws = sum(v[4] | v[5] << 32 for v in lanes.values())
        return Chunk(self.name, ntraj * L, seed, first, parts, float(r.events + draws), time.perf_counter() - t0,
                     dict(path="10G", programmed=programmed, lanes=L, per_lane=ntraj, barriers=j.nbar, batches=B,
                          events=r.events, binomial_draws=draws, drain_s=r.drain_s, job_s=r.job_s, wall_s=r.wall_s,
                          sim_wall_s=r.job_s, flagged=r.flagged, udp=r.udp, start_ticks=r.start_ticks))


class IrRef(Engine):
    """The IR reference engine. Rate rules use numerical ODE and hazard integration."""
    ode_method = "DOP853 with integrated stochastic hazard (IR v3)"
    name, device, method, exact, uses_streams = "ir_ref", "cpu", "direct method + exact thinning (IR v2)", True, False
    fixed_s = 0.15
    grid = True
    _pool = None
    _workers = 0

    @property
    def supports(self):
        from .ir_engine import SUPPORTS
        return SUPPORTS

    def capable(self, p):
        if p.ir is None:
            return "lattice problems have no model IR"
        from .ir_engine import why_not
        return why_not(p.ir)

    def prepare(self, p, threads=20):
        if IrRef._pool is None or IrRef._workers != threads:
            import multiprocessing as mp
            from concurrent.futures import ProcessPoolExecutor
            if IrRef._pool is not None:
                IrRef._pool.shutdown()
            IrRef._pool = ProcessPoolExecutor(max_workers=threads, mp_context=mp.get_context("spawn"))
            IrRef._workers = threads
            list(IrRef._pool.map(_ir_warm, range(threads)))      # start (and import in) every worker

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        from concurrent.futures import TimeoutError as FTimeout
        self.prepare(p, threads)
        js = p.ir.to_json()
        k = max(1, min(BATCHES, n))
        sizes = [n // k + (i < n % k) for i in range(k)]
        firsts = np.cumsum([0] + sizes[:-1])
        t0 = time.perf_counter()
        futs = [IrRef._pool.submit(_ir_batch, js, p.times, int(m), int(seed), int(f))
                for m, f in zip(sizes, firsts) if m > 0]
        parts, ev = [], 0
        try:
            for fu in futs:
                left = None if timeout is None else max(0.01, timeout - (time.perf_counter() - t0))
                d, e = fu.result(timeout=left)
                parts.append(Moments.from_json(d))
                ev += e
        except FTimeout:
            for fu in futs:
                fu.cancel()
            # the running batches cannot be interrupted: drop the pool rather than wait for them
            IrRef._pool.shutdown(wait=False, cancel_futures=True)
            IrRef._pool = None
            raise subprocess.TimeoutExpired("ir_ref", timeout)
        return Chunk(self.name, n, seed, None, parts, float(ev), time.perf_counter() - t0,
                     dict(grid=len(p.times)))


def _ir_warm(_):
    from . import ir_engine  # noqa: F401
    return 0


def _ir_batch(js, times, n, seed, first):
    from .ir_engine import simulate
    if js.get("rate_rules") and not js["reactions"]:
        # All trajectories have the same deterministic solution. Avoid
        # repeated solves and floating-point noise in their central moments.
        X, _ = simulate(js, list(times), 1, seed, first)
        return Moments(n, X[0], *(np.zeros_like(X[0]) for _ in range(3))).to_dict(), 0
    X, ev = simulate(js, list(times), n, seed, first)
    return Moments.from_samples(X).to_dict(), ev


class MfkSsa(Engine):
    name, method = "mfk_ssa", "adaptive conditional MFK and SSA"
    grid, exact, uses_streams = True, False, True
    fixed_s = 0.0

    def eligible(self, p):
        from .mfk_hybrid import eligible
        return eligible(p)

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        from .mfk_hybrid import run
        start = time.perf_counter()
        parts, work, info = run(p, n, seed, first or 0, timeout=timeout)
        return Chunk(self.name, n, seed, first, parts, work, time.perf_counter() - start, info)


ALL = [LaneC, RssaCpu, OdeCpu, JumpCpu, HybridCpu, TauLeapCpu, SplitCpu, DmGpu, OdeGpu, SplitGpu, TauLeapGpu, MfkSsa,
       Board, BoardB, BoardVx, IrRef]
