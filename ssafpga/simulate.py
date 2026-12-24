"""Software simulation with the bit-exact C copy of the lane (stage1/c/lane_a.c).

The C copy computes exactly what the hardware computes, trajectory for trajectory: trajectory i
uses xoroshiro128** stream `first + i` of `seed`. So an ensemble run here is a prediction of the
board's output, and is also a fast multi-threaded simulator on its own.
"""
from __future__ import annotations

import json
import os
import subprocess
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import config
from .model import Model


@dataclass
class Ensemble:
    """Moments of every species at T over an ensemble."""
    model: str
    T: float
    trajectories: int
    events: int
    wall_s: float
    mean: dict[str, float]
    var: dict[str, float]
    flags: dict[str, int] = field(default_factory=dict)   # stalls, truncated_to_zero, negative, overflow

    def table(self) -> str:
        w = max([len("species")] + [len(s) for s in self.mean])
        rows = [f"{'species':<{w}}  {'mean':>12}  {'variance':>12}"]
        rows += [f"{s:<{w}}  {self.mean[s]:12.6g}  {self.var[s]:12.6g}" for s in self.mean]
        return "\n".join(rows)


@dataclass
class Trajectory:
    """One trajectory's state at T (the lane keeps only the end state, not the path)."""
    index: int                  # RNG stream
    events: int
    t_last: float               # time of the last event before T
    counts: dict[str, int]
    absorbed: bool              # no reaction could fire any more


def _run(model: Model, T: float, n: int, seed: int, first: int, threads: int | None, mode: str,
         count_bits: int, timeout: float | None = None) -> tuple[str, int]:
    exe = config.lane_exe()
    if not exe.exists():
        raise FileNotFoundError(f"{exe} not found: build it with `ssafpga build-c`")
    from ssa_model.lane_a import export_text
    cm, cfg = model.compiled(count_bits)
    text = export_text(cm, cfg, T)
    Ft = int(text.splitlines()[1].split()[3])
    fd, path = tempfile.mkstemp(suffix=".txt", prefix="ssa_")
    try:
        with os.fdopen(fd, "w") as f:
            f.write(text)
        cmd = [str(exe), path, str(seed), str(first), str(n), mode]
        if threads:
            cmd.append(str(threads))
        r = subprocess.run(cmd, capture_output=True, text=True, env=config.tool_env(), timeout=timeout)
        if r.returncode != 0:
            raise RuntimeError(f"lane_a.exe failed ({r.returncode}): {r.stderr.strip()[-2000:]}")
        return r.stdout, Ft
    finally:
        os.remove(path)


def simulate(model: Model | str | Path, T: float, n: int = 10000, seed: int = 1, first: int = 0,
             threads: int | None = None, count_bits: int = 17) -> Ensemble:
    """Run n trajectories to time T and return the mean and variance of every species at T.

    >>> ens = simulate("third_party/converted/tests/dimerisation.net", T=10, n=20000)
    >>> round(ens.mean["A"], 1)
    26.3
    """
    m = model if isinstance(model, Model) else Model.load(model)
    t0 = time.perf_counter()
    out, _ = _run(m, T, n, seed, first, threads, "moments", count_bits)
    r = json.loads(out.strip().splitlines()[-1])
    sp = m.species
    return Ensemble(m.name, T, r["trajectories"], r["events"], time.perf_counter() - t0,
                    dict(zip(sp, r["mean"])), dict(zip(sp, r["var"])),
                    {k: r[k] for k in ("stalls", "truncated_to_zero", "negative", "overflow")})


def trajectories(model: Model | str | Path, T: float, n: int = 100, seed: int = 1, first: int = 0,
                 threads: int | None = None, count_bits: int = 17) -> list[Trajectory]:
    """Run n trajectories to time T and return each one's end state."""
    m = model if isinstance(model, Model) else Model.load(model)
    out, Ft = _run(m, T, n, seed, first, threads, "traj", count_bits)
    res = []
    for line in out.splitlines():
        v = line.split()
        if len(v) != 9 + m.n_species:
            continue
        # index events t_final stalls trunc0 neg ovf absorbed gapx x...
        res.append(Trajectory(int(v[0]), int(v[1]), int(v[2]) / 2.0 ** Ft,
                              dict(zip(m.species, map(int, v[9:]))), v[7] != "0"))
    res.sort(key=lambda t: t.index)
    return res


def build_c(verbose: bool = False, *, lane_b: bool = False) -> Path:
    """Build the Design A mirror or the Design B shared-bound model."""
    exe = config.lane_exe()
    if lane_b:
        exe = exe.with_name("lane_b.exe")
    gcc = config.mingw_bin() / "gcc.exe"
    gcc = str(gcc) if gcc.exists() else "gcc"
    flags = ["-O3", "-Wall", "-Wextra"] if lane_b else ["-O2", "-fopenmp"]
    cmd = [gcc, *flags, "-o", str(exe), str(exe.with_suffix(".c"))]
    if verbose:
        print(" ".join(cmd))
    subprocess.run(cmd, check=True, env=config.tool_env())
    return exe
