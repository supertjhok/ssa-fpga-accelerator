"""Hardware checks: RTL simulation (xsim) and board runs, each compared bit for bit with the C copy.

These wrap the stage scripts (stage2/sim.py, stage2/sim_top.py, stage3/run_board.py), which stay
the single implementation; the functions here build their command lines, stream their output and
return the verdict.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from .config import ROOT


@dataclass
class LaneSpec:
    """What one lane runs: a model to time T, RNG seed, and first stream (default 64 x lane)."""
    model: str | Path
    T: float
    seed: int = 1
    first: int | None = None

    def arg(self) -> str:
        s = f"{Path(self.model).resolve()}:{self.T:g}:{self.seed}"
        return s + (f":{self.first}" if self.first is not None else "")


@dataclass
class CheckResult:
    passed: bool
    summary: str                # the script's PASS/FAIL line
    log: str                    # its whole output
    results: dict | None = None # board runs with json_out: the JSON record

    def __bool__(self) -> bool:
        return self.passed


def _specs(lanes) -> list[str]:
    out = []
    for s in lanes:
        if isinstance(s, LaneSpec):
            out.append(s.arg())
        elif isinstance(s, (tuple, list)):
            out.append(LaneSpec(*s).arg())
        else:
            out.append(str(s))      # already "MODEL:T[:SEED[:FIRST]]"
    return out


def _run(script: str, args: list[str], echo: bool) -> CheckResult:
    cmd = [sys.executable, str(ROOT / script), *args]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    lines = []
    for line in p.stdout:
        lines.append(line)
        if echo:
            sys.stdout.write(line)
            sys.stdout.flush()
    p.wait()
    verdicts = [l.strip() for l in lines if re.match(r"\s*(PASS|FAIL)\b", l)]
    passed = p.returncode == 0 and bool(verdicts) and verdicts[-1].startswith("PASS")
    summary = verdicts[-1] if verdicts else f"no verdict (exit {p.returncode})"
    return CheckResult(passed, summary, "".join(lines))


def check_rtl(model: str | Path, T: float, slots: int = 64, seed: int = 1, first: int = 0,
              size: tuple[int, int] | str | None = None, echo: bool = False) -> CheckResult:
    """One lane in xsim against the C copy (stage2/sim.py). size: None builds a lane for this model
    only; (M, N) or "auto" builds the configurable lane of a board image."""
    args = [str(Path(model).resolve()), f"{T:g}", "--slots", str(slots), "--seed", str(seed),
            "--first", str(first)]
    if size:
        args += ["--configurable", *(["auto"] if size == "auto" else map(str, size))]
    return _run("stage2/sim.py", args, echo)


def check_top(lanes, size: tuple[int, int], n_lanes: int | None = None, refill: int = 0,
              dma: int | None = None, echo: bool = False) -> CheckResult:
    """The multi-lane top in xsim through its register bus (stage2/sim_top.py). lanes: LaneSpec,
    (model, T[, seed[, first]]) tuples or "MODEL:T[:SEED[:FIRST]]" strings, one per lane."""
    args = ["--size", str(size[0]), str(size[1]), *_specs(lanes)]
    if n_lanes:
        args += ["--lanes", str(n_lanes)]
    if refill:
        args += ["--refill", str(refill)]
    if dma:
        args += ["--dma", str(dma)]
    return _run("stage2/sim_top.py", args, echo)


def program_image(bit: str | Path, echo: bool = False) -> None:
    """Reset the Zynq and load a bitstream (stage3/run_board.py --program-only)."""
    r = subprocess.run([sys.executable, str(ROOT / "stage3" / "run_board.py"), "--program-only", str(bit)],
                       capture_output=True, text=True, cwd=ROOT)
    if echo or r.returncode:
        sys.stdout.write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f"programming {bit} failed")


def run_board(lanes, size: tuple[int, int], n_lanes: int, image: str | Path | None = None,
              program: bool = False, refill: int = 0, dma: int | None = None, hash_only: bool = False,
              power: float | None = None, pl_reset: bool = False, timeout: float | None = None,
              json_out: str | Path | None = None, echo: bool = True, no_check: bool = False) -> CheckResult:
    """Run on the ZC706 and check against the C copy (stage3/run_board.py). image defaults to
    stage3/build/img_<n_lanes>x<M>x<N>; program=True loads its bitstream first (after a Zynq reset)."""
    image = Path(image) if image else ROOT / "stage3" / "build" / f"img_{n_lanes}x{size[0]}x{size[1]}"
    args = ["--size", str(size[0]), str(size[1]), "--lanes", str(n_lanes), "--image", str(image),
            *_specs(lanes)]
    if program:
        args.append("--program")
    if pl_reset:
        args.append("--pl-reset")
    if refill:
        args += ["--refill", str(refill)]
    if dma:
        args += ["--dma", str(dma)]
    if hash_only:
        args.append("--hash")
    if no_check:
        args.append("--no-check")
    if power is not None:
        args += ["--power", f"{power:g}"]
    if timeout:
        args += ["--timeout", f"{timeout:g}"]
    if json_out:
        args += ["--json", str(Path(json_out).resolve())]
    r = _run("stage3/run_board.py", args, echo)
    if json_out and Path(json_out).exists():
        r.results = json.loads(Path(json_out).read_text())
    return r
