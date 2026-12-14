#!/usr/bin/env python3
r"""Measure the energy of one benchmark command on this PC: CPU package (RAPL) and GPU board (NVML).

Usage:
    python stage0/energy.py [--idle S] [--gpu] [--label L] [--out FILE] -- <command> [args...]

How it measures, and what it covers:
- CPU package: the Windows "Energy Meter" counter \Energy Meter(RAPL_Package0_PKG)\Energy, a
  cumulative accumulator in picojoules. It is read before and after the run, so the energy is exact
  and needs no sampling. It covers the CPU package only, not DRAM (the DRAM domain reads 0 on this
  PC), the board, the PSU or the GPU.
- GPU board: nvmlDeviceGetTotalEnergyConsumption (mJ since driver load), read the same way. It
  covers the graphics card only.
- Idle: before the command, the same counters are read over --idle seconds with nothing running.
  Both GROSS energy (what the platform drew) and NET energy (gross minus idle power x wall time)
  are reported. The energy claim uses GROSS, because the board's figure will include its idle power.
- A 1 s power trace (W) is kept, to show the steady state and catch thermal throttling.
- Window: if the command prints a line "@@ENERGY_START" and later "@@ENERGY_STOP" (flushed), only the
  energy between them is counted, which leaves out start-up, JIT compilation and file output.
  Otherwise the whole process is measured. The record says which ("window").

The command reports its own work. Its LAST stdout line that parses as a JSON object is merged into
the record. It must contain "events" (reaction firings, the denominator of J/event), and may hold
anything else (method, model, trajectories, threads, end time...).

One JSON record per run is appended to --out (default stage0/results/energy_runs.jsonl).
"""
from __future__ import annotations

import argparse
import ctypes
import datetime as dt
import json
import os
import platform
import subprocess
import sys
import threading
import time
from ctypes import wintypes
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PDH_FMT_DOUBLE, PDH_FMT_NOCAP100 = 0x00000200, 0x00008000
MARK_START, MARK_STOP = "@@ENERGY_START", "@@ENERGY_STOP"


class _Val(ctypes.Structure):
    _fields_ = [("CStatus", wintypes.DWORD), ("doubleValue", ctypes.c_double)]


class Rapl:
    """Cumulative RAPL package energy (J) from the Windows Energy Meter accumulator."""

    PATH = r"\Energy Meter(RAPL_Package0_PKG)\Energy"

    def __init__(self) -> None:
        self.pdh = ctypes.WinDLL("pdh.dll")
        self.q, self.h = wintypes.HANDLE(), wintypes.HANDLE()
        if self.pdh.PdhOpenQueryW(None, 0, ctypes.byref(self.q)) != 0:
            raise RuntimeError("PdhOpenQueryW failed")
        if self.pdh.PdhAddEnglishCounterW(self.q, ctypes.c_wchar_p(self.PATH), 0, ctypes.byref(self.h)) != 0:
            raise RuntimeError(f"cannot add {self.PATH}")
        self._lock = threading.Lock()

    def joules(self) -> float:
        with self._lock:
            if self.pdh.PdhCollectQueryData(self.q) != 0:
                raise RuntimeError("PdhCollectQueryData failed")
            v = _Val()
            rc = self.pdh.PdhGetFormattedCounterValue(self.h, PDH_FMT_DOUBLE | PDH_FMT_NOCAP100, None,
                                                      ctypes.byref(v))
            if rc != 0:
                raise RuntimeError(f"PdhGetFormattedCounterValue failed: 0x{rc & 0xFFFFFFFF:08X}")
            return float(v.doubleValue) * 3.6e-9  # the accumulator counts picowatt-hours (checked against the Power counter)


class Nvml:
    """Cumulative GPU board energy (J) from NVML."""

    def __init__(self) -> None:
        self.lib = ctypes.CDLL("nvml.dll")
        if self.lib.nvmlInit_v2() != 0:
            raise RuntimeError("nvmlInit failed")
        self.h = ctypes.c_void_p()
        if self.lib.nvmlDeviceGetHandleByIndex_v2(0, ctypes.byref(self.h)) != 0:
            raise RuntimeError("no GPU 0")
        self._lock = threading.Lock()

    def joules(self) -> float:
        e = ctypes.c_ulonglong()
        with self._lock:
            if self.lib.nvmlDeviceGetTotalEnergyConsumption(self.h, ctypes.byref(e)) != 0:
                raise RuntimeError("NVML energy counter not supported")
        return e.value * 1e-3

    def temp_c(self) -> int:
        t = ctypes.c_uint()
        self.lib.nvmlDeviceGetTemperature(self.h, 0, ctypes.byref(t))
        return int(t.value)


def _read(meters: dict) -> dict[str, float]:
    return {k: m.joules() for k, m in meters.items()}


def _last_json(text: str) -> dict:
    for line in reversed(text.splitlines()):
        line = line.strip()
        if line.startswith("{") and line.endswith("}"):
            try:
                return json.loads(line)
            except json.JSONDecodeError:
                continue
    return {}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--idle", type=float, default=10.0, help="idle measurement before the run (s)")
    ap.add_argument("--gpu", action="store_true", help="also measure the GPU board (NVML)")
    ap.add_argument("--label", default="")
    ap.add_argument("--out", type=Path, default=ROOT / "stage0" / "results" / "energy_runs.jsonl")
    ap.add_argument("--min-wall", type=float, default=10.0,
                    help="warn if the run is shorter than this (s); the counters update about every 1 ms "
                         "but short runs are dominated by start-up")
    ap.add_argument("--max-idle-w", type=float, default=40.0,
                    help="refuse to run if idle CPU package power exceeds this (W): other work is running")
    ap.add_argument("--force", action="store_true", help="run even if the machine is not idle")
    ap.add_argument("--wait-quiet", type=float, default=0.0,
                    help="keep re-measuring idle for up to this long (s) until it is below --max-idle-w")
    ap.add_argument("--post-idle", type=float, default=5.0,
                    help="idle measurement after the run (s), to catch background bursts")
    ap.add_argument("cmd", nargs=argparse.REMAINDER)
    a = ap.parse_args()
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == "--" else a.cmd
    if not cmd:
        ap.error("no command given")

    meters: dict = {"cpu_pkg": Rapl()}
    nv = None
    if a.gpu:
        nv = Nvml()
        meters["gpu_board"] = nv

    # Idle baseline (repeated until quiet, if --wait-quiet).
    time.sleep(1.0)
    deadline = time.perf_counter() + a.wait_quiet
    while True:
        e0, t0 = _read(meters), time.perf_counter()
        time.sleep(a.idle)
        e1, t1 = _read(meters), time.perf_counter()
        idle_w = {k: (e1[k] - e0[k]) / (t1 - t0) for k in meters}
        if idle_w["cpu_pkg"] <= a.max_idle_w or a.force or time.perf_counter() > deadline:
            break
    if idle_w["cpu_pkg"] > a.max_idle_w and not a.force:
        print(f"[energy] refused: idle CPU package power {idle_w['cpu_pkg']:.1f} W > {a.max_idle_w} W; "
              "something else is running (use --force to measure anyway)", file=sys.stderr)
        return 3

    # 1 s power trace while the command runs.
    trace: list[dict] = []
    stop = threading.Event()

    def sampler() -> None:
        prev, tp = _read(meters), time.perf_counter()
        while not stop.wait(1.0):
            cur, tc = _read(meters), time.perf_counter()
            trace.append({"t": round(tc - ts, 2), **{k: round((cur[k] - prev[k]) / (tc - tp), 2) for k in meters}})
            prev, tp = cur, tc

    temp0 = nv.temp_c() if nv else None
    es, ts = _read(meters), time.perf_counter()
    th = threading.Thread(target=sampler, daemon=True)
    th.start()
    # Stream stdout so the energy markers are timed as they are printed. stderr goes to a file
    # (read after exit) so a chatty program cannot block on a full pipe.
    marks: dict[str, tuple[float, dict]] = {}
    out_lines: list[str] = []
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out.with_suffix(".stderr.tmp"), "w+", encoding="utf-8",
              errors="replace") as errf:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errf, text=True, encoding="utf-8",
                                errors="replace", bufsize=1)
        assert proc.stdout is not None
        for line in proc.stdout:
            s = line.strip()
            if s in (MARK_START, MARK_STOP) and s not in marks:
                marks[s] = (time.perf_counter(), _read(meters))
            out_lines.append(line)
        proc.wait()
        errf.seek(0)
        err_text = errf.read()
    os.remove(a.out.with_suffix(".stderr.tmp"))
    te, ee = time.perf_counter(), _read(meters)
    stop.set()
    th.join()
    out_text = "".join(out_lines)
    window = "process"
    if MARK_START in marks and MARK_STOP in marks:   # measure only between the markers
        (ts, es), (te, ee) = marks[MARK_START], marks[MARK_STOP]
        window = "markers"
    wall = te - ts

    post_w = None
    if a.post_idle > 0:
        time.sleep(1.0)
        p0, tp0 = _read(meters), time.perf_counter()
        time.sleep(a.post_idle)
        p1, tp1 = _read(meters), time.perf_counter()
        post_w = {k: round((p1[k] - p0[k]) / (tp1 - tp0), 3) for k in meters}

    sys.stdout.write(out_text)
    sys.stderr.write(err_text)
    rep = _last_json(out_text)
    rec: dict = {
        "when": dt.datetime.now().isoformat(timespec="seconds"),
        "label": a.label,
        "host": platform.node(),
        "cmd": cmd,
        "returncode": proc.returncode,
        "window": window,
        "wall_s": round(wall, 3),
        "idle_s": round(t1 - t0, 3),
        "idle_w": {k: round(v, 3) for k, v in idle_w.items()},
        "post_idle_w": post_w,
        # a background burst shows up as idle power that changed across the run
        "idle_unsteady": bool(post_w and abs(post_w["cpu_pkg"] - idle_w["cpu_pkg"]) > 10.0),
        "gross_j": {k: round(ee[k] - es[k], 3) for k in meters},
        "net_j": {k: round(ee[k] - es[k] - idle_w[k] * wall, 3) for k in meters},
        "gpu_temp_c": [temp0, nv.temp_c()] if nv else None,
        "trace_w": trace,
        "report": rep,
    }
    ev = rep.get("events")
    if isinstance(ev, (int, float)) and ev > 0:
        rec["events_per_s"] = ev / float(rep.get("sim_wall_s", wall))
        gross = sum(rec["gross_j"].values())
        net = sum(rec["net_j"].values())
        rec["nj_per_event_gross"] = round(gross / ev * 1e9, 3)
        rec["nj_per_event_net"] = round(net / ev * 1e9, 3)
    if wall < a.min_wall:
        print(f"[energy] warning: run lasted {wall:.1f} s (< {a.min_wall} s)", file=sys.stderr)

    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("a", encoding="utf-8") as f:
        f.write(json.dumps(rec) + "\n")
    summary = {k: rec[k] for k in ("label", "returncode", "window", "wall_s", "idle_w", "post_idle_w", "idle_unsteady", "gross_j", "net_j")}
    for k in ("events_per_s", "nj_per_event_gross", "nj_per_event_net"):
        if k in rec:
            summary[k] = rec[k]
    print("[energy] " + json.dumps(summary), file=sys.stderr)
    return proc.returncode


if __name__ == "__main__":
    sys.exit(main())
