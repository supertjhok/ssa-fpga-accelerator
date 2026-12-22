"""Reusable double-precision CUDA direct-method engine for v19.

One process owns one model and observation grid. Each request reinitializes
the trajectories and starts a fresh Philox ensemble with the supplied seed.
"""
from __future__ import annotations

import ctypes
from functools import lru_cache
import json
import operator
import os
from pathlib import Path
import queue
import subprocess
import threading
import time
import weakref

from . import engines as E
from .model import _ir

WORKER = E.GPU_IR_EXE.with_name("ssa_ir_worker.exe")


@lru_cache(maxsize=1)
def _device_error():
    """Query the driver without creating a competing parent CUDA context."""
    try:
        driver = ctypes.WinDLL("nvcuda.dll") if os.name == "nt" else ctypes.CDLL("libcuda.so.1")
        count = ctypes.c_int()
        if driver.cuInit(0) or driver.cuDeviceGetCount(ctypes.byref(count)) or not count.value:
            return "no available CUDA device"
    except (OSError, AttributeError):
        return "CUDA driver unavailable"
    return None


def _read(stream, replies):
    try:
        for line in stream:
            replies.put(line.rstrip())
    finally:
        replies.put(None)


def _stop(proc, reader):
    # Closing stdin signals graceful shutdown when the worker is idle.
    try:
        proc.stdin.close()
    except OSError:
        pass
    try:
        proc.wait(timeout=2.)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.wait()
    reader.join()
    proc.stdout.close()


class Worker:
    """Serialized line protocol, lifetime and timeout handling for CUDA processes."""

    def __init__(self, executable, banner):
        self.executable, self.banner = executable, banner
        self._lock = threading.RLock()
        self._proc = self._key = self._cleanup = None

    @property
    def ready(self):
        return self._proc is not None and self._proc.poll() is None

    def close(self):
        with self._lock:
            if self._cleanup is not None:
                self._cleanup()
                self._proc = self._key = self._cleanup = None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def _receive(self, timeout):
        try:
            line = self._replies.get(timeout=timeout)
        except queue.Empty:
            self._proc.kill()
            raise subprocess.TimeoutExpired(str(self.executable), timeout) from None
        if line is None:
            raise RuntimeError("CUDA worker exited before replying")
        return line

    def _start(self, key):
        if self.ready and self._key == key:
            return
        self.close()
        env = E._env()
        for name in ("SSA_IR_SPLIT", "SSA_IR_SPLIT_LEVELS", "SSA_IR_TAU", "SSA_IR_TWIN"):
            env.pop(name, None)
        path = Path(E._tmp(key[0]))
        try:
            self._proc = proc = subprocess.Popen(
                [str(self.executable), str(path), repr(key[1])], env=env,
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                encoding="utf-8", errors="replace", creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            self._replies = queue.Queue()
            reader = threading.Thread(target=_read, args=(proc.stdout, self._replies), daemon=True)
            reader.start()
            self._cleanup = weakref.finalize(self, _stop, proc, reader)
            message = self._receive(60.)
            if message != self.banner:
                raise RuntimeError("CUDA worker startup failed: " + message[:500])
            self._key = key
        except BaseException:
            self.close()
            raise
        finally:
            path.unlink(missing_ok=True)

    def _request(self, request, start, timeout):
        self._proc.stdin.write(request + "\n")
        self._proc.stdin.flush()
        while True:
            left = None if timeout is None else max(0., timeout - (time.perf_counter() - start))
            line = self._receive(left)
            if line.startswith("{"):
                break
            if not line.startswith(("@@ENERGY_", "batch at ")):
                raise RuntimeError("CUDA worker failed: " + line[:500])
        return json.loads(line)


class PersistentGpu(Worker, E.DmGpu):
    """Exact CUDA IR for both terminal and time-grid results.

    Fall back to the one-shot double solver on an older installation.
    Failures after submitting work are propagated, never replayed.
    """
    method = "direct method, CUDA (float64 IR)"

    def __init__(self, persistent=True):
        self.persistent = bool(persistent and WORKER.is_file())
        super().__init__(WORKER, "@@SSA_IR_WORKER 1")

    @staticmethod
    def _old(p):
        return False

    def capable(self, p):
        if p.ir is None:
            return "CUDA IR requires a model IR"
        return super().capable(p)

    def eligible(self, p):
        if p.M > 5000:
            return "more than 5000 reactions"
        if not self.persistent and not E.GPU_IR_EXE.is_file():
            return "build the CUDA IR solver with stage0/cuda/build.bat"
        return _device_error()

    def prepare(self, p, threads=20):
        if not self.persistent:
            return
        with self._lock:
            # Only Session promises an immutable snapshot. Direct callers
            # can change rates or times between requests on the same Problem.
            cache = getattr(p, "_session_cache", {})
            if "cuda_ir" not in cache:
                cache["cuda_ir"] = _ir.to_text(p.ir, p.times)
            key = (cache["cuda_ir"], float(p.T))
            self._start(key)

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        n, seed = operator.index(n), operator.index(seed)
        if not 1 <= n < 2**31 or not 0 <= seed < 2**64 or first not in (None, 0):
            raise ValueError("CUDA requires a positive signed 32-bit count, 64-bit seed and no stream offset")
        if not self.persistent:
            c = self._run_ir(p, n, seed, timeout)
            c.info["persistent"] = False
            return c
        with self._lock:
            start = time.perf_counter()
            self.prepare(p, threads)
            try:
                d = self._request(f"{n} {seed}", start, timeout)
                parts = E._parts(d)
                if (d["mode"] != "exact" or d["unbounded"] or d["seed"] != seed
                        or d["trajectories"] != n or sum(q.n for q in parts) != n
                        or d["grid"] != len(p.times) or d["values"] != len(p.values)):
                    raise RuntimeError("CUDA worker returned an incompatible ensemble")
                info = {k: v for k, v in d.items() if not isinstance(v, (list, dict))}
                info["persistent"] = True
                return E.Chunk(self.name, n, seed, None, parts, self._gpu_work(d),
                               time.perf_counter()-start, info)
            except BaseException:
                self.close()
                raise
