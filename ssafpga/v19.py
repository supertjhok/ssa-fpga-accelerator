"""Single-backend, predeclared exact batches for v19 stopping and validation."""
from __future__ import annotations

import math

import numpy as np

from . import v19_cost


class Devices:
    """Own reusable resources for one immutable problem, scoped to a run or Session."""

    def __init__(self):
        self.gpu = self.board = None
        self.warm = set()

    def close(self):
        try:
            if self.gpu is not None:
                self.gpu.close()
        finally:
            if self.board is not None:
                self.board.close()
            self.gpu = self.board = None
            self.warm.clear()


class ExactJobs:
    """Choose a backend before observing results. Do not pad or combine exact samples."""

    def __init__(self, devices, engines, p, prefs, prof, learned, allow_board, n, targets):
        self.devices, self.engines = devices, engines
        self.p, self.prefs, self.prof = p, prefs, prof
        self.learned = learned
        self.names = [x for x in ("rssa_cpu", "ir_ref") if x in prof["eligible"]]
        self.batches = [t - s for t, s in zip(targets, [0] + targets)]
        self.first = self.look = 0
        self.persistent = False
        self.board_id, self.lanes = None, 1
        if "gpu" in prefs.devices:
            from .cuda_worker import PersistentGpu
            if devices.gpu is None:
                devices.gpu = PersistentGpu(persistent=prefs.persistent_cuda)
            e = devices.gpu
            why = e.capable(p) or e.eligible(p)
            self._register(e, why)
            self.persistent = e.persistent and not why
            if not e.ready:
                devices.warm.discard(e.name)
        if allow_board and "board" in prefs.devices:
            from .v19_board import ExactBoard
            if devices.board is None:
                devices.board = ExactBoard()
            e = devices.board
            e.policy, e.reuse = prefs.board_image, prefs.board_runs
            previous = e.image_id
            counts = self.batches.copy()
            if prefs.mfk_ssa:
                # A two-stage check can fall back after either look.
                counts.extend([n] + [n-t for t in targets if n > t])
            why = e.probe(p, counts, scheduled=self.batches)
            if why or e.image_id != previous or e.loaded != e.variant:
                devices.warm.discard(e.name)
            if not why:
                self.board_id, self.lanes = e.image_id, e.width
                prof["board_images"] = e.choices
            self._register(e, why)

    def _register(self, engine, why):
        if why:
            self.prof["excluded"][engine.name] = why
        else:
            self.names.append(engine.name)
            self.prof["eligible"][engine.name] = engine.method
            self.engines[engine.name] = engine

    def rank(self, batches, **extra):
        return v19_cost.rank(self.p, self.prefs, self.names, batches, learned=self.learned,
                             persistent=self.persistent, warm=self.devices.warm, board_image_id=self.board_id,
                             lanes=self.lanes, board_choice=self.prof.get("board_images", [None])[0], **extra)

    def prepare(self, name):
        self.engines[name].prepare(self.p, self.prefs.threads)
        if name != "dm_gpu" or self.persistent:
            self.devices.warm.add(name)

    def batch(self, name, n, seed):
        e = self.engines[name]
        # Each host/Philox call gets its own seed. The RSSA executable
        # multiplies by 1,000,003 before adding k, separating starts by
        # more than 2**31. FPGA calls instead use disjoint jump ranges.
        index = self.look + int(self.prefs.mfk_ssa)
        cseed = seed if e.uses_streams else seed * 1_000_003 + index * 7919 + 1
        c = e.run(self.p, n, cseed, first=self.first if e.uses_streams else None, threads=self.prefs.threads)
        if e.device == "cpu":
            c.info.update(threads=self.prefs.threads, of_threads=self.prefs.threads)
        cells = len(self.p.values) * len(self.p.times)
        if (c.engine != name or c.n != n or c.seed != cseed or (e.uses_streams and c.first != self.first)
                or not c.parts or sum(q.n for q in c.parts) != n
                or not math.isfinite(c.work) or c.work < 0 or c.info.get("flagged") or c.info.get("unbounded")
                or any(q.n <= 0 or q.mean.shape != (cells,) or
                       not all(np.isfinite(v).all() for v in (q.mean, q.M2, q.M3, q.M4)) for q in c.parts)):
            raise RuntimeError(f"{name} returned invalid exact batch, expected {n} paths and {cells} cells")
        self.first += n
        self.look += 1
        return c
