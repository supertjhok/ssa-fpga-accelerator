"""Exact, count-preserving v19 batches on an already running 10G server.

No bitstream switches or JTAG fallback. Probe a complete schedule before
sampling and use non-overlapping xoroshiro stream ranges for every batch.
"""
from __future__ import annotations

import math
import subprocess
from time import perf_counter

import numpy as np

from . import ddr, engines as E, images, net, w7
from .moments import Moments
from ssa_model.lane_b import MAX_COUNT


class ExactBoard(E.Engine):
    name, device, uses_streams = "board_b", "board", True
    method = "W7 shared-bound RSSA over 10G"
    supports = E.BoardB.supports
    fixed_s = 0.

    def __init__(self, allow=True):
        self.allow = allow
        self.width = 1
        self.link = self.problem = self.program = self.lane = self.variant = self.image_id = None

    def close(self):
        if self.link is not None:
            self.link.close()
        self.link = self.problem = self.program = self.lane = self.variant = self.image_id = None

    def probe(self, p, counts):
        """Return a refusal reason or None. Counts are increments, not cumulative targets."""
        if p is not self.problem:
            self.close()
        counts = tuple(counts)
        if not self.allow:
            self.close()
            return "board disabled"
        if not counts or any(type(n) is not int or n < 1 for n in counts):
            self.close()
            return "positive integer batch sizes required"
        if p.lattice or not p.plain or p.features - E.BoardB.supports:
            return "board batches require plain nonspatial mass action"
        if not 0 < p.T < 2**60 or not all(math.isfinite(t) for t in p.times):
            return "invalid board time range"
        backend = E.BoardB()
        reason = backend.capable(p)
        if reason:
            return reason
        try:
            if self.link is None:
                self.link = net.Link(timeout=.2, tries=2)
            self.link.tries = 2
            live = self.link.info()
            variant = next((k for k, v in images.RELEASES.items() if v == live["image_id"]), None)
            if variant not in images.AUTO_DDR_IMAGES:
                raise ValueError("v19 requires a live W7 DDR v13+ server. Direct-lane refills do not supply "
                                 "one fresh stream per trajectory")
            ddr.require_idle(self.link, variant)
            if p.M > w7.ddr_limit(variant):
                raise ValueError("model too large for the loaded DDR image")
            # Session problems are immutable. Recheck the server every call
            # but reuse its compiled model until the problem or image changes.
            if self.problem is not p or self.variant != variant:
                backend.variant = variant
                self.lane = backend.compile(p)
                self.program = backend.program
            self.image_id, self.variant = live["image_id"], variant
            self.link.tries = 8
            self.problem = p
        except (net.NetError, ValueError, OverflowError, OSError) as exc:
            self.close()
            return str(exc) or "10G board unavailable"
        return None

    def prepare(self, p, threads=20):
        if self.link is None or self.problem is not p:
            raise RuntimeError("probe this board problem and batch schedule before preparing")
        if self.program is None:
            self.program = ddr.compile_model(p, p.T, variant=self.variant, lane=self.lane)

    def run(self, p, n, seed, first=0, threads=20, timeout=None):
        first = 0 if first is None else first
        if (type(n) is not int or n < 1 or type(first) is not int or not 0 <= first <= 2**64-n
                or type(seed) is not int or not 0 <= seed < 2**64):
            raise ValueError("expected positive batch and valid unsigned 64-bit seed and stream range")
        t0 = perf_counter()
        self.prepare(p, threads)
        info = dict(path="10G", programmed=False, streams=n, image_id=self.image_id,
                    events=0, jobs=0, retries=0, active_lanes=[])
        parts = self._ddr(p, n, seed, first, t0, timeout, info)
        if sum(m.n for m in parts) != n:
            raise net.NetError("wrong trajectory count for exact board batch")
        return E.Chunk(self.name, n, seed, first, parts, float(info["events"]), perf_counter()-t0, info)

    def _ddr(self, p, n, seed, first, t0, timeout, info):
        info.update(selector="DDR", proposals="fpga", repair="fpga", upload_s=0.,
                    cache=self.program.cache_status, warm_tables=0, recalibrations=0,
                    run_s=0., hits=0, misses=0, candidates=0, last_slots=(n-1)%16+1)
        # Preserve the ordinary board_b interleaved groups without collecting
        # an unbounded number of 2048-species population vectors on the host.
        k = min(n, E.BATCHES)
        parts = [Moments.empty(p.N) for _ in range(k)]
        samples = np.empty((min(n, 1024), p.N))
        for offset in range(0, n, 16):
            if timeout is not None and perf_counter() - t0 >= timeout:
                raise subprocess.TimeoutExpired(self.name, timeout)
            slots = min(16, n-offset)
            try:
                row, counts = ddr.run(self.link, self.program, seed, slots, first=first+offset)
            except ddr.StaleModel:
                # Explicit ticket rejection happens before starting a stream.
                # All other errors, including lost acknowledgements, propagate.
                stage = ddr.upload(self.link, self.program)
                info["upload_s"] += stage["wall_s"]
                info["retries"] += stage["retries"]
                row, counts = ddr.run(self.link, self.program, seed, slots, first=first+offset)
            x = np.asarray(counts)
            if (x.shape != (slots*p.N,) or x.dtype.kind not in "iu" or x.min() < 0
                    or x.max() > MAX_COUNT or not 0 <= row["events"] <= row["candidates"]):
                raise net.NetError("invalid W7 populations or event count")
            start = offset % len(samples)
            end = start + slots
            samples[start:end] = x.reshape(slots, p.N)
            if end == len(samples) or offset + slots == n:
                for j in range(min(k, end)):
                    parts[j] = parts[j].merge(Moments.from_samples(samples[j:end:k]))
            info["jobs"] += 1
            info["active_lanes"].append(1)
            info["pins"] = row["pins"]
            info["warm_tables"] += int(row.get("warm_tables", 0))
            info["recalibrations"] += int(row.get("recalibrated", 0))
            info["retries"] += row["udp"]["retries"]
            for key in ("events", "run_s", "hits", "misses", "candidates"):
                info[key] += row[key]
        return parts
