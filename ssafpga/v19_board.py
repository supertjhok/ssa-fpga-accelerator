"""Count-preserving exact 10G schedules. Only dispatch may change images."""
from __future__ import annotations

import math
import subprocess
from time import perf_counter

import numpy as np

from . import ddr, engines as E, images, net, resident, v19_cost, w7
from .moments import Moments
from ssa_model.lane_b import MAX_COUNT


class ExactBoard(E.Engine):
    name, device, uses_streams = "board_b", "board", True
    method = "W7 shared-bound RSSA over 10G"
    supports = E.BoardB.supports
    fixed_s = 0.

    def __init__(self, allow=True):
        self.allow = allow
        self.policy, self.reuse = "loaded", 1
        self.load_s = 0.
        self.choices = []
        self.width = 1
        self.link = self.problem = self.program = self.lane = self.variant = self.image_id = None

    def close(self):
        if self.link is not None:
            self.link.close()
        self.link = self.problem = self.program = self.lane = self.variant = self.image_id = None

    def probe(self, p, counts, *, scheduled=None):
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
            if variant in images.AUTO_DDR_IMAGES:
                ddr.require_idle(self.link, variant)
            elif variant in resident.DIRECT or variant in resident.ARRAYS:
                resident.verify_idle(self.link, variant)
            else:
                raise ValueError("unrecognized or unsupported live 10G server")
            if (live["lanes"], live["M"], live["N"]) != resident.geometry(variant):
                raise ValueError("wrong live lane geometry")
            self.loaded = variant
            events, _ = v19_cost._work(p, {}, None)
            self.choices, direct = resident.options(p, counts, variant, self.policy, self.reuse, events, scheduled=scheduled)
            if not self.choices:
                raise ValueError("no compatible image for the model and exact batch sizes")
            variant = self.choices[0]["image"]
            if variant != self.loaded and E.foreign_board_tools():
                raise ValueError("cannot switch while board tools are in use")
            self.width = resident.geometry(variant)[0]
            self.name = "board" if variant in resident.DIRECT else "board_b"
            self.method = ("Design A direct SSA, fresh streams over 10G" if self.name == "board"
                           else type(self).method)
            if self.problem is not p or self.variant != variant:
                if self.name == "board":
                    self.lane, self.program = direct, {}
                else:
                    backend.variant = variant
                    self.lane = backend.compile(p)
                    self.program = backend.program
            self.image_id, self.variant = images.RELEASES[variant], variant
            self.link.tries = 8
            self.problem = p
        except (net.NetError, ValueError, OverflowError, OSError) as exc:
            self.close()
            return str(exc) or "10G board unavailable"
        return None

    def prepare(self, p, threads=20):
        if self.link is None or self.problem is not p:
            raise RuntimeError("probe this board problem and batch schedule before preparing")
        if self.loaded != self.variant:
            self.load_s = resident.switch(self.link, self.loaded, self.variant)
            self.loaded = self.variant
        if self.variant in images.AUTO_DDR_IMAGES and self.program is None:
            self.program = ddr.compile_model(p, p.T, variant=self.variant, lane=self.lane)

    def run(self, p, n, seed, first=0, threads=20, timeout=None):
        first = 0 if first is None else first
        if (type(n) is not int or n < 1 or type(first) is not int or not 0 <= first <= 2**64-n
                or type(seed) is not int or not 0 <= seed < 2**64):
            raise ValueError("expected positive batch and valid unsigned 64-bit seed and stream range")
        t0 = perf_counter()
        if self.variant in (*resident.DIRECT, *resident.ARRAYS) and n % 64:
            raise ValueError("resident schedules require whole 64-slot groups")
        self.prepare(p, threads)
        info = dict(path="10G", programmed=bool(self.load_s), load_s=self.load_s, streams=n, image_id=self.image_id,
                    events=0, jobs=0, retries=0, active_lanes=[])
        self.load_s = 0.
        execute = self._ddr if self.variant in images.AUTO_DDR_IMAGES else self._resident
        parts = execute(p, n, seed, first, t0, timeout, info)
        if sum(m.n for m in parts) != n:
            raise net.NetError("wrong trajectory count for exact board batch")
        return E.Chunk(self.name, n, seed, first, parts, float(info["events"]), perf_counter()-t0, info)

    def _resident(self, p, n, seed, first, t0, timeout, info):
        direct = self.name == "board"
        info.update(selector="direct" if direct else "resident", run_s=0., job_s=0., last_slots=64,
                    repair="fpga", candidates=0, fresh_streams=True)
        parts = [Moments.empty(p.N) for _ in range(E.BATCHES)]
        for offset in range(0, n, 64*self.width):
            left = None if timeout is None else timeout - (perf_counter()-t0)
            if left is not None and left <= 0:
                raise subprocess.TimeoutExpired(self.name, timeout)
            active = min(self.width, (n-offset)//64)
            if direct:
                live = resident.verify_idle(self.link, self.variant)
                result, batch = resident.direct_job(self.link, self.lane, live, p.T, seed, first+offset,
                                                    active, left, self.program)
                row = dict(events=result.events, candidates=result.events, run_s=result.drain_s,
                           job_s=result.job_s, udp=result.udp)
            else:
                width, private, variant = resident.ARRAYS[self.variant]
                row, values = w7.run_array(self.link, self.lane, seed, first+offset, active,
                                           width=width, private=private, variant=variant)
                x = np.asarray(values)
                if (x.shape != (active*64*p.N,) or x.dtype.kind not in "iu"
                        or x.min() < 0 or x.max() > MAX_COUNT or not 0 <= row["events"] <= row["candidates"]):
                    raise net.NetError("invalid resident W7 results")
                x = x.reshape(-1, p.N)
                batch = [Moments.from_samples(x[i::E.BATCHES]) for i in range(E.BATCHES)]
            parts = [a.merge(b) for a, b in zip(parts, batch, strict=True)]
            info["jobs"] += 1
            info["active_lanes"].append(active)
            info["retries"] += row["udp"]["retries"]
            for key in ("events", "candidates", "run_s", "job_s"):
                info[key] += row[key]
        info["drain_s"] = info["run_s"]
        return parts

    def _ddr(self, p, n, seed, first, t0, timeout, info):
        from . import w7_refine
        refinement = w7_refine.begin(self, p, n, self.reuse)
        telemetry = w7_refine.Counters()
        info.update(selector="DDR", proposals="fpga", repair="fpga", upload_s=0.,
                    cache=self.program.cache_status, warm_tables=0, recalibrations=0,
                    run_s=0., hits=0, misses=0, candidates=0, last_slots=(n-1)%16+1)
        # Preserve the ordinary board_b interleaved groups without collecting
        # an unbounded number of full population vectors on the host.
        k = min(n, E.BATCHES)
        parts = [Moments.empty(p.N) for _ in range(k)]
        samples = np.empty((min(n, 1024), p.N))
        pending = []
        for offset in range(0, n, 16):
            if timeout is not None and perf_counter() - t0 >= timeout:
                raise subprocess.TimeoutExpired(self.name, timeout)
            slots = min(16, n-offset)
            if not pending:
                try:
                    pending = ddr.run_groups(self.link, self.program, seed, n-offset, first=first+offset)
                except ddr.StaleModel:
                    # Explicit ticket rejection happens before starting a stream.
                    # All other errors, including lost acknowledgements, propagate.
                    stage = ddr.upload(self.link, self.program)
                    info["upload_s"] += stage["wall_s"]
                    info["retries"] += stage["retries"]
                    pending = ddr.run_groups(self.link, self.program, seed, n-offset, first=first+offset)
            row, counts = pending.pop(0)
            if refinement is not None or "repair_cycles" in row:
                telemetry.add(row)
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
            if "bounds" in row:
                info["bounds"] = row["bounds"]
                for field in ("barriers", "scans", "updates", "patches", "repair_s"):
                    info[field] = info.get(field, 0) + row.get(field, 0)
            info["requests"] = info.get("requests", 0) + row.get("request", 1)
            info["datagrams"] = info.get("datagrams", 0) + row["udp"].get("requests", 0)
            info["result_words"] = info.get("result_words", 0) + row.get("result_words", 0)
            info["jobs"] += 1
            info["active_lanes"].append(1)
            info["pins"] = row["pins"]
            info["warm_tables"] += int(row.get("warm_tables", 0))
            info["recalibrations"] += int(row.get("recalibrated", 0))
            info["retries"] += row["udp"]["retries"]
            for key in ("events", "run_s", "hits", "misses", "candidates"):
                info[key] += row[key]
        w7_refine.finish(self, refinement, info, telemetry)
        return parts
