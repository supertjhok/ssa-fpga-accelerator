"""Opt-in CUDA conditional MFK–SSA prototype with independent exact validation."""
import operator
import time

from . import engines as E
from .cuda_worker import Worker, _device_error
from .mfk_hybrid import _linear, eligible

WORKER = E.GPU_IR_EXE.with_name("ssa_mfk.exe")


def model_error(p):
    reason = eligible(p)
    if reason:
        return reason
    if p.N > 16 or p.M > 32 or len(p.times) > 128:
        return "CUDA MFK supports up to 16 species, 32 reactions and 128 times"
    if max(p.network.x0) > 100_000_000 or any(
            abs(d) > 100_000_000 for r in p.network.reactions for d in r.net().values()):
        return "CUDA MFK counts and stoichiometry limited to 100000000"


def _encode(p):
    active = [r for r in p.network.reactions if r.c and r.net()]
    rows = [[p.N, len(active), len(p.times)], list(map(int, p.network.x0)), list(map(float, p.times))]
    for r in active:
        inputs = [i for i, count in r.reactants.items() for _ in range(count)]
        dst = next(iter(r.products), -1) if _linear(r) else -2
        delta = r.net()
        rows.append([float(r.c), *(inputs + [-1, -1])[:2], dst, *(delta.get(i, 0) for i in range(p.N))])
    return "\n".join(" ".join(map(str, row)) for row in rows) + "\n"


class CudaMfk(Worker, E.MfkSsa):
    device = "gpu"
    method = "adaptive conditional MFK and SSA, CUDA prototype"

    def __init__(self):
        super().__init__(WORKER, "@@SSA_MFK_WORKER 1")

    def eligible(self, p):
        reason = model_error(p)
        if reason:
            return reason
        if not self.executable.is_file():
            return "build the CUDA MFK worker with stage0/cuda/build.bat"
        return _device_error()

    def prepare(self, p, threads=20):
        with self._lock:
            cache = getattr(p, "_session_cache", {})
            if "cuda_mfk_model" not in cache:
                reason = self.eligible(p)
                if reason:
                    raise ValueError(reason)
                cache["cuda_mfk_model"] = _encode(p)
            self._start((cache["cuda_mfk_model"], float(p.T)))

    def run(self, p, n, seed, first=None, threads=20, timeout=None):
        n, seed = operator.index(n), operator.index(seed)
        offset = 0 if first is None else operator.index(first)
        if not (0 < n < 2**31 and 0 <= seed < 2**64 and 0 <= offset <= 2**64 - n):
            raise ValueError("invalid CUDA MFK count, seed or stream range")
        with self._lock:
            start = time.perf_counter()
            self.prepare(p, threads)
            try:
                d = self._request(f"{n} {seed} {offset}", start, timeout)
                parts = E._parts(d)
                if (d["mode"] != self.name or d["seed"] != seed or d["first"] != offset
                        or d["trajectories"] != n or sum(q.n for q in parts) != n
                        or d["grid"] != len(p.times) or d["values"] != len(p.values)):
                    raise RuntimeError("CUDA MFK worker returned an incompatible ensemble")
                info = {k: v for k, v in d.items() if not isinstance(v, (list, dict))}
                info.update(device=self.device, persistent=True, numerical_fallbacks=0,
                            unit="MFK steps + SSA events")
                work = d["mfk_steps"] + d["ssa_events"]
                return E.Chunk(self.name, n, seed, first, parts, work, time.perf_counter() - start, info)
            except BaseException:
                self.close()
                raise
