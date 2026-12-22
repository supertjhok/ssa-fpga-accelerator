"""Production scheduling and cleanup with isolated logs and deterministic backends."""
from pathlib import Path

import numpy as np
import pytest

from ssafpga import Preferences, Session, StopRule, cuda_worker, engines, supervise
from ssafpga.moments import Moments

MODEL = Path(__file__).resolve().parents[1] / "study/v19_competition.net"


@pytest.fixture
def fake(monkeypatch, tmp_path):
    monkeypatch.setattr(supervise, "LOG", tmp_path / "log.jsonl")
    monkeypatch.setattr(engines, "STUDY", tmp_path)
    (tmp_path / "hybrid.exe").touch()
    calls = []

    def simulate(self, p, n, seed, first=None, **kw):
        calls.append((self.name, n, seed, first))
        value = {"mfk_ssa": 1., "rssa_cpu": 2., "dm_gpu": 3.}[self.name]
        stats = Moments.from_samples(np.full((n, len(p.values) * len(p.times)), value))
        return engines.Chunk(self.name, n, seed, first, [stats], n, .03, dict(persistent=True))

    class CUDA(engines.DmGpu):
        ready = False

        def __init__(self, persistent):
            self.persistent = persistent

        def eligible(self, p):
            return None

        def prepare(self, p, threads):
            self.ready = True

        def close(self):
            self.ready = False

        run = simulate

    monkeypatch.setattr(cuda_worker, "PersistentGpu", CUDA)
    monkeypatch.setattr(engines.MfkSsa, "run", simulate)
    monkeypatch.setattr(engines.RssaCpu, "run", simulate)
    monkeypatch.setattr(supervise, "_pilot", lambda e, *a, **kw:
                        (supervise.Rate(e.name, "cpu", 1000., 0., None, "test"), []))
    return calls


def test_gpu_stopping_session(fake):
    prefs = Preferences(devices=("gpu",), stopping=StopRule(.01, batch=32),
                        n=75, outputs=("A",), metering="off")
    with Session(MODEL, 1., prefs, times=(.25, 1.)) as s:
        plan = s.run(plan_only=True)
        assert not fake and plan.plan.time_s > 0
        a = s.run(23)
        worker = s._problem._session_cache["v19_devices"].gpu
        assert worker.ready
        b = s.run(23)
        assert s._problem._session_cache["v19_devices"].gpu is worker
        assert b.plan.time_s < a.plan.time_s
        np.testing.assert_array_equal(a.stats["mean"], [3., 3.])
        assert a.n == b.n == 75
        assert fake[:3] == fake[3:] and [c[1] for c in fake[:3]] == [32, 32, 11]
        assert len({c[2] for c in fake}) == 3
    assert not worker.ready
    with pytest.raises(RuntimeError, match="closed"):
        s.run()


def test_fallback_restarts_only_if_switching(fake):
    prefs = Preferences(devices=("cpu", "gpu"), weight=0., n=4096, order=2,
                        mfk_ssa=True, accuracy=.20, metering="off")
    with Session(MODEL, 1., prefs) as s:
        r = s.run(23)
    assert r.plan.check == "rssa_cpu" and r.bias_check["fallback_engine"] == "dm_gpu"
    assert r.bias_check["fallback_used"] and r.n == 4096
    assert [c["engine"] for c in r.chunks] == ["dm_gpu"]
    assert fake[-1][1] == r.n and fake[-2][2] != fake[-1][2]
    np.testing.assert_array_equal(r.stats["mean"], [3., 3., 3.])
    prefs.devices = ("cpu",)
    with Session(MODEL, 1., prefs) as s:
        r = s.run(23)
    assert r.bias_check["fallback_engine"] == "rssa_cpu"
    assert sum(c["n"] for c in r.chunks) == 4096 and len(r.chunks) == 2
    assert fake[-2][2] != fake[-1][2]
    np.testing.assert_array_equal(r.stats["mean"], [2., 2., 2.])


def test_reject_malformed_gpu_batch(fake, monkeypatch):
    def bad(self, p, n, seed, **kw):
        return engines.Chunk(self.name, n+1, seed, None, [], 0., .01)
    monkeypatch.setattr(cuda_worker.PersistentGpu, "run", bad)
    with Session(MODEL, 1., Preferences(devices=("gpu",), stopping=StopRule(.1), n=10, metering="off")) as s:
        with pytest.raises(RuntimeError, match="invalid exact batch"):
            s.run()
