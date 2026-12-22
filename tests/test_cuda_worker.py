"""v19 exact CUDA ensembles must remain independent across process reuse."""
import subprocess

import numpy as np
import pytest

from ssafpga import Model, config, cuda_worker as W, engines as E


def decay(times=(1.,)):
    return E.Problem(Model.load(config.ROOT / "stage1/tests/models/decay.net"), 1., times=times)


def test_older_install_uses_double_ir(monkeypatch, tmp_path):
    monkeypatch.setattr(W, "WORKER", tmp_path / "missing")
    e = W.PersistentGpu()
    p = decay()
    assert not e.persistent and not e._old(p)
    c = E.Chunk("dm_gpu", 12, 49, None, [], 0., 0.)
    monkeypatch.setattr(e, "_run_ir", lambda *args: c)
    assert e.run(p, 12, 49).info["persistent"] is False
    assert not e.ready
    e.close()


def test_validate_request_before_launch():
    e = W.PersistentGpu()
    for n, seed, first in [(0, 1, 0), (2**31, 1, 0), (1, -1, 0), (1, 2**64, 0), (1, 1, 10)]:
        with pytest.raises(ValueError):
            e.run(decay(), n, seed, first=first)
    assert not e.ready


@pytest.fixture
def worker():
    with W.PersistentGpu() as engine:
        if not engine.persistent or not E.GPU_IR_EXE.is_file() or engine.eligible(decay()):
            pytest.skip("build the CUDA IR solver and worker on a CUDA host")
        yield engine
    assert not engine.ready


def match(a, b):
    assert a.info["persistent"] and not b.info["persistent"]
    assert a.info["mode"] == b.info["mode"] == "exact"
    assert a.work == b.work and a.mom.n == b.mom.n
    for u, v in zip(a.parts, b.parts, strict=True):
        for name in ("mean", "M2", "M3", "M4"):
            np.testing.assert_array_equal(getattr(u, name), getattr(v, name))


def test_reuse_across_jobs_and_launch_batches(worker, monkeypatch):
    p = decay((0., .3, 1.))
    monkeypatch.setenv("SSA_IR_TAU", ".03 0")
    monkeypatch.setenv("SSA_IR_SPLIT", ".1")
    worker.prepare(p)
    proc = worker._proc
    once = W.PersistentGpu(persistent=False)
    for n, seed in ((67, 5), (65539, 2**64 - 1), (1, 0), (67, 5)):
        worker.prepare(p)
        match(worker.run(p, n, seed), once.run(p, n, seed))
        assert worker._proc is proc and worker.ready
    worker.close()
    assert proc.poll() == 0
    worker.close()


def test_model_change_and_abort(worker):
    p = decay()
    worker.prepare(p)
    proc = worker._proc
    p.ir.reactions[0].prop.c = .2
    match(worker.run(p, 256, 42), W.PersistentGpu(False).run(p, 256, 42))
    assert proc.poll() == 0 and worker._proc is not proc
    with pytest.raises(subprocess.TimeoutExpired):
        worker.run(p, 100000, 1, timeout=0.)
    assert not worker.ready
    assert worker.run(p, 5, 2).mom.n == 5
