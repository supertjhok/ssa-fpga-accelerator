"""Optional real-device checks and hardware-independent CUDA MFK constraints."""
import math
import subprocess

import numpy as np
import pytest

from ssafpga import Model, Preferences, Session, cuda_mfk as G, supervise
from ssafpga.engines import Problem
from ssafpga.model import bngnet
from study.v19_supervisor import competition


def problem(x, channels, times=(1.,)):
    rs = [bngnet.Reaction(r, s, k, k, str(k)) for r, s, k in channels]
    nw = bngnet.Network("test", [f"S{i}" for i in range(len(x))], x, rs, {})
    return Problem(Model(nw, None), times[-1], times=times)


def test_constraints_before_device():
    r = ({0: 1}, {}, 1.)
    for p in (problem([1]*17, [r]), problem([1], [r]*33),
              problem([1], [r], (1.,)*129), problem([100_000_001], [r])):
        assert "CUDA MFK" in G.model_error(p)
    with G.CudaMfk() as w:
        for n, seed, first in ((0, 1, 0), (1, -1, 0), (2, 1, 2**64-1), (1, 1, -1)):
            with pytest.raises(ValueError):
                w.run(p, n, seed, first)
        assert not w.ready


@pytest.fixture
def gpu():
    with G.CudaMfk() as w:
        reason = w.eligible(Problem(competition(128), 1.))
        if reason:
            pytest.skip(reason)
        yield w
    assert not w.ready


def test_fast_integer_laws_and_shared_destination(gpu):
    p = problem([1000, 400, 0], [({0: 1}, {2: 1}, math.log(4)),
                               ({1: 1}, {2: 1}, math.log(2)), ({}, {2: 1}, 200.)])
    c = gpu.run(p, 65539, 42)
    assert c.info["max_fast_channels"] == 3 and c.info["ssa_events"] == 0
    assert c.info["mfk_steps"] == c.n
    assert round(c.mom.mean[2] * c.n) == c.info["represented_events"]
    var = np.array([187.5, 100, 487.5])
    assert np.all(abs(c.mom.mean - [250, 200, 1150]) <= 5 * np.sqrt(var / c.n))
    np.testing.assert_allclose(c.mom.var, var, rtol=.04)


def test_grid_stream_offsets_and_repartition(gpu):
    p = Problem(competition(128), 1., times=(0., .4, .4, 1.))
    c = gpu.run(p, 8192, 23)
    proc = gpu._proc
    assert c.info["mixed_steps"] and c.info["repartitions"] and c.info["ssa_only_windows"]
    assert c.info["step_halvings"] and c.info["ssa_events"]
    x = c.mom.mean.reshape(-1, 3)
    np.testing.assert_array_equal(x[1], x[2])
    np.testing.assert_allclose(x @ [1, 1, 2], 128.)
    assert round(c.n * sum(x[-1, 1:])) == c.info["represented_events"]
    a = gpu.run(p, 333, 23).mom.merge(gpu.run(p, c.n - 333, 23, first=333).mom)
    assert gpu._proc is proc
    for field in ("mean", "M2", "M3", "M4"):
        np.testing.assert_allclose(getattr(a, field), getattr(c.mom, field), rtol=1e-9, atol=1e-9)


def test_rejected_chain_stays_slow_and_small_pool_runs_ssa(gpu):
    p = problem([1000, 1000], [({0: 1}, {1: 1}, 1.), ({1: 1}, {}, .1)])
    c = gpu.run(p, 1024, 7)
    assert c.info["max_fast_channels"] == 1 and c.info["ssa_events"] > 0
    p = problem([10], [({0: 1}, {}, math.log(2))])
    c = gpu.run(p, 8192, 7)
    assert c.info["mfk_steps"] == 0 and c.work == c.info["ssa_events"]
    np.testing.assert_allclose(c.mom.mean, [5.], atol=.1)
    np.testing.assert_allclose(c.mom.var, [2.5], atol=.15)


def test_worker_failure_and_restart(gpu):
    p = problem([100_000_000], [({}, {0: 1}, 1000.)])
    with pytest.raises(RuntimeError, match="work limits"):
        gpu.run(p, 4, 1)
    assert not gpu.ready
    p = Problem(competition(128), 1.)
    with pytest.raises(subprocess.TimeoutExpired):
        gpu.run(p, 100000, 1, timeout=0.)
    assert not gpu.ready
    assert gpu.run(p, 100, 1).mom.n == 100


@pytest.mark.parametrize("accuracy,n,expected", [(.4, 4096, "pass"), (.001, 64, "unresolved")])
def test_supervisor_validation_and_fallback(gpu, tmp_path, monkeypatch, accuracy, n, expected):
    from ssafpga.cuda_worker import PersistentGpu
    if not PersistentGpu().persistent:
        pytest.skip("build exact worker for validation")
    monkeypatch.setattr(supervise, "LOG", tmp_path / "private.jsonl")
    prefs = Preferences(n=n, accuracy=accuracy, order=2, mfk_ssa=True, mfk_device="gpu",
                        devices=("gpu",), metering="off")
    with Session(competition(128), 1., prefs) as session:
        r = session.run(23)
        worker = session._problem._session_cache["cuda_mfk"]
        assert worker.ready
        assert r.profile["key"].endswith("|mfk-gpu")
        assert r.profile["mfk_ssa"][0]["device"] == "gpu"
        assert r.n == n and r.bias_check["status"] == expected
        ref = r.bias_check["check_chunks"][0]
        assert ref["engine"] == "dm_gpu" and ref["seed"] != 23
        if expected == "pass":
            assert r.provenance["engines"]["mfk_ssa"]["device"] == "gpu"
        else:
            assert r.bias_check["fallback_used"]
            assert set(r.provenance["engines"]) == {"dm_gpu"}
    assert not worker.ready
