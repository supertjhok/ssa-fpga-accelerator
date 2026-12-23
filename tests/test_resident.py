"""Hardware-independent checks for 10G selection, exact counts and GPU policy."""
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from ssafpga import Model, Preferences, engines as E, gpu_policy, images, net, resident as R, w7
from ssafpga.v19_board import ExactBoard

DIRECT = "img_9x16x16_net"
DDR = images.W7_DDR_WINDOW


@pytest.fixture
def problem():
    return E.Problem(Model.load(Path(__file__).parents[1]/"study/v19_competition.net"), 1.)


@pytest.fixture
def saved(monkeypatch):
    monkeypatch.setattr(images, "installed", lambda path: images.store()/path.name)
    monkeypatch.setattr(E, "foreign_board_tools", lambda: [])


def test_image_choice_load_and_alignment(problem, saved):
    def best(counts, loaded=DDR, reuse=1, policy="auto"):
        return R.options(problem, counts, loaded, policy, reuse, 63210)[0]
    assert best([4096])[0]["image"] == DDR
    assert best([4096], images.W7_DDR_BURST)[0]["image"] == images.W7_DDR_BURST
    assert best([4096], images.W7_DDR_QUAD)[0]["image"] == images.W7_DDR_QUAD
    assert best([4096], reuse=30)[0]["image"] == DIRECT
    assert best([4096], policy="direct")[0]["image"] == DIRECT
    assert best([1024, 1024, 2048], DIRECT)[0]["image"] == DIRECT
    assert best([1024, 11], DIRECT)[0]["image"] == DDR
    assert not best([1000], DIRECT, policy="loaded")
    assert best([4096], policy="array")[0]["image"] == images.W7_AUTO
    problem.network.x0[0] = 2**17
    assert not best([4096], policy="direct")


@pytest.mark.parametrize("name, expected, envelope", [
    ("BCR", images.W7_DDR_EXT, "legacy"),
    ("egfr_net", images.W7_DDR_EXT, "legacy"),
    ("fceri_gamma2", images.W7_DDR_SPARSE, "sparse"),
])
def test_ddr_selection_on_published_networks(name, expected, envelope, saved):
    model = Model.load(Path(__file__).parents[1]/"third_party/catalyst_models"/(name+".net"))
    p = E.Problem(model, 1.)
    for loaded in (images.W7_DDR_EXT, images.W7_DDR_SPARSE, DDR):
        for policy in ("auto", "ddr"):
            rows, _ = R.options(p, [16], loaded, policy, 1, 1000)
            assert rows[0]["image"] == expected
            assert rows[0]["bounds"] == envelope
            assert bool(rows[0]["load_s"]) == (loaded != expected)
        pinned, _ = R.options(p, [16], loaded, "loaded", 1, 1000)
        if p.N > w7.species_limit(loaded):
            assert not pinned
        else:
            assert len(pinned) == 1 and pinned[0]["image"] == loaded
            assert pinned[0]["bounds"] == (envelope if loaded == expected else "legacy")
    if name == "egfr_net":
        # Aligned batches can use the resident array without a reload.
        rows, _ = R.options(p, [256], images.W7_AUTO, "auto", 1, 1000)
        assert rows[0]["image"] == images.W7_AUTO


def test_ligand_sensitivity_uses_sparse_even_on_loaded_v27(saved):
    model = Model.load(Path(__file__).parents[1]/"third_party/catalyst_models/fceri_gamma2.net")
    assert model.network.species[0].startswith("Lig(")
    model.network.x0[0] *= 10
    p = E.Problem(model, 10.)
    assert not w7.low_copy(model.network.x0)
    rows, _ = R.options(p, [16], images.W7_DDR_EXT, "auto", 1, 1000)
    assert rows[0]["image"] == images.W7_DDR_SPARSE
    assert rows[0]["bounds"] == "sparse"
    assert rows[0]["copy_profile"]["score"] == pytest.approx(400*4/3744)
    pinned, _ = R.options(p, [16], images.W7_DDR_EXT, "loaded", 1, 1000)
    assert pinned[0]["image"] == images.W7_DDR_EXT and pinned[0]["bounds"] == "legacy"


def test_ddr_preference_respects_verification_and_capacity(monkeypatch):
    p = SimpleNamespace(M=5000, N=3000, lane_size=None, network=SimpleNamespace(x0=[1]*3000),
                        ddr_profile=w7.copy_profile([1]*3000))

    def installed(path):
        if path.name == images.W7_DDR_SPARSE:
            raise ValueError("corrupt bundle")
        return images.store()/path.name

    monkeypatch.setattr(images, "installed", installed)
    rows, _ = R.options(p, [16], DDR, "auto", 1, 1000)
    assert [r["image"] for r in rows] == [images.W7_DDR_EXT]
    assert rows[0]["bounds"] == "legacy"


def test_direct_protocol_and_flags(problem, monkeypatch):
    outputs = []
    def fake(link, words, **kwargs):
        outputs.append(words)
        return SimpleNamespace(status=net.ST_DONE, records=64, flagged=int(len(outputs)==3),
                               mom=np.full((32, 3, 5), 2.), drain_s=1., err=(0, 0),
                               out=[0x43, 0]+[1]*64+[0x52, 8, 0])
    monkeypatch.setattr(net, "run_job", fake)
    cache = {}
    def run(first):
        return R.direct_job(None, R.direct_model(problem), dict(lanes=9, M=16, N=16), 1., 11,
                            first, 1, 10., cache)
    run(0)
    run(64)
    with pytest.raises(net.NetError):
        run(128)
    assert len(cache) == 1
    _, positions = cache[1]
    for j, words in enumerate(outputs):
        states = w7.stream_states(11, 64*(j+1), 64*j)
        expected = np.array(states, dtype="<u8").view("<u4").ravel()
        np.testing.assert_array_equal(np.array(words)[positions], expected)
    assert len(outputs) == 3


def test_array_uses_exact_groups(problem, saved, monkeypatch):
    calls = []
    info = dict(image_id=images.RELEASES[images.W7_AUTO], lanes=5, M=4096, N=512)
    link = SimpleNamespace(info=lambda: info, close=lambda: None)
    monkeypatch.setattr(net, "Link", lambda **kw: link)
    monkeypatch.setattr(R, "verify_idle", lambda *a: info)
    def run(link, lane, seed, first, active, **kw):
        calls.append((first, active))
        return (dict(events=42, candidates=44, run_s=.01, job_s=.02, udp={"retries": 0}),
                [1, 2, 3] * (64*active))
    monkeypatch.setattr(w7, "run_array", run)
    board = ExactBoard()
    assert board.probe(problem, [384]) is None
    c = board.run(problem, 384, 23, first=64)
    assert calls == [(64, 5), (384, 1)]
    assert c.n == c.mom.n == 384 and c.work == 84
    with pytest.raises(ValueError):
        board.run(problem, 75, 23)


def test_rollback_on_boot_failure(saved, monkeypatch):
    loaded = []
    monkeypatch.setattr(images, "verify", lambda path: None)
    monkeypatch.setattr(R, "verify_idle", lambda *args: None)
    def bringup(path, link):
        loaded.append(path.name)
        if path.name == DIRECT:
            raise net.NetError("startup failed")
    monkeypatch.setattr(net, "bring_up", bringup)
    with pytest.raises(net.NetError, match="startup failed"):
        R.switch(None, DDR, DIRECT)
    assert loaded == [DIRECT, DDR]


def test_auto_cuda_budget(problem, monkeypatch):
    from ssafpga import cuda_mfk
    monkeypatch.setattr(cuda_mfk, "WORKER", Path(__file__))
    prefs = Preferences(mfk_ssa=True, mfk_device="gpu-auto", accuracy=.1, order=2, n=32768)
    planned, detail = gpu_policy.choose(problem, prefs, 3)
    assert planned.mfk_ssa and planned.check_power == .95
    assert detail["check_n"] == 9555 and detail["choice"] == "mfk_ssa"
    for change in (dict(accuracy=.05), dict(order=4), dict(n=4096), dict(fallback_exact=False)):
        planned, detail = gpu_policy.choose(problem, replace(prefs, **change), 3)
        assert not planned.mfk_ssa and detail["choice"] == "dm_gpu"
    with pytest.raises(ValueError):
        gpu_policy.choose(problem, replace(prefs, devices=("cpu",)), 3)


def test_jump_vectors_cover_tails_and_large_offsets():
    for count in (1, 64, 192, 576):
        for first in (0, 576, 2**64-count):
            expected = w7.stream_states(2**64-1, first+count, first)
            np.testing.assert_array_equal(R.stream_words(2**64-1, first, count),
                                          np.asarray(expected, dtype="<u8").view("<u4").ravel())


def test_exact_cuda_policy_does_not_pilot(problem, monkeypatch, tmp_path):
    from ssafpga import Session, supervise, cuda_worker
    monkeypatch.setattr(supervise, "LOG", tmp_path/"policy.jsonl")
    monkeypatch.setattr(supervise, "_pilot", lambda *a, **kw: pytest.fail("unexpected pilot"))
    monkeypatch.setattr(cuda_worker.PersistentGpu, "eligible", lambda *args: None)
    prefs = Preferences(mfk_ssa=True, mfk_device="gpu-auto", n=4096, order=2, accuracy=.1)
    with Session(problem.model, 1., prefs) as session:
        r = session.run(11, plan_only=True)
        assert r.plan.engines == ["dm_gpu"]
        assert r.profile["exact_costs"]["batches"] == [4096]
        assert r.profile["gpu_policy"]["choice"] == "dm_gpu"
