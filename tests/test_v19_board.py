"""No live hardware. Exercise the full W7 host adapter with a mock 10G server."""
from pathlib import Path

import numpy as np
import pytest

from ssafpga import Model, ddr, engines, images, net, w7
from ssafpga.v19_board import ExactBoard

DECAY = Path(__file__).resolve().parents[1] / "stage1/tests/models/decay.net"


class Link:
    def __init__(self):
        self.image = images.W7_DDR_QUAD
        self.server = 21
        self.busy = self.closed = False
        self.calls = []
        self.uploads = 0
        self.stale = True

    def info(self):
        return dict(lanes=1, M=61440, N=2048, image_id=images.RELEASES[self.image])

    def words(self, addr, length):
        return {net.A_BOOT: [net.BOOT_MAGIC], net.A_VERSION: [self.server],
                net.A_STATE: [5, net.ST_RUNNING if self.busy else net.ST_DONE], net.A_CMD: [0, 5]}[addr]

    def close(self):
        self.closed = True

    def upload(self, program):
        self.uploads += 1
        self.stale = False
        return dict(wall_s=.002, retries=1)

    def execute(self, program, seed, slots, first):
        self.calls.append((first, slots))
        if self.stale:
            raise ddr.StaleModel("ticket")
        # Check the actual stream offset and count encoded for firmware.
        cmd = program.command(seed, slots, first=first)
        assert cmd[4] == slots
        assert cmd[12:16] == [v for s in w7.stream_states(seed, first + 1, first)[0] for v in ddr.pair(s)]
        counts = list(range(first, first + slots))
        return dict(candidates=slots+1, events=slots, hits=slots, misses=1, pins=[0],
                    run_s=.001, udp=dict(retries=0), warm_tables=True), counts


@pytest.fixture
def live(tmp_path, monkeypatch):
    link = Link()
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path))
    monkeypatch.setattr(net, "Link", lambda **kw: link)
    monkeypatch.setattr(w7, "activate", lambda *a, **kw: pytest.fail("must not switch images"))
    monkeypatch.setattr(ddr, "submit", lambda *a: pytest.fail("unexpected submission"))
    monkeypatch.setattr(ddr, "upload", lambda l, program: l.upload(program))
    monkeypatch.setattr(ddr, "run", lambda l, *args, **kw: l.execute(*args, **kw))
    return link, engines.Problem(Model.load(DECAY), 1.)


def test_non_aligned_cap_and_reuse(live):
    link, p = live
    e = ExactBoard()
    assert e.probe(p, [32, 32, 11]) is None
    e.prepare(p)
    assert link.calls == [] and link.uploads == 0
    c = e.run(p, 32, seed=73)
    assert c.info["upload_s"] == .002 and c.info["image_id"] == 0x55C10101
    assert c.info["active_lanes"] == [1, 1] and c.info["retries"] == 1
    assert e.run(p, 32, seed=73, first=32).info["upload_s"] == 0
    tail = e.run(p, 11, seed=73, first=64)
    assert tail.work == tail.n == tail.mom.n == tail.info["events"] == tail.info["last_slots"] == 11
    assert tail.mom.mean[0] == 69
    assert link.calls == [(0, 16), (0, 16), (16, 16), (32, 16), (48, 16), (64, 11)]
    assert link.uploads == 1
    program = e.program
    assert e.probe(p, [1]) is None and e.program is program
    e.close()
    assert link.closed
    with pytest.raises(RuntimeError):
        e.run(p, 1, seed=73)


@pytest.mark.parametrize("n", [1, 16, 17, 1024, 1025, 2045])
def test_moment_groups(live, n):
    link, p = live
    link.stale = False
    e = ExactBoard()
    assert e.probe(p, [n]) is None
    result = e.run(p, n, seed=4, first=9)
    assert sum(size for _, size in link.calls) == result.n == n
    for i, part in enumerate(result.parts):
        np.testing.assert_allclose(part.mean, np.arange(9+i, 9+n, engines.BATCHES).mean())
    assert result.info["jobs"] == (n+15)//16
    assert result.mom.n == n
    if n > 1:
        np.testing.assert_allclose(result.mom.var, np.var(np.arange(n), ddof=1))


@pytest.mark.parametrize("fault", ["busy", "wrong_server", "direct", "offline", "disabled", "grid", "count"])
def test_probe_refusal(live, monkeypatch, fault):
    link, p = live
    if fault == "busy":
        link.busy = True
    elif fault == "wrong_server":
        link.server = 20
    elif fault == "direct":
        link.image = "img_9x16x16_net"
    elif fault == "offline":
        def unavailable():
            raise OSError("offline")
        monkeypatch.setattr(link, "info", unavailable)
    elif fault == "grid":
        p = engines.Problem(p.model, 1., times=(.5, 1.))
    e = ExactBoard(allow=fault != "disabled")
    assert e.probe(p, [32, 0] if fault == "count" else [32])
    assert not link.uploads and not link.calls
    with pytest.raises(RuntimeError):
        e.prepare(p)


@pytest.mark.parametrize("bad", [[], [-1], [2**24], [1.5], [0, 0], None])
def test_abort_invalid_batch_without_replay(live, monkeypatch, bad):
    link, p = live
    link.stale = False
    e = ExactBoard()
    assert e.probe(p, [1]) is None
    calls = []
    def fail(*args, **kw):
        calls.append(kw["first"])
        if bad is None:
            raise net.NetError("lost acknowledgement")
        return dict(events=1, candidates=2), bad
    monkeypatch.setattr(ddr, "run", fail)
    with pytest.raises(net.NetError):
        e.run(p, 1, seed=3)
    assert calls == [0] and not link.uploads


def test_stream_range(live):
    link, p = live
    e = ExactBoard()
    assert e.probe(p, [16]) is None
    with pytest.raises(ValueError):
        e.run(p, 16, seed=3, first=2**64-15)
    assert link.calls == []


def test_stopping_through_supervisor(live, monkeypatch, tmp_path):
    from ssafpga import Preferences, StopRule, run, supervise

    link, p = live
    monkeypatch.setattr(supervise, "LOG", tmp_path / "test.jsonl")
    execute = link.execute

    def bounded(*args, **kwargs):
        row, counts = execute(*args, **kwargs)
        return row, [x % 9 for x in counts]

    monkeypatch.setattr(link, "execute", bounded)
    prefs = Preferences(devices=("board",), n=75, order=2, stopping=StopRule(.001, batch=32), metering="off")
    r = run(p.model, 1., prefs, seed=73, verbose=False)
    assert r.plan.engines == ["board_b"]
    assert r.n == 75 and r.profile["stopping"]["status"] == "unresolved"
    assert [(c["first"], c["n"]) for c in r.chunks] == [(0, 32), (32, 32), (64, 11)]
    assert r.chunks[-1]["w7"]["last_slots"] == 11 and link.closed
    np.testing.assert_allclose(r.stats["mean"], (np.arange(75) % 9).mean())
    assert "W7 over 10G" in r.report()
