"""W7 mailbox contract, image identity and supervisor stream accounting."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from ssafpga import config, engines as E, images, net, w7
from ssa_model.lane_b import LaneB
from ssa_model.xoroshiro import stream_state
from bngnet import Network, Reaction


def problem():
    r = Reaction({0: 3}, {1: 1}, .1, .1, ".1")
    nw = Network("tri", ["x", "y"], [3, 0], [r], {})
    return E.Problem(SimpleNamespace(network=nw, name="tri", species=nw.species), 1.)


class Link:
    image_id, version = w7.IMAGE_ID, 7
    status = net.ST_IDLE
    seq = 0

    def info(self):
        return dict(image_id=self.image_id, lanes=1, M=4096, N=512)

    def words(self, addr, n):
        return {net.A_STATE: [0, self.status], net.A_CMD: [0, self.seq],
                net.A_VERSION: [self.version], net.A_BOOT: [net.BOOT_MAGIC]}[addr][:n]


def test_wire_format():
    lane = LaneB.compile(problem().network, 1.)
    arm = w7.encode(lane, 43, 128, fpga=False)
    pl = w7.encode(lane, 43, 128)
    scan = w7.encode(lane, 43, 128, repair=False)
    assert [arm[5], scan[5], pl[5]] == [0, 1, 2]
    assert pl[:5]+pl[6:] == arm[:5]+arm[6:] == scan[:5]+scan[6:]
    with pytest.raises(ValueError, match="requires"):
        w7.encode(lane, 43, fpga=False, repair=True)
    assert pl[262:] == [3, 0, *lane.descriptor_words()]
    a, b = stream_state(43, 128)
    assert pl[6:10] == [a & 0xffffffff, a >> 32, b & 0xffffffff, b >> 32]
    with pytest.raises(ValueError):
        w7.encode(lane, 43, 2**64-63)


def test_refuse_wrong_or_busy_server(monkeypatch):
    link = Link()
    monkeypatch.setattr(net, "run_job", lambda *a, **kw: pytest.fail("submitted to wrong server"))
    for key, val in (("image_id", 0x55B10001), ("version", 6), ("status", net.ST_RUNNING), ("seq", 7)):
        link = Link()
        setattr(link, key, val)
        with pytest.raises(net.NetError):
            w7.run(link, None, 73)


def test_live_mailbox(monkeypatch):
    p = problem()
    lane = LaneB.compile(p.network, p.T)
    link = Link()
    monkeypatch.setattr(net, "bring_up", lambda *a, **kw: pytest.fail("reprogrammed a ready board"))
    assert not w7.activate(link)

    def submit(connection, words, **kwargs):
        assert connection is link and words == w7.encode(lane, 73)
        return net.JobResult(net.ST_DONE, 64, 0, 100, .001, .008, .010,
                              [120000, 130, 100, 2, 4, 10, 0, 4,
                              600, 0, 400000, 0, 800, 0, 4000, 0, 8000, 0, 0, 0] + [1, 2]*64, None)

    monkeypatch.setattr(net, "run_job", submit)
    row, final = w7.run(link, lane, 73)
    assert final == [1, 2]*64
    assert row["mean_scan_us"] == pytest.approx(2.5)
    assert row["repair"] == "fpga" and row["repair_s"] == pytest.approx(2e-5)
    assert row["flush_s"] == 0 and row["service_s"] == pytest.approx(.0004)
    assert row["run_events_s"] == 1e5 and row["wall_events_s"] == 1e4
    assert row["mean_pause_us"] == pytest.approx(200)
    stale = submit(link, w7.encode(lane, 73))
    stale.out[6] = 17
    monkeypatch.setattr(net, "run_job", lambda *args, **kw: stale)
    with pytest.raises(net.NetError, match="ARM tree writes"):
        w7.run(link, lane, 73)
    assert w7.run(link, lane, 73, repair=False)[0]["mass_and_node_writes"] == 17


def test_archive(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "ROOT", tmp_path / "repo")
    monkeypatch.setenv("SSA_IMAGE_STORE", str(tmp_path / "archive"))
    build = config.ROOT / "stage3/build" / images.W7
    build.mkdir(parents=True)
    for filename in images.FILES:
        (build / filename).write_bytes(b"test")
    (build / "image_id.txt").write_text("55B30101")
    (build / "ssajob.version").write_text("7")
    assert w7.image() == build and images.server(build) == build / "ssajob.elf"
    with pytest.raises(ValueError, match="W7 server"):
        images.archive(images.W7, images.server(build), 5)
    images.archive(images.W7, images.server(build), 7)
    assert w7.image() == images.store() / images.W7
    images.server(w7.image()).write_bytes(b"changed")
    with pytest.raises(ValueError, match="integrity"):
        w7.image()


def test_group_streams_and_moments(monkeypatch):
    p = problem()
    board = E.BoardB()
    assert board.capable(p) is None
    assert "not allowed" in E.BoardB(False).eligible(p)
    monkeypatch.setattr(E.Board, "link", Link())
    calls = []

    def job(link, lane, seed, first):
        calls.append((seed, first))
        return dict(events=20, run_s=.5, species_scans=1, barriers=1, service_s=.01,
                    scan_s=.001, repair_s=.002, flush_s=0., recomputed=4,
                    mass_and_node_writes=0), [first, 0]*64

    monkeypatch.setattr(w7, "run", job)
    chunk = board.run(p, 65, 123, first=64)
    assert calls == [(123, 64), (123, 128)]
    assert chunk.n == 128 and chunk.work == 40 and chunk.info["streams"] == 128
    assert chunk.info["service_s"] == pytest.approx(.02)
    assert chunk.info["repair_s"] == pytest.approx(.004)
    assert chunk.info["recomputed"] == 8 and chunk.info["barriers"] == 2
    np.testing.assert_array_equal(chunk.mom.mean, [96, 0])


def test_learned_rate_depends_on_image(tmp_path, monkeypatch):
    from ssafpga import supervise
    log = tmp_path / "rates.jsonl"
    monkeypatch.setattr(supervise, "LOG", log)
    records = [dict(traj_per_s=90, wall_s=10),
               dict(traj_per_s=100, wall_s=10, image_id=images.RELEASES[images.W7_SCAN]),
               dict(traj_per_s=120, wall_s=.5, image_id=w7.IMAGE_ID)]
    log.write_text("".join(json.dumps(dict(key="test", rates=dict(board_b=r))) + "\n"
                           for r in records))
    assert supervise._learned("test")["board_b"]["rate"] == records[-1]
