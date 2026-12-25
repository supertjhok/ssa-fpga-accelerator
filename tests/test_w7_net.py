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


def test_ddr_event_hint_only_when_rate_applies():
    from ssafpga.supervise import _ddr_event_hint
    board = E.BoardB()
    board.variant = images.W7_DDR_PREFETCH
    eligible = {"board_b": board}
    rate = dict(traj_per_s=95., image_id=board.image_id, width=1, events_per_traj=513.)
    learned = {"board_b": {"rate": rate}}
    assert _ddr_event_hint(eligible, learned) == 513.
    assert _ddr_event_hint(eligible, {}) is None
    assert _ddr_event_hint(dict(eligible, lane_c=object()), learned) is None
    for invalid in (dict(width=2), dict(image_id=images.RELEASES[images.W7_DDR_WIDE]),
                    dict(events_per_traj=None), dict(events_per_traj=float("nan")), dict(events_per_traj=-1)):
        assert _ddr_event_hint(eligible, {"board_b": {"rate": dict(rate, **invalid)}}) is None
    board.variant = None
    rate["image_id"] = board.image_id
    assert _ddr_event_hint(eligible, learned) is None


def test_learned_rate_depends_on_image(tmp_path, monkeypatch):
    from ssafpga import supervise
    log = tmp_path / "rates.jsonl"
    monkeypatch.setattr(supervise, "LOG", log)
    records = [dict(traj_per_s=90, wall_s=10),
               dict(traj_per_s=100, wall_s=10, image_id=images.RELEASES[images.W7_SCAN]),
               dict(traj_per_s=120, wall_s=.5, image_id=w7.IMAGE_ID, host=.1),
               # may be measured beside a busy CPU: known, or from before the PC's share was logged
               dict(traj_per_s=60, wall_s=10, image_id=w7.IMAGE_ID, host=.4, concurrent_cpu=True),
               dict(traj_per_s=70, wall_s=10, image_id=w7.IMAGE_ID)]
    log.write_text("".join(json.dumps(dict(key="test", rates=dict(board_b=r))) + "\n"
                           for r in records))
    assert supervise._learned("test")["board_b"]["rate"] == records[2]


class ArrayLink(Link):
    image_id, version = w7.ARRAY_ID, 8
    width = 4

    def info(self):
        return dict(super().info(), lanes=self.width)


def test_failed_candidate_restores_previous_archive(tmp_path, monkeypatch):
    link = ArrayLink()
    loaded = []
    monkeypatch.setattr(images, "store", lambda: tmp_path)
    old = tmp_path / images.W7_ARRAY
    old.mkdir()
    (old / "ssajob.version").write_text("8")
    new = tmp_path / images.W7_SHARED
    monkeypatch.setattr(images, "verify", lambda path: None)
    monkeypatch.setattr(w7, "image", lambda *args: new)
    monkeypatch.setattr(E, "foreign_board_tools", lambda: [])
    monkeypatch.setattr(E.Board, "loaded", None)

    def switch(path, connection):
        loaded.append(path)
        link.image_id = images.RELEASES[path.name]
        link.version = images.W7_SERVERS[path.name]
        link.width = 5 if path == new else 4

    def reject(connection, width, private):
        assert w7.serving(connection, width, private)
        raise RuntimeError("candidate mismatch")

    monkeypatch.setattr(net, "bring_up", switch)
    with pytest.raises(RuntimeError, match="candidate mismatch"):
        w7.activate(link, 5, validate=reject)
    assert loaded == [new, old] and w7.serving(link, 4)
    assert not w7.activate(link, 4, validate=reject)


def test_array_requires_verified_archive(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "ROOT", tmp_path / "repo")
    monkeypatch.setenv("SSA_IMAGE_STORE", str(tmp_path / "saved"))
    monkeypatch.setattr(E, "foreign_board_tools", lambda: [])
    p = problem()
    monkeypatch.setattr(type(p), "lane_size", property(lambda self: None))
    for name in (images.W7, images.W7_ARRAY):
        build = config.ROOT / "stage3/build" / name
        build.mkdir(parents=True)
        for file in images.FILES:
            (build/file).write_bytes(b"test")
        (build/"image_id.txt").write_text(f"{images.RELEASES[name]:08X}")
        (build/"ssajob.version").write_text(str(images.W7_SERVERS[name]))
    board = E.BoardB()
    assert board.eligible(p) is None and board.width == 1
    images.archive(images.W7_ARRAY, images.server(build), 8)
    assert board.eligible(p) is None and board.width == 4
    assert board.image_id == w7.ARRAY_ID
    for name in (images.W7_FIVE, images.W7_SHARED, images.W7_AUTO):
        build = config.ROOT / "stage3/build" / name
        build.mkdir(parents=True)
        for file in images.FILES:
            (build/file).write_bytes(b"test")
        (build/"image_id.txt").write_text(f"{images.RELEASES[name]:08X}")
        version = images.W7_SERVERS[name]
        (build/"ssajob.version").write_text(str(version))
        images.archive(name, images.server(build), version)
        assert board.eligible(p) is None and board.width == 5
        assert board.image_id == images.RELEASES[name]
    images.server(w7.image(5, variant=images.W7_AUTO)).write_bytes(b"damaged")
    assert board.eligible(p) is None and board.image_id == images.RELEASES[images.W7_SHARED]
    images.server(w7.image(5)).write_bytes(b"damaged")
    assert board.eligible(p) is None and board.width == 5 and board.private
    images.server(w7.image(5, True)).write_bytes(b"damaged")
    assert board.eligible(p) is None and board.width == 4
    images.server(w7.image(4)).write_bytes(b"damaged")
    assert board.eligible(p) is None and board.width == 1


@pytest.mark.parametrize("width, private, variant, arm", [
    (4, False, None, False), (5, True, None, False), (5, False, None, False),
    (5, False, images.W7_AUTO, False), (5, False, images.W7_AUTO, True)])
def test_array_wire_and_pages(monkeypatch, width, private, variant, arm):
    lane = LaneB.compile(problem().network, 1.)
    link = ArrayLink()
    link.width = width
    name = w7.release(width, private, variant)
    autonomous = variant == images.W7_AUTO and not arm
    link.image_id, link.version = images.RELEASES[name], images.W7_SERVERS[name]
    if width == 5:
        assert not w7.serving(link, 5, not private)
    starts = []
    ticket = 37

    def job(connection, words, **kwargs):
        assert connection is link
        if words[0] != w7.FETCH:
            assert words[5] == width + 256*autonomous
            for i in range(width):
                single = w7.encode(lane, 99, 128+64*i)
                assert words[6+256*i:6+256*(i+1)] == single[6:262]
            assert words[6+256*width:] == single[262:]
            i = 0
        else:
            assert words == [w7.FETCH, 37, len(starts)]
            i = words[2]
        starts.append(i)
        out = [200000, 120, 100, 2, 3, 4, i, 10,
               500, 0, 800000, 0, 100, 0, 40, 0, 120, 0,
               700000, 0, ticket if i else 37, width, 0 if autonomous else 200, 0]
        return net.JobResult(net.ST_DONE, 64, 0, 100, .002, .0025 if i == 0 else .0001,
                             .003, out+[i, 0]*64, None, udp=dict(requests=6, retries=0))

    monkeypatch.setattr(net, "run_job", job)
    opts = dict(width=width, private=private, variant=variant, arm_service=arm)
    row, counts = w7.run_array(link, lane, 99, 128, **opts)
    assert starts == list(range(width)) and counts == sum(([i, 0]*64 for i in starts), [])
    assert row["run_s"] == .002 and row["run_events_s"] == 50000*width
    assert row["job_s"] == pytest.approx(.0025 + .0001*(width-1))
    assert row["barriers"] == 2*width and row["udp"]["requests"] == 6*width
    assert [p["first"] for p in row["pages"]] == [128+64*i for i in starts]
    with pytest.raises(ValueError, match="64-bit"):
        w7.run_array(link, lane, 99, 2**64-64*width+1, width, **opts)
    with pytest.raises(ValueError, match="groups"):
        w7.run_array(link, lane, 99, groups=width+1, **opts)
    with pytest.raises(net.NetError, match=f"v{link.version}"):
        w7.run_array(Link(), lane, 99, **opts)
    starts.clear()
    ticket = 36
    with pytest.raises(net.NetError, match="page 1"):
        w7.run_array(link, lane, 99, 128, width, **opts)


def test_array_and_partial_group(monkeypatch):
    board = E.BoardB()
    board.width = 4
    monkeypatch.setattr(E.Board, "link", ArrayLink())
    calls = []

    def job(link, lane, seed, first, active, **kwargs):
        calls.append((first, active))
        return dict(events=20*active, run_s=.5, species_scans=1, barriers=1,
                    service_s=.01, scan_s=.001, repair_s=.002, servicing_s=.005,
                    recomputed=4), [v for k in range(first, first+64*active) for v in (k, 0)]

    monkeypatch.setattr(w7, "run_array", job)
    chunk = board.run(problem(), 321, 43, first=64)
    assert calls == [(64, 4), (320, 2)]
    assert chunk.n == 384 and chunk.info["active_lanes"] == [4, 2]
    assert chunk.info["image_id"] == w7.ARRAY_ID
    assert chunk.info["run_s"] == 1. and chunk.work == 120
    np.testing.assert_array_equal(chunk.mom.mean, [255.5, 0])
