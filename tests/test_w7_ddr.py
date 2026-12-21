"""Exercise split uploads and the firmware's DDR selector with no board attached."""
import shutil
import struct
import subprocess
from dataclasses import replace
from types import SimpleNamespace

import pytest

from ssafpga import config, ddr, engines as E, images, net, w7
from stage3.run_w7_ddr import validate
from ssa_model.lane_b import EXE
from bngnet import Network, Reaction


def build(tmp_path_factory, *flags):
    env = config.tool_env()
    gcc = shutil.which("gcc", path=env["PATH"])
    if gcc is None:
        pytest.skip("requires GCC")
    binary = tmp_path_factory.mktemp("firmware") / "ddr.exe"
    subprocess.run([gcc, "-O3", "-std=c11", *flags, str(config.ROOT/"stage3/arm/test_ddr.c"),
                    "-o", str(binary)], check=True, env=env)

    def call(*chunks):
        payload = b"".join(struct.pack(f"<{1+len(c)}I", len(c), *c) for c in chunks)
        return subprocess.run([str(binary)], input=payload, capture_output=True, env=env)
    return call


@pytest.fixture(scope="module", params=[(), ("-DSSA_W7_PROPOSALS",)])
def firmware(tmp_path_factory, request):
    return build(tmp_path_factory, *request.param)


def test_pl_descriptor(tmp_path_factory):
    firmware = build(tmp_path_factory, "-DSSA_W7_PROPOSALS")
    nw = Network("wide", list(map(str, range(2048))), [0]*2048,
                 [Reaction({0: 2, 1025: 2}, {511: 1, 2047: 2}, .125, .125, ".125")], {})
    p = ddr.compile_model(SimpleNamespace(network=nw), 1., variant=images.W7_DDR_PL)
    res = firmware(*p.chunks(), p.command(73, 16))
    res.check_returncode()
    raw = int.from_bytes(res.stdout, "little")
    assert [(raw >> (11*i)) & 2047 for i in range(4)] == [0, 511, 1025, 2047]
    assert [(raw >> (44+8*i)) & 255 for i in range(4)] == [254, 1, 254, 2]
    assert [(raw >> (76+3*i)) & 7 for i in range(4)] == [0, 0, 2, 2]
    assert (raw >> 88) & 255 == 0x44
    assert raw >> 96 == p.words[-9]


def test_pl_wire_format(model):
    p = replace(model, variant=images.W7_DDR_PL)
    cmd = p.command(73, 16)
    assert cmd[3] == ddr.PROPOSALS
    assert cmd[-1] == (128+p.hot) | ((129-p.hot) << 8)
    assert p.command(73, 16, [])[-1] == 0
    assert p.command(73, 16, ddr.SOFTWARE) == model.command(73, 16, ddr.SOFTWARE)
    for pins in ([0,0], [2], [-1], 0):
        with pytest.raises(ValueError, match="resident"):
            p.command(73, 16, pins)
    raw = [15,0,0,0,15,0,0,ddr.PROPOSALS,0,0,2,2,10,5] + [0]*32
    assert ddr.decode(p, cmd, raw)[0]["pins"] == p.pins
    with pytest.raises(net.NetError):
        ddr.decode(p, p.command(73, 16, [0]), raw)


@pytest.fixture(scope="module")
def model():
    reactions = [Reaction(a, b, c, c, str(c)) for a, b, c in [
        ({}, {0: 1}, .25), ({1: 1}, {}, 3.), ({0: 1}, {}, .1), ({}, {1: 1}, 24.)]]
    nw = Network("demo", ["x", "y"], [9, 5], reactions, {})
    return ddr.compile_model(SimpleNamespace(network=nw), 3., 2)


def test_residency(model):
    assert model.sizes == [2, 2] and sorted(model.order) == list(range(4))
    assert set(model.order[2*model.hot:2*model.hot+2]) == {1, 3}
    assert model.plan["residency"]["share"] > .9
    assert model.command(3, 16)[3] == model.hot
    assert images.RELEASES[images.W7_DDR] in w7.SUPPORTED_IDS
    for k, b in [(0, 1), (17, 0), (3, 2), (1, -1)]:
        with pytest.raises(ValueError):
            model.command(3, k, b)


def test_auto_cache_and_tag(tmp_path, tmp_path_factory, monkeypatch):
    from ssafpga import ddr_cache
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path))
    nw = Network("m", ["x", "y"], [7, 3], [
        Reaction({0: 2}, {1: 1}, .01, .01, "k"),
        Reaction({1: 1}, {0: 1}, .5, .5, ".5")], {})
    def compile_one(t=1., cap=1):
        return ddr.compile_model(SimpleNamespace(network=nw), t, cap, images.W7_DDR_AUTO)
    p = compile_one()
    assert p.cache_status == "miss"
    q = compile_one()
    assert q.cache_status == "hit" and q.words == p.words and q.identity == p.identity
    assert q.lane.text() == p.lane.text() and q.order == p.order
    assert q.command(5, 5) == p.command(5, 5)
    assert len(q.identity) == 4 and q.command(5, 5)[8:12] == list(q.identity)
    assert compile_one(2.).cache_key != q.cache_key
    assert compile_one(cap=2).cache_key != q.cache_key
    nw.reactions[0].c *= 2
    assert compile_one().ticket != q.ticket
    nw.reactions[0].c /= 2
    nw.x0[0] += 1
    assert compile_one().cache_status == "miss"
    nw.x0[0] -= 1
    (tmp_path / (q.cache_key+".bin")).write_bytes(b"partial")
    assert compile_one().cache_status == "miss"
    assert compile_one().cache_status == "hit"
    assert len(q.residency(5)["pins"]) == 1
    ddr_cache.learn(q, 5, [10000, 5000], [0])
    assert compile_one().residency(5)["pins"] == [0, 1]
    large = replace(q, order=range(24388))
    ddr_cache.learn(large, 5, [10000, 22], [0, 1])
    assert large.residency(5)["source"] == "reuse"
    assert large.residency(5)["pins"] == [0, 1]
    ddr_cache.learn(large, 5, [10000, 22], [0, 1], cold_refreshes=1)
    assert large.residency(5)["pins"] == [0]
    assert len(q.residency(16)["pins"]) == 1
    assert q.command(5, 5, [1])[-1] == 129
    ddr_cache.feedback_path(q, 5).write_text("{}")
    assert q.residency(5)["source"] == "mfk"
    firmware = build(tmp_path_factory, "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO")
    monkeypatch.setattr(net, "PROG_MAX_W", 300)
    chunks = list(q.chunks())
    assert max(map(len,chunks)) <= 300
    cmd = q.command(73, 5, ddr.SOFTWARE)
    result = firmware(*chunks, cmd)
    result.check_returncode()
    events, *raw = struct.unpack(f"<Q{len(result.stdout)//4-2}I", result.stdout)
    row,final = ddr.decode(q,cmd,raw)
    row["events"] = events
    validate(row,final,q.lane.run(5,73,deferred=True),q.sizes)
    cmd[8] ^= 1
    assert b"error 43" in firmware(*chunks, cmd).stderr
    chunks[1][3] ^= 1
    assert b"error 42" in firmware(*chunks, cmd).stderr
    monkeypatch.setenv("SSA_MODEL_CACHE", "off")
    assert compile_one().cache_status == "disabled"


@pytest.mark.skipif(not EXE.is_file(), reason="requires lane_b.exe")
def test_split_upload(firmware, model, monkeypatch):
    monkeypatch.setattr(net, "PROG_MAX_W", 300)
    chunks = list(model.chunks())
    assert len(chunks) > 1 and all(len(c) <= 300 for c in chunks)
    cmd = model.command(73, 16, ddr.SOFTWARE, first=32)
    result = firmware(*chunks, cmd)
    result.check_returncode()
    events, *raw = struct.unpack(f"<Q{len(result.stdout)//4-2}I", result.stdout)
    row, final = ddr.decode(model, cmd, raw)
    row["events"] = events
    validate(row, final, model.lane.run(16, 73, deferred=True, first=32), model.sizes)
    raw[ddr.HEADER] += 1
    with pytest.raises(net.NetError):
        ddr.decode(model, cmd, raw)
    assert b"error 42" in firmware(chunks[0], chunks[2]).stderr
    cmd[1] ^= 1
    assert b"error 43" in firmware(*chunks, cmd).stderr


def test_supervisor_reuses_and_recovers_staged_model(model, tmp_path, monkeypatch):
    monkeypatch.setattr(config, "ROOT", tmp_path / "repo")
    monkeypatch.setenv("SSA_IMAGE_STORE", str(tmp_path / "saved"))
    monkeypatch.setattr(E, "foreign_board_tools", lambda: [])
    monkeypatch.setattr(E.Board, "link", object())
    build = config.ROOT / "stage3/build" / images.W7_DDR
    build.mkdir(parents=True)
    for file in images.FILES:
        (build/file).write_bytes(b"test")
    (build/"image_id.txt").write_text("55B70101")
    (build/"ssajob.version").write_text("11")
    nw = Network("large", list(map(str, range(513))), [0]*513, [Reaction({}, {0: 1}, 1., 1., "1")], {})
    p = E.Problem(SimpleNamespace(network=nw, name=nw.name, species=nw.species), 1.)
    engine = E.BoardB()
    assert "verified" in engine.eligible(p)
    images.archive(images.W7_DDR, images.server(build), 11)
    assert engine.eligible(p) is None and engine.paged and engine.streams(p) == 16
    candidate = build.with_name(images.W7_DDR_PL)
    shutil.copytree(build, candidate)
    (candidate/"image_id.txt").write_text("55B80101")
    (candidate/"ssajob.version").write_text("12")
    assert engine.eligible(p) is None and engine.variant == images.W7_DDR
    images.archive(images.W7_DDR_PL, images.server(candidate), 12)
    assert engine.eligible(p) is None and engine.variant == images.W7_DDR_PL
    images.server(w7.image(variant=images.W7_DDR_PL)).write_bytes(b"bad")
    assert engine.eligible(p) is None and engine.variant == images.W7_DDR
    monkeypatch.setattr(w7, "activate", lambda *a, **kw: False)
    monkeypatch.setattr(ddr, "compile_model", lambda *a: model)
    calls = []

    def submit(link, program, seed, slots, first):
        calls.append(first)
        if len(calls) == 2:
            raise ddr.StaleModel("replaced")
        if len(calls) == 5:
            raise net.NetError("timeout")
        return dict(events=5, hits=6, misses=1, barriers=1, scans=1, updates=1,
                    run_s=.01), [first]*(slots*p.N)

    monkeypatch.setattr(ddr, "run", submit)
    monkeypatch.setattr(ddr, "upload", lambda *a: {"wall_s": .1})
    one = engine.run(p, 17, 73)
    assert one.n == 32 and one.work == 10 and one.info["upload_s"] == .2
    assert engine.run(p, 16, 73, first=32).info["upload_s"] == 0
    with pytest.raises(net.NetError, match="timeout"):
        engine.run(p, 16, 73, first=48)
    assert calls == [0, 16, 16, 32, 48]


def test_auto_reuses_staged_model_across_engines(tmp_path, monkeypatch):
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path))
    monkeypatch.setattr(E.Board, "link", object())
    monkeypatch.setattr(w7, "activate", lambda *a, **kw: False)
    nw = Network("large", list(map(str, range(513))), [0]*513, [Reaction({}, {0: 1}, 1., 1., "1")], {})
    p = E.Problem(SimpleNamespace(network=nw, name=nw.name, species=nw.species), 1.)
    calls = []

    def run(link, program, seed, slots, first):
        calls.append(("run", first))
        if len(calls)==1:
            raise ddr.StaleModel("different board payload")
        if len(calls)==5:
            raise net.NetError("timeout after launch")
        return dict(events=1, hits=1, misses=0, barriers=0, scans=0, updates=0,
                    run_s=.01, warm_tables=len(calls)>3, pins=[0]), [first]*(slots*p.N)

    def upload(link, program):
        calls.append(("stage", None))
        return {"wall_s": .1}

    monkeypatch.setattr(ddr, "run", run)
    monkeypatch.setattr(ddr, "upload", upload)
    def launch(first):
        engine = E.BoardB()
        engine.variant = images.W7_DDR_AUTO
        return engine.run(p, 16, 73, first=first).info

    assert launch(0)["cache"] == "miss"
    repeated = launch(16)
    assert repeated["cache"] == "hit" and repeated["upload_s"] == 0
    assert repeated["warm_tables"] == 1 and repeated["repair"] == "fpga"
    with pytest.raises(net.NetError, match="timeout"):
        launch(32)
    assert calls == [("run", 0), ("stage", None), ("run", 0), ("run", 16), ("run", 32)]
