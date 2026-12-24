"""Exercise split uploads and the firmware's DDR selector with no board attached."""
import argparse
import shutil
import struct
import subprocess
from dataclasses import replace
from types import SimpleNamespace

import pytest

from ssafpga import config, ddr, engines as E, images, net, w7
from stage3.run_w7_ddr import release_flags, validate
from ssa_model.lane_b import EXE
from bngnet import Network, Reaction


def test_guard_first_fault(monkeypatch):
    assert ddr.decode_fault([0]*8) is None
    with pytest.raises(net.NetError):
        ddr.decode_fault([1]*8)
    words = [0x80000001 | 5<<12 | 9<<15 | 6<<19 | 7<<23 | 8<<27,
             (321<<16)|654, 0x12345678, 5, 3, (2600<<12)|2601,
             (1<<30)|(5<<27)|(1000<<16)|32222, (12<<27)|(1000<<8)]
    snapshot = ddr.decode_fault(words)
    assert snapshot["causes"] == ["dram_integrity"]
    assert snapshot["return_line"] == 654 and snapshot["state"] == "service"
    assert (snapshot["cursor"], snapshot["replay_slot"], snapshot["read_slot"], snapshot["write_slot"]) == (9,6,7,8)
    assert snapshot["thermal"]["drift_c"] == pytest.approx(503.975/4096)
    assert (snapshot["species"],snapshot["pending"],snapshot["scan_slot"],snapshot["leaf"]) == (1000,5,12,1000)
    assert "return_line" not in ddr.decode_fault([0x80000004]+words[1:])
    calls = []
    def job(link, command, **kwargs):
        calls.append(command[0])
        if command[0] == ddr.RUN:
            return SimpleNamespace(status=net.ST_ERROR, err=(46,124))
        return SimpleNamespace(status=net.ST_DONE, out=words)
    monkeypatch.setattr(net, "run_job", job)
    monkeypatch.setattr(ddr, "require_idle", lambda *_: None)
    p = SimpleNamespace(ticket=42, variant=images.W7_DDR_GUARD, command=lambda *_: [ddr.RUN])
    with pytest.raises(ddr.HardwareFault) as ex:
        ddr.run(None, p, 79, 16, first=32)
    assert ex.value.context == dict(snapshot=snapshot, seed=79, first=32, slots=16, ticket=42)
    assert calls == [ddr.RUN, ddr.FAULT]


def test_inline_repair_study():
    from ssa_model.lane_b import Channel
    from study.w7_templates import coverage, decode_record, inline_record

    base = Channel(0xffffff, -120, (), ())
    for factors in ((), ((2047, 0),), ((0, 0), (2047, 0)), ((2047, 0), (2047, 1))):
        r = replace(base, factors=factors)
        word = inline_record(r, 127)
        assert word.bit_length() == 63
        assert decode_record(word, 61439, [0]*127+[57344]) == (factors, 0xffffff, -120, 0x7ffff)
    for order in (3, 4):
        r = replace(base, factors=tuple((1, k) for k in range(order)))
        assert decode_record(inline_record(r, 0), 0, [0]) is None
    assert coverage([base, replace(base, changes=((1, 1),)), replace(base, shift=1)], bits=1) == (3, 2, 2)


def test_ddr_release_flags():
    for default in (images.W7_DDR, images.W7_DDR_AUTO):
        parser = argparse.ArgumentParser()
        release_flags(parser, default)
        assert parser.parse_args([]).variant == default
        for flag, version in (("--v12", 12), ("--proposals", 12), ("--auto", 13),
                              ("--hp", 14), ("--mig", 15), ("--pipe", 16),
                              ("--flow", 17), ("--wide", 18), ("--prefetch", 19), ("--pair", 20), ("--quad", 21), ("--burst", 22), ("--ii2", 23), ("--window", 24), ("--compact", 25), ("--guard", 26),
                              ("--ext", 27), ("--sparse", 28), ("--overlap", 29), ("--parallel", 30), ("--volume", 31), ("--incremental", 32), ("--thin",33)):
            assert images.W7_SERVERS[parser.parse_args([flag]).variant] == version
        with pytest.raises(SystemExit):
            parser.parse_args(["--wide", "--prefetch"])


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


def test_hp_firmware_restore(tmp_path_factory, model):
    fw = build(tmp_path_factory, "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO", "-DSSA_W7_DDR_HP")
    p = replace(model, variant=images.W7_DDR_HP)
    jobs = [p.command(s, n, pins) for s,n,pins in
            [(73,16,[]), (78,16,[]), (89,16,[]), (89,5,[]), (89,5,[1])]]
    res = fw(*p.chunks(), *jobs, *p.chunks(), jobs[-1])
    res.check_returncode()
    data = res.stdout
    setups = []
    for expected in (0,0,1,0,0,0):
        flushed, size, reused = struct.unpack_from("<3I", data)
        assert reused == expected and size%128 == 0 and size
        assert (flushed == size) == (not reused)
        setups.append(list(struct.iter_unpack("<II",data[12:12+size])))
        data = data[12+size:]
    assert not data
    cold, warm, repeat, fewer, repin, fresh = setups
    assert warm[:83] != repeat[:83] and warm[83:] == repeat[83:]
    assert sum(a==3 for v,a in fewer) == 5*len(p.lane.initial)
    for ops in (cold, fresh):
        assert [v for v,a in ops if a==24] == list(range(4))
        assert [v for v,a in ops if a==30] == [0,(1<<16)|2]
        assert [v for v,a in ops if a==31] == [0,64]
    assert [v for v,a in warm if a==27] == [0,1]
    assert [v for v,a in repin if a==7] == [0,1]


def test_mig_drift_and_restore(tmp_path_factory, model):
    fw = build(tmp_path_factory, "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO", "-DSSA_W7_DDR_HP", "-DSSA_W7_MIG")
    p = replace(model, variant=images.W7_DDR_MIG)
    cmd = p.command(73, 16, [])
    result = fw(*p.chunks(), *([cmd]*5), [ddr.THERMAL, 1, 0, 0], cmd)
    result.check_returncode()
    rows = list(struct.iter_unpack("<22I", result.stdout))
    assert [r[19] >> 24 for r in rows] == [0,0,1,1,2,3]
    assert [r[12] for r in rows] == [0,1,0,1,0,0]
    assert [r[21] for r in rows] == [3,0,3,0,3,3]
    for reply in rows:
        row, _ = ddr.decode(p, cmd, list(reply)+[0]*34)
        assert row["recalibrated"] == (abs(row["thermal_before"]["drift_c"]) > 3)
    raw = list(rows[2])+[0]*34
    raw[19] = raw[18]
    with pytest.raises(net.NetError, match="calibration"):
        ddr.decode(p, cmd, raw)
    raw[19] = rows[2][19]
    raw[12] = 1
    with pytest.raises(net.NetError, match="restore"):
        ddr.decode(p, cmd, raw)


@pytest.mark.parametrize("variant,header", [(images.W7_DDR_PIPE,23), (images.W7_DDR_FLOW,27), (images.W7_DDR_WIDE,30), (images.W7_DDR_PREFETCH,33), (images.W7_DDR_PAIR,33), (images.W7_DDR_QUAD,33), (images.W7_DDR_BURST,33), (images.W7_DDR_II2,41), (images.W7_DDR_WINDOW,41), (images.W7_DDR_COMPACT,41), (images.W7_DDR_GUARD,41)])
def test_pipe_capacity_and_pin_word(tmp_path_factory, tmp_path, monkeypatch, variant, header):
    from ssafpga import ddr_cache
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path))
    fw = build(tmp_path_factory, "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO", "-DSSA_W7_DDR_HP",
               "-DSSA_W7_MIG", "-DSSA_W7_PIPE", *(["-DSSA_W7_FLOW"] if header>=27 else []),
               *(["-DSSA_W7_WIDE"] if header>=30 else []),
               *(["-DSSA_W7_PREFETCH"] if header>=33 else []),
               *(["-DSSA_W7_PAIR"] if variant in (images.W7_DDR_PAIR, images.W7_DDR_QUAD, *images.BURST_IMAGES) else []),
               *(["-DSSA_W7_QUAD"] if variant in (images.W7_DDR_QUAD, *images.BURST_IMAGES) else []),
               *(["-DSSA_W7_BURST"] if variant in images.BURST_IMAGES else []),
               *(["-DSSA_W7_II2"] if variant in images.II2_IMAGES else []),
               *(["-DSSA_W7_WINDOW"] if variant in (images.W7_DDR_WINDOW, images.W7_DDR_COMPACT, images.W7_DDR_GUARD) else []),
               *(["-DSSA_W7_COMPACT"] if variant in (images.W7_DDR_COMPACT, images.W7_DDR_GUARD) else []),
               *(["-DSSA_W7_GUARD"] if variant==images.W7_DDR_GUARD else []))
    if variant == images.W7_DDR_GUARD:
        assert fw([ddr.FAULT,0,0,0]).stdout == bytes(32)
        assert b"error 30" in fw([ddr.FAULT,1,0,0]).stderr
    lhs = {0: 1, 1: 1, 2: 1, 3: 1}
    limit = 61440 if header>=30 else 40960
    nw = Network("large", list("abcd"), [1]*4, [Reaction(lhs, lhs, 0., 0., "0")]*limit, {})
    p = ddr.compile_model(SimpleNamespace(network=nw), 1., limit//128, variant)
    assert len(p.sizes)==128 and w7.ddr_limit(p.variant)==limit
    assert ddr_cache.lookup(p.cache_key, images.W7_DDR_MIG) is None
    cmd = p.command(73, 16, [0, 1, 2, 3, 127])
    assert cmd[-2:] == [0x83828180, 255]
    result = fw(*p.chunks(), cmd)
    result.check_returncode()
    raw = list(struct.unpack(f"<{header}I", result.stdout))
    assert raw[21]==(64512 if header>=30 else 30720)
    row, _ = ddr.decode(p,cmd,raw+[0]*(128+64))
    if variant in images.BURST_IMAGES:
        original = p.order[-1]
        edited = p.reprice({original: replace(nw.reactions[original], c=0.25)})
        assert edited.order == p.order and edited.identity != p.identity
        assert len(edited.rate_request) == 14 and edited.rate_request[12] == limit-1
        after = edited.command(73, 16, [0, 1, 2, 3, 127])
        result = fw(*p.chunks(), cmd, edited.rate_request, after)
        result.check_returncode()
        patched = list(struct.unpack(f"<{header}I", result.stdout[header*4:]))
        assert patched[12] and patched[21] == 49152 and patched[15] == limit//128
        assert not patched[17]
        assert b"error 43" in fw(*p.chunks(), cmd, edited.rate_request, cmd).stderr
        assert b"error 43" in fw(*p.chunks(), cmd, edited.rate_request, edited.rate_request).stderr
        assert b"error 32" in fw(*p.chunks(), cmd, (*edited.rate_request[:-2], limit, 0)).stderr
        assert b"error 32" in fw(*p.chunks(), cmd, (*edited.rate_request, *edited.rate_request[-2:])).stderr
        with pytest.raises(ValueError, match="topology"):
            p.reprice({original: replace(nw.reactions[original], reactants={})})
    if header>=27:
        assert row["scheduler_cycles"] == dict(issue=0, drain=0, cold=0, service=0)
    if header>=30:
        assert ddr_cache.lookup(p.cache_key, images.W7_DDR_FLOW) is None
        assert row["metadata_reads"] == row["early_searches"] == row["overlap_rounds"] == 0
        for index in range(27, 30):
            bad = raw + [0]*(128+64)
            bad[index] = 1
            with pytest.raises(net.NetError, match="spill or overlap"):
                ddr.decode(p, cmd, bad)
    if header>=33:
        assert row["peak_metadata_reads"] == row["mixed_reads"] == row["metadata_stall_cycles"] == 0
        for index in range(30, 33):
            bad = raw + [0]*(128+64)
            bad[index] = 1
            with pytest.raises(net.NetError, match="repair prefetch"):
                ddr.decode(p, cmd, bad)
        traffic = raw + [0]*(128+64)
        traffic[3], traffic[20], traffic[22] = 32, 2, 4
        traffic[27], traffic[30:33] = 16, [4, 3, 17]
        if header == 41:
            traffic[13] = 148
            traffic[33:41] = [84, 32, 1, 2, 49, 5, 11, 23]
            for index in (33,34,35,36,40):
                bad = traffic.copy()
                bad[index] += 100
                with pytest.raises(net.NetError, match="repair counters"):
                    ddr.decode(p, cmd, bad)
        sample, _ = ddr.decode(p, cmd, traffic)
        if header == 41:
            assert sample["repair_cycles"]["other"] == 15
            assert sample["repair_cycles"]["two_clock_issues"] == 23
        assert (sample["peak_metadata_reads"],sample["mixed_reads"],sample["metadata_stall_cycles"]) == (4,3,17)
        traffic[30] = 5
        with pytest.raises(net.NetError, match="repair prefetch"):
            ddr.decode(p, cmd, traffic)
    assert row["pins"] == [0, 1, 2, 3, 127] and row["peak_reads"] == 0
    assert b"error 45" in fw(*p.chunks(), cmd[:-1]+[128]).stderr
    assert b"error 45" in fw(*p.chunks(), cmd[:-1]+[256]).stderr
    with pytest.raises(ValueError):
        replace(p, variant=images.W7_DDR_MIG).command(73,16,[0,1,2,3,4])
    with pytest.raises(ValueError):
        p.command(73,16,[0,1,2,3,4,5])


def test_net_snapshot_isolation(tmp_path):
    from ssafpga import Model
    import os
    path = tmp_path/"snap.net"
    text = ("begin species\n1 A 4\n2 B 0\nend species\n"
            "begin reactions\n1 1 2 1.0\nend reactions\n"
            "begin groups\n1 all 1,2\nend groups\n")
    path.write_text(text)
    stamp = path.stat().st_mtime_ns
    a = Model.load(path)
    a.network.x0[0] = 8
    a.network.reactions[0].reactants.clear()
    a.network.groups["all"].clear()
    b = Model.load(path)
    assert b.network.x0==[4,0] and b.network.reactions[0].reactants=={0:1}
    assert b.network.groups["all"] and a.ir.to_json()==b.ir.to_json()
    path.write_text(text.replace("1.0", "2.0"))
    os.utime(path,ns=(stamp,stamp))
    assert Model.load(path).network.reactions[0].c==2.


def test_mig_replay_after_discard(monkeypatch, model):
    p = replace(model, variant=images.W7_DDR_MIG)
    cmd = p.command(73, 2, [0], first=16)
    hot = (2600 << 12) | 2625
    cool = (1 << 24) | (2625 << 12) | 2625
    fail = SimpleNamespace(status=net.ST_ERROR, err=(51, hot), wall_s=.3)
    reset = SimpleNamespace(status=net.ST_DONE, out=[hot, cool], wall_s=.7)
    raw = [15,0,0,0,10,5,0,ddr.PROPOSALS,0,0,2,2,0,0,5,4,4096,0,
           cool,cool,0,3,10,5,1,2,3,4]
    success = SimpleNamespace(status=net.ST_DONE, records=2, events=10, drain_s=.1,
                              wall_s=.12, udp={}, out=raw)
    sent = []
    replies = iter([fail, reset, success, fail, reset, fail,
                    SimpleNamespace(status=net.ST_ERROR, err=(46,4))])
    def job(link, words, **kwargs):
        sent.append(words)
        return next(replies)
    monkeypatch.setattr(ddr, "require_idle", lambda *args: None)
    monkeypatch.setattr(net, "run_job", job)
    ticks = iter([0., 1.12, 2., 3.])
    monkeypatch.setattr(ddr, "time", SimpleNamespace(perf_counter=lambda: next(ticks)))
    row, counts = ddr.run(None, p, 73, 2, [0], first=16)
    assert counts == [1,2,3,4] and row["recalibrated"]
    assert row["wall_s"] == 1.12 and row["wall_events_s"] == 10/1.12
    assert row["thermal_replay"]["discarded_s"] == .3
    assert sent == [cmd, [ddr.THERMAL,1,0,0], cmd]
    with pytest.raises(ddr.ThermalDrift):
        ddr.run(None, p, 73, 2, [0], first=16)
    assert sent[3:] == sent[:3]
    with pytest.raises(net.NetError, match="46"):
        ddr.run(None, p, 73, 2, [0], first=16)
    assert sent[6:] == [cmd]


def test_direct_ddr_protocol(model):
    hp = replace(model, variant=images.W7_DDR_HP)
    auto = replace(model, variant=images.W7_DDR_AUTO)
    expected = (images.W7_DDR_WINDOW, images.W7_DDR_EXT, images.W7_DDR_SPARSE, images.W7_DDR_OVERLAP, images.W7_DDR_PARALLEL, images.W7_DDR_VOLUME, images.W7_DDR_INCREMENTAL, images.W7_DDR_THIN, images.W7_DDR_ENVELOPE, images.W7_DDR_GROUPS, images.W7_DDR_COMPILED, images.W7_DDR_RESIDENT, images.W7_DDR_OFFSET, images.W7_DDR_RESTORE, images.W7_DDR_RAPID, images.W7_DDR_GUARD, images.W7_DDR_COMPACT, images.W7_DDR_II2, images.W7_DDR_BURST, images.W7_DDR_QUAD, images.W7_DDR_PAIR, images.W7_DDR_PREFETCH, images.W7_DDR_WIDE, images.W7_DDR_FLOW, images.W7_DDR_PIPE, images.W7_DDR_MIG, hp.variant, auto.variant)
    assert w7.DDR_IMAGES[:len(expected)] == expected
    assert images.W7_SERVERS[hp.variant] == 14
    assert images.RELEASES[hp.variant] in w7.SUPPORTED_IDS
    assert list(hp.chunks()) == list(auto.chunks())
    cmd = hp.command(73, 2, [0])
    assert cmd == auto.command(73, 2, [0])
    raw = [15,0,0,0,10,5,0,ddr.PROPOSALS,0,0,2,2,1,0,5,4,4096,1,10,5,1,2,3,4]
    row, counts = ddr.decode(hp, cmd, raw)
    assert counts == [1,2,3,4]
    assert row["descriptor_reads"] == 5 and row["cold_refreshes"] == 0
    assert row["reused_list"] and row["setup_bytes"] == 4096
    assert ddr.decode(auto, cmd, raw[:16]+raw[18:])[0]["cold_refreshes"] == 5
    raw[14] -= 1
    with pytest.raises(net.NetError, match="descriptor read"):
        ddr.decode(hp, cmd, raw)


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
    activations = iter([True, False, False, False])
    monkeypatch.setattr(w7, "activate", lambda *a, **kw: next(activations))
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
    assert engine.prepare(p)
    one = engine.run(p, 17, 73)
    assert one.info["programmed"]
    assert one.n == 32 and one.work == 10 and one.info["upload_s"] == .2
    two = engine.run(p, 16, 73, first=32)
    assert not two.info["programmed"] and two.info["upload_s"] == 0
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


@pytest.fixture(scope="module")
def ext_capture(tmp_path_factory):
    flags = "PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 WINDOW COMPACT GUARD EXT"
    return build(tmp_path_factory, "-DW7_CAPTURE", *["-DSSA_W7_"+flag for flag in flags.split()])


@pytest.mark.parametrize("dense,n", [(False, 4096), (True, 4096), (True, 2049)])
def test_ext_native_population_frames(ext_capture, dense, n):
    # Cover the maximum address, the high count bit and partial final words.
    initial = [0x800001 if dense else 0]*n
    initial[-1] = 0xffffff
    netw = Network("boundary", list(map(str, range(n))), initial,
                   [Reaction({n-1: 1}, {}, 1.e-9, 1.e-9, "1e-9")], {})
    model = SimpleNamespace(network=netw)
    with pytest.raises(ValueError, match="2048"):
        ddr.compile_model(model, .001, variant=images.W7_DDR_GUARD, cache=False)
    p = ddr.compile_model(model, .001, variant=images.W7_DDR_EXT, cache=False)
    slots = 16 if n == 4096 else 1
    cmd = p.command(73, slots, ddr.SOFTWARE)
    answer = ext_capture(*p.chunks(), cmd)
    answer.check_returncode()
    raw = [v for v, in struct.iter_unpack("<I", answer.stdout)]
    assert raw[10] >> 16 == (2 if dense else 1)
    assert len(raw) < 59392
    assert ddr.decode(p, cmd, raw)[1] == initial*slots
    for invalid in (raw[:-1], raw+[0]):
        with pytest.raises(net.NetError):
            ddr.decode(p, cmd, invalid)


def test_ext_batch_round_trip(ext_capture, monkeypatch, model):
    p = replace(model, variant=images.W7_DDR_EXT)
    monkeypatch.setattr(ddr, "require_idle", lambda *_: None)
    def submit(link, cmd):
        assert cmd[:2] == [ddr.BATCH, 3]
        assert cmd[2:] == sum((p.command(73, 16, first=32+16*i) for i in range(3)), [])
        answer = ext_capture(*p.chunks(), cmd)
        answer.check_returncode()
        raw = [v for v, in struct.iter_unpack("<I", answer.stdout)]
        # Simulate the mailbox ending at a group boundary. Mock hardware
        # has no timer or activity, supply deterministic elapsed ticks.
        pos = 0
        for _ in range(2):
            raw[pos+2] = 500
            pos += raw[pos]+4
        return SimpleNamespace(records=32, events=0, wall_s=.03, drain_s=1000/net.GT_HZ,
                               out=raw[:pos], udp={"retries": 1})
    monkeypatch.setattr(ddr, "submit", submit)
    groups = ddr.run_groups(None, p, 73, 48, first=32)
    assert [r["request"] for r, _ in groups] == [1, 0]
    assert [r["udp"]["retries"] for r, _ in groups] == [1, 0]
    assert all(len(x) == 16*len(p.lane.initial) for _, x in groups)


@pytest.fixture(scope="module")
def sparse_capture(tmp_path_factory):
    flags = "PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 WINDOW COMPACT GUARD EXT SPARSE"
    return build(tmp_path_factory, "-DW7_CAPTURE", *["-DSSA_W7_"+flag for flag in flags.split()])


def test_overlap_native_profile(tmp_path_factory, monkeypatch):
    from ssafpga import w7_refine
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP")
    capture = build(tmp_path_factory, "-DW7_CAPTURE", *["-DSSA_W7_"+s for s in flags.split()])
    monkeypatch.setenv("SSA_W7_OVERLAP", "1")
    for initial in ([1], [100]):
        assert w7.ddr_candidates(initial)[0] == images.W7_DDR_OVERLAP
    p = replace(sparse_program(), variant=images.W7_DDR_OVERLAP)
    assert p.policy == "sparse" and w7.pl_hz(p.variant) == 1e9/6
    cmd = p.command(17, 16, [0])
    reply = capture(*p.chunks(), cmd)
    reply.check_returncode()
    raw = [v for v, in struct.iter_unpack("<I", reply.stdout)]
    assert len(raw) == 41+3*len(p.sizes)+16
    assert not any(raw[41:47])
    raw[3], raw[6], raw[33], raw[34], raw[13] = 7, 2, 14, 7, 24
    raw[41:43], raw[44:46] = [3, 4], [0, 2]
    row, final = ddr.decode(p, cmd, raw)
    assert final == [0]*32
    info = {}
    w7_refine.finish(SimpleNamespace(program=p), None, info, [row, row])
    assert info["block_profile"]["block_updates"] == [6, 8, 0]
    assert info["block_profile"]["block_patches"] == [0, 4, 0]
    assert info["repair_cycles"]["issue"] == 14
    for i in (41, 43, 44, 46):
        bad = raw.copy()
        bad[i] += 1
        with pytest.raises(net.NetError, match="W7 block"):
            ddr.decode(p, cmd, bad)
    raw[41:43] = [6, 1]
    with pytest.raises(net.NetError, match="exceed updates"):
        ddr.decode(p, cmd, raw)


@pytest.mark.skipif(not EXE.is_file(), reason="requires lane_b.exe")
@pytest.mark.parametrize("policy", ["sparse", "legacy"])
def test_repair_oracle(policy):
    p = sparse_program(bounds=policy)
    ref = p.lane.run(16, 73, first=5, deferred=True, repair_profile=True)
    evaluated = ref.pop("evaluated")
    patched = ref.pop("patched")
    cleared = ref.pop("zero_patches")
    zeros = ref.pop("zero_products")
    assert 0 <= cleared <= min(zeros, sum(patched))
    assert zeros-cleared <= sum(evaluated)-sum(patched)
    assert sum(evaluated) == ref["updates"] > 0
    assert len(evaluated) == len(p.order)
    assert all(a >= b for a, b in zip(evaluated, patched, strict=True))
    assert ref == p.lane.run(16, 73, first=5, deferred=True)


def test_parallel_native_profile(tmp_path_factory, monkeypatch):
    from ssafpga import w7_refine
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP PARALLEL")
    capture = build(tmp_path_factory, "-DW7_CAPTURE", *["-DSSA_W7_"+s for s in flags.split()])
    monkeypatch.setenv("SSA_W7_PARALLEL", "1")
    for initial in ([1], [100]):
        assert w7.ddr_candidates(initial)[0] == images.W7_DDR_PARALLEL
    p = replace(sparse_program(), variant=images.W7_DDR_PARALLEL)
    assert w7.pl_hz(p.variant) == 1e9/6
    cmd = p.command(17, 16, [0])
    reply = capture(*p.chunks(), cmd)
    reply.check_returncode()
    raw = [v for v, in struct.iter_unpack("<I", reply.stdout)]
    assert len(raw) == 44+3*len(p.sizes)+16
    assert not any(raw[41:50])
    raw[3], raw[6], raw[33], raw[40], raw[13] = 7, 2, 7, 1, 24
    raw[41:44] = [5, 1, 4]
    raw[44:47], raw[47:50] = [3, 4, 0], [0, 2, 0]
    row, final = ddr.decode(p, cmd, raw)
    assert final == [0]*32
    info = {}
    w7_refine.finish(SimpleNamespace(program=p), None, info, [row, row])
    assert info["parallel_repair"] == dict(zero_products=10, zero_patches=2,
                                           multiplies=4, adjacent_issues=8)
    assert info["block_profile"]["block_updates"] == [6, 8, 0]
    assert info["block_profile"]["block_patches"] == [0, 4, 0]
    for i, v in ((41, 7), (42, 3), (43, 7), (41, 0), (34, 1), (47, 2)):
        bad = raw.copy()
        bad[i] = v
        with pytest.raises(net.NetError):
            ddr.decode(p, cmd, bad)


def test_volume_native(tmp_path_factory):
    from ssafpga.w7_volume import schedule, Volume
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP PARALLEL VOLUME")
    capture = build(tmp_path_factory, "-DW7_CAPTURE", *["-DSSA_W7_"+s for s in flags.split()])
    p = replace(sparse_program(), variant=images.W7_DDR_VOLUME)
    plan = schedule(p, {2: (Volume(2.), -1), 3: (Volume(.5, "linear"), 1)}, 3)
    cmd = plan.command(512)
    result = capture(*p.chunks(), cmd, p.command(512,16,p.pins))
    result.check_returncode()
    raw = [v for v, in struct.iter_unpack("<I", result.stdout)]
    frame = 44+3*len(p.sizes)+16
    assert len(raw) == 30+2*frame
    assert raw[30+12] == raw[30+frame+12] == 0  # No stale warm tables.
    for index, value in [(1,0), (2,256), (3,0), (4,255), (6,0), (8,ddr.STAGE)]:
        bad = cmd.copy()
        bad[index] = value
        assert capture(*p.chunks(),bad).returncode
    assert capture(*p.chunks(),cmd[:-1]).returncode


def test_boundary_native(tmp_path_factory):
    from ssafpga import w7_thinning
    from ssafpga.w7_volume import schedule, Volume
    from study.w7_volume_board import case
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP PARALLEL VOLUME INCREMENTAL THIN ENVELOPE")
    capture = build(tmp_path_factory, "-DW7_CAPTURE", *["-DSSA_W7_"+s for s in flags.split()])
    p = replace(sparse_program(),variant=images.W7_DDR_INCREMENTAL)
    plan = schedule(p,{2:(Volume(2.),-1),3:(Volume(.5,"linear"),1)},4)
    cmd = plan.command(14)
    result = capture(*p.chunks(),cmd,cmd)
    result.check_returncode()
    raw = [v for v, in struct.iter_unpack("<I",result.stdout)]
    size = len(raw)//2
    for i in (0,size):
        assert raw[i+10:i+60:15] == [0,1,1,1]
        assert raw[i+11] == len(p.order)
        assert all(2 <= x <= len(p.order) for x in raw[i+26:i+60:15])

    model, T, laws, _ = case("Lu",None)
    thin = w7_thinning.compile_model(model,T,laws)
    p = thin.program
    cmd = thin.command(23)
    plain = p.command(23,16,p.pins)
    other = cmd.copy()
    other[5] += 1
    result = capture(*p.chunks(),cmd,cmd,other,plain)
    result.check_returncode()
    raw = [v for v, in struct.iter_unpack("<I",result.stdout)]
    assert raw[12::len(raw)//4] == [0,1,0,0]
    for i,value in [(1,0),(2,4),(3,0),(4,3),(5,0),(6,0x80000000),(len(thin.header),ddr.STAGE)]:
        bad = cmd.copy()
        bad[i] = value
        assert capture(*p.chunks(),bad).returncode, i
    assert capture(*p.chunks(),cmd[:-1]).returncode

    from ssafpga import w7_envelope
    plan = w7_envelope.compile_model(model,T,laws,steps=4)
    p = plan.program
    cmd = plan.schedule.command(71)
    single = plan.base.command(71)
    result = capture(*p.chunks(),single,cmd,single)
    result.check_returncode()
    raw = [v for v, in struct.iter_unpack("<I",result.stdout)]
    size = (len(raw)-4*15)//3
    assert raw[12] == raw[-size+12] == 0
    assert raw[size+10:size+60:15] == [0,1,1,1]
    for i,value in [(2,4),(4,3),(6,0),(7,0),(8,0x80000000),(6+514+6,1)]:
        bad = cmd.copy()
        bad[i] = value
        assert capture(*p.chunks(),bad).returncode, i
    assert capture(*p.chunks(),cmd[:-1]).returncode


def sparse_program(x0=(1, 0), bounds="auto"):
    # Interleaved disappearance/reappearance, a repeated factor and a
    # source. Shared minima are often zero even when one slot is active.
    reactions = [Reaction(a, b, c, c, str(c)) for a, b, c in [
        ({0: 1}, {1: 1}, 3.), ({1: 1}, {0: 1}, 2.), ({0: 2}, {}, 1.),
        ({}, {0: 1}, 1.), ({1: 1}, {}, .5)]]
    nw = Network("boundary", ["x", "y"], list(x0), reactions, {})
    return ddr.compile_model(SimpleNamespace(network=nw), 2., 2, images.W7_DDR_SPARSE,
                             cache=False, bounds=bounds)


@pytest.mark.skipif(not EXE.is_file(), reason="requires lane_b.exe")
@pytest.mark.parametrize("slots", [1, 5, 16])
@pytest.mark.parametrize("initial", [(1, 0), (7, 8)])
def test_sparse_oracles(sparse_capture, slots, initial):
    p = sparse_program(initial)
    assert p.policy == "sparse"
    assert [p.lane.upper(i) for i in (0, 1, 7, 8, 9, 10, 11, 0xffffff)] == [0, 1, 7, 9, 10, 11, 13, 0xffffff]
    cmd = p.command(81, slots, ddr.SOFTWARE, first=9)
    assert cmd[5] & 128
    ref = p.lane.run(slots, 81, trace=True, deferred=True, first=9)
    assert p.lane.reference(slots, 81, deferred=True, first=9) == (ref["trace"], ref["final"])
    answer = sparse_capture(*p.chunks(), cmd)
    answer.check_returncode()
    row, final = ddr.decode(p, cmd, [v for v, in struct.iter_unpack("<I", answer.stdout[8:])])
    row["events"], = struct.unpack("<Q", answer.stdout[:8])
    validate(row, final, ref, p.sizes)


def test_sparse_priority_and_preflight(monkeypatch):
    assert w7.pl_hz(images.W7_DDR_SPARSE) == 1e9/6
    assert w7.pl_hz(images.W7_DDR_EXT) == 200e6
    monkeypatch.setenv("SSA_MODEL_CACHE", "off")
    for initial, preferred in [([0, 16], images.W7_DDR_SPARSE), ([0, 17], images.W7_DDR_EXT)]:
        options = w7.ddr_candidates(initial)
        assert options[0] == preferred and sorted(options) == sorted(w7.DDR_IMAGES)
        extended = w7.ddr_candidates(initial, images.EXTENDED_IMAGES)
        assert extended[0] == preferred
        network = Network("counts", ["x", "y"], initial, [Reaction({}, {0: 1}, 1., 1., "1")], {})
        problem = E.Problem(SimpleNamespace(network=network), 1.)
        engine = E.BoardB()
        engine.variant = images.W7_DDR_SPARSE
        assert engine.compile(problem).sparse_bounds == (preferred == engine.variant)


@pytest.mark.parametrize("n", [513, 2050])
def test_fixed_ddr_and_offline_plans_select_the_same_image(tmp_path, monkeypatch, n):
    from ssafpga import partition
    monkeypatch.setenv("SSA_IMAGE_STORE", str(tmp_path))
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path/"cache"))
    monkeypatch.setattr(E.BoardB, "probe", lambda *_: True)
    monkeypatch.setattr(w7, "image", lambda *args: None)
    for variant in (images.W7_DDR_WINDOW, images.W7_DDR_EXT, images.W7_DDR_SPARSE):
        (tmp_path/variant).mkdir()
    board = E.BoardB()
    for count, target, policy in [(9, images.W7_DDR_EXT, "legacy"),
                                  (8, images.W7_DDR_SPARSE, "sparse"),
                                  (9, images.W7_DDR_EXT, "legacy")]:
        nw = Network("same", list(map(str, range(n))), [count]*n,
                     [Reaction({0: 1}, {1: 1}, 1., 1., "1")], {})
        model = SimpleNamespace(network=nw, name=nw.name, species=nw.species)
        p = E.Problem(model, 1.)
        plan = partition(model, 1.)
        assert board.eligible(p) is None
        assert board.variant == plan["image"] == target
        assert board.program.policy == plan["bounds"] == policy


def test_mixed_reactants_ignore_spectators_and_disabled_channels(tmp_path, monkeypatch):
    from ssafpga import partition
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path))
    # One very abundant reactant, two rare ones, a constant catalyst,
    # a product-only sink and a disabled decay. Repeated factors count once.
    x = [5000, 2, 3, 40000, 10000, 50000]
    reactions = [Reaction(a, b, c, c, str(c)) for a, b, c in [
        ({0: 1}, {1: 1}, 1.), ({1: 2}, {2: 1}, 1.),
        ({2: 1, 3: 1}, {3: 1, 4: 1}, .001), ({5: 1}, {}, 0.)]]
    model = SimpleNamespace(network=Network("mixed", list("abcdef"), x, reactions, {}))
    profile = w7.copy_profile(x, reactions=reactions)
    assert not w7.low_copy(x)
    assert profile["dynamic_reactants"] == profile["occupied"] == 3
    assert profile["score"] == 3 and profile["sparse"]
    plan = partition(model, 1., capacity=2)
    assert plan["copy_profile"] == profile and plan["image"] == images.W7_DDR_SPARSE
    p = ddr.compile_model(model, 1., 2, variant=plan["image"])
    assert p.cache_status == "hit" and p.policy == "sparse"
    assert w7.copy_profile(x, channels=reversed(p.lane.channels)) == profile
    # Bringing a fourth, abundant pool into play changes both the policy
    # and the initial upper rates of channels untouched by the edit.
    dense = p.reprice({3: replace(reactions[3], c=1.)})
    assert dense.policy == "legacy"
    assert dense.upper_total == replace(dense).upper_total
    restored = dense.reprice({3: reactions[3]})
    assert restored.policy == "sparse" and restored.upper_total == p.upper_total
    assert replace(p, bounds="legacy").reprice({3: replace(reactions[3], c=1.)}).policy == "legacy"


def test_empty_reactants_and_inert_padding():
    r = Reaction({0: 1}, {1: 1}, 1., 1., "1")
    x = [17] + [0]*100
    # The unused zeros cannot turn an active dense pool into a sparse job.
    assert w7.low_copy(x) and not w7.copy_profile(x, reactions=[r])["sparse"]
    pair = [r, replace(r, reactants={1: 1}, products={0: 1})]
    assert w7.copy_profile(x, reactions=pair)["score"] == 8.5
    x[0] = 16
    assert w7.copy_profile(x, reactions=pair)["sparse"]
    x[0] = 0
    assert w7.copy_profile(x, reactions=pair)["score"] == 0


def test_sparse_policy_switch(sparse_capture):
    from ssafpga import ddr_cache
    p = sparse_program()
    legacy = replace(p, bounds="legacy")
    assert p.lane.sparse_bounds and not legacy.lane.sparse_bounds
    assert legacy.upper_total > p.upper_total
    assert p.ticket == legacy.ticket and p.identity == legacy.identity
    assert ddr_cache.feedback_path(p, 16) != ddr_cache.feedback_path(legacy, 16)
    assert sparse_program((500, 0)).policy == "legacy"
    assert sparse_program((500, 0), "sparse").policy == "sparse"
    with pytest.raises(ValueError):
        replace(p, variant=images.W7_DDR_EXT, bounds="sparse")
    with pytest.raises(ValueError):
        replace(p, bounds="bad")
    # Mock HP0 emits headers and 16 all-zero mask words, with no events.
    cmds = [q.command(17, 16, [0]) for q in (p, p, legacy, legacy, p)]
    reply = sparse_capture(*p.chunks(), *cmds)
    reply.check_returncode()
    width = 41 + len(p.sizes) + 16
    raw = [v for v, in struct.iter_unpack("<I", reply.stdout)]
    assert raw[12::width] == [0, 1, 0, 1, 0]
    bad = cmds[0].copy()
    bad[5] |= 256
    assert b"error 44" in sparse_capture(*p.chunks(), bad).stderr


def test_restore_commands(tmp_path_factory):
    """Run the actual warm builder and compare every changed payload with a cold load."""
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP PARALLEL VOLUME INCREMENTAL THIN "
             "ENVELOPE GROUPS COMPILED RESIDENT OFFSET RESTORE")
    capture = build(tmp_path_factory,"-DW7_CAPTURE","-DW7_CAPTURE_RESTORE",*["-DSSA_W7_"+s for s in flags.split()])
    r = Reaction({0:1},{0:1},.125,.125,"k")
    nw = Network("restore",["a","b","c"],[5,8,0],[r]*4101,{})
    p = ddr.compile_model(SimpleNamespace(network=nw),1.,4096,images.W7_DDR_RESTORE,
                          cache=False,bounds="legacy")
    assert p.sizes==[4096,5]
    q = p.reprice({p.order[j]:replace(r,c=.25) for j in (64,65,4099)},profile=dict(sparse=False))

    def frames(*requests):
        result = capture(*requests)
        result.check_returncode()
        raw = result.stdout
        while raw:
            size, = struct.unpack_from("<I",raw)
            writes = {}
            data = [0]*6
            for value,reg in struct.iter_unpack("<II",raw[4:4+size*8]):
                if 16<=reg<=21:
                    data[reg-16]=value
                elif reg in (3,4,5,6,7,24,27,31,35):
                    payload = data[:1] if reg==3 else data[4:] if reg in (27,35) else (
                        data[:] if reg in (7,24) else data[:2])
                    assert value not in writes.setdefault(reg,{})
                    writes[reg][value]=payload
            yield writes,struct.unpack_from("<5I",raw,4+size*8)
            raw = raw[24+size*8:]

    launch = p.command(73,3,[0,1])
    target = q.command(74,5,[0,1])
    (_,cold),(warm,counters) = frames(*p.chunks(),launch,q.rate_request,target)
    (full,_), = frames(*q.chunks(),target)
    assert cold[:2]==(9,3)
    # Two changed endpoints and every population of two newly active slots.
    assert set(warm[3])=={0,8193,12288,12289,12290,16384,16385,16386}
    affected = set(range(64,128)) | set(range(4032,4096)) | set(range(4096,4101))
    assert set(warm[7])==set(warm[24])=={64,65,4099}
    assert set(warm[35])==set(warm[27])==affected-set(warm[7])
    assert set(warm[31])=={1,63,64}
    assert set(warm[5])=={1,2,4,8,16,32,64}
    expected = set()
    for j in affected:
        leaf = 4096+j%4096
        while leaf>1:
            if not leaf%2:
                expected.add((j//4096)*4096+leaf//2)
            leaf//=2
    assert set(warm[6])==expected
    assert counters==(8,3,len(expected)+7,len(affected),0)
    for reg,values in warm.items():
        for key,data in values.items():
            reference = full[{27:24,35:7}.get(reg,reg)][key]
            assert data==reference[-len(data):]
    # Replacing a pin restores its complete bank. A second repeat reuses the
    # group command stream. A rate edit must retire that cached group.
    switched = p.command(76,3,[1,0])
    t = p.reprice({p.order[4095]:replace(r,c=.375)},profile=dict(sparse=False))
    edit = t.command(76,3,[1,0])
    _,(moved,move_counts),(a,ac),(b,bc),(patched,pc),(reset,reset_counts) = frames(
        *p.chunks(),launch,switched,switched,switched,t.rate_request,edit,edit)
    assert len(moved[7])==4101 and 35 not in moved and move_counts[0]==2
    assert a==b and ac[-1]==0 and bc[-1]==1
    assert pc[-1]==0 and patched[7][8191]==reset[7][8191]
    # The sixth launch simulates a temperature drift and reloads all slots.
    assert reset_counts==cold and len(reset[3])==9


def test_offset_firmware(tmp_path_factory):
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP PARALLEL VOLUME INCREMENTAL THIN "
             "ENVELOPE GROUPS COMPILED RESIDENT OFFSET")
    capture = build(tmp_path_factory,"-DW7_CAPTURE","-DW7_CAPTURE_OFFSET",
                    *["-DSSA_W7_"+s for s in flags.split()])
    lhs = {0:1}
    r = Reaction(lhs,lhs,.125,.125,"k")
    nw = Network("capacity",["a"],[5],[r]*61440,{})
    p = ddr.compile_model(SimpleNamespace(network=nw),1.,4096,images.W7_DDR_OFFSET,
                          cache=False,bounds="legacy")
    def change(program,positions,c):
        return program.reprice({p.order[j]:replace(r,c=c) for j in positions},
                               profile=dict(sparse=False))
    def run(program):
        return program.command(73,16,p.pins)
    # Two patches, no intervening launch. Both halves of one pair, a gap,
    # a bitmap-word boundary, the spill boundary and the final record.
    q = change(p,[0,1,3,30,24574,24576,61439],.25)
    t = change(q,[4,32,24579],.375)
    result = capture(*p.chunks(),run(p),q.rate_request,t.rate_request,run(t))
    result.check_returncode()
    spans = [tuple(map(int,line.split())) for line in result.stderr.splitlines()]
    assert spans==[(0,3),(15,2),(12287,3),(46080,2),(30719,1),(64511,1)]
    assert sum(n for _,n in spans)==12
    # A transfer on the very last pair must not write its predecessors.
    last = change(p,[61439],.5)
    result = capture(*p.chunks(),run(p),last.rate_request,run(last))
    result.check_returncode()
    assert result.stderr.splitlines()==[b"30719 1",b"64511 1"]
    # A parked source requires a full rebuild instead of a partial transfer.
    cold = capture(*p.chunks(),*q.chunks(),last.rate_request,run(last))
    cold.check_returncode()
    assert not cold.stderr


def test_resident_firmware(tmp_path_factory):
    from ssafpga import w7_envelope as E
    from study.w7_volume_board import case
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP PARALLEL VOLUME INCREMENTAL THIN ENVELOPE GROUPS COMPILED RESIDENT")
    capture = build(tmp_path_factory,"-DW7_CAPTURE",*["-DSSA_W7_"+s for s in flags.split()])
    plan = E.compile_model(*case("Lu",None)[:3],variant=images.W7_DDR_RESIDENT,steps=1,cache=False)
    p = plan.program
    variants = [plan.with_rates({0:11+i}).program for i in range(17)]
    def activate(q):
        return [ddr.ACTIVATE,q.ticket,len(q.words),*q.identity]
    def checks(*commands):
        r = capture(*commands)
        r.check_returncode()
        return [x for x, in struct.iter_unpack("<I",r.stdout)]
    chunks = [next(q.chunks()) for q in variants]
    a = next(p.chunks())
    assert checks(activate(p),a,activate(p),chunks[0],activate(p),activate(p))==[0,1,2,1]
    assert checks(*chunks[:16],activate(variants[0]),chunks[16],activate(variants[1]),
                  activate(variants[0]),activate(variants[16]))==[2,0,2,2]
    # A transfer interrupted after its first chunk cannot be activated.
    piece = a[:20]
    rest = [*a[:2],13,*a[3:7],*a[20:]]
    assert checks(piece,activate(p),rest,activate(p))==[0,1]
    assert capture(a,rest).returncode
    q = variants[1]
    patch = q.rate_request
    assert checks(a,chunks[0],patch,activate(p),activate(q))==[*q.words,2,2]
    assert b"error 43" in capture(chunks[1],patch).stderr
    for idx in (1,2,3,4,5,6):
        bad = list(patch)
        bad[idx] ^= 1
        assert b"error 43" in capture(a,bad).stderr
    for bad in (patch[:-1],(*patch,*patch[-2:]),(*patch[:-2],len(p.order),0),
                (*patch[:-1],0x40000000)):
        assert capture(a,bad).returncode
    warm = checks(a,plan.base.command(1),patch,activate(p),activate(q))
    assert warm[-len(q.words)-2:]==[*q.words,2,2]


@pytest.mark.parametrize("variant",[images.W7_DDR_GROUPS,images.W7_DDR_RESTORE,images.W7_DDR_RAPID])
def test_group_firmware(tmp_path_factory,variant):
    from ssafpga import w7_envelope as E, w7_groups as G
    from study.w7_volume_board import case
    flags = ("PROPOSALS DDR_AUTO DDR_HP MIG PIPE FLOW WIDE PREFETCH PAIR QUAD BURST II2 "
             "WINDOW COMPACT GUARD EXT SPARSE OVERLAP PARALLEL VOLUME INCREMENTAL THIN ENVELOPE GROUPS COMPILED")
    if variant in images.RESTORE_IMAGES:
        flags+=" RESIDENT OFFSET RESTORE"
        if variant==images.W7_DDR_RAPID:
            flags+=" RAPID"
    capture = build(tmp_path_factory, "-DW7_CAPTURE", "-DW7_CAPTURE_STREAMS",
                    *["-DSSA_W7_"+s for s in flags.split()])
    model,T,laws,_ = case("Lu",None)
    for n,slots in ((1,16),(8,3),(32,16)):
        plan = E.compile_model(model,T,laws,variant=variant,steps=n).schedule
        chunks = list(plan.program.chunks())
        probe = [ddr.PROBE,plan.program.ticket,len(plan.program.words),*plan.program.identity]
        wrong = []
        for index in range(1,len(probe)):
            other = probe.copy()
            other[index] ^= 1
            wrong.append(other)
        replies = capture(probe,*chunks,probe,*wrong,probe)
        replies.check_returncode()
        assert struct.unpack("<9I",replies.stdout)==(0,1,0,0,0,0,0,0,1)
        assert capture(*chunks,probe[:-1]).returncode
        seeds = [14,19,2**64-1]
        cmd,template,count = G.command(plan,seeds,slots,17)
        assert count==3 and len(cmd)==len(template)+11
        r = capture(*chunks,cmd)
        r.check_returncode()
        raw = [v for v, in struct.iter_unpack("<I",r.stdout)]
        pos = 0
        for i in range(3):
            assert raw[pos] >= 44
            if variant in images.RESTORE_IMAGES:
                start = pos+5
                size = len(plan.program.lane.initial)
                if n>1:
                    assert raw[start+15]==slots*size
                    assert all(raw[start+19*w+15]==0 for w in range(1,n))
                    start+=19*n
                pop,bounds,nodes,hot = raw[start+44:start+48]
                if n>1:
                    assert pop==0 and bounds==size
                elif not i:
                    assert pop==slots*size and bounds==size and hot==len(plan.program.order)
                else:
                    assert pop==sum(x!=0 for x in plan.program.lane.initial)*slots
                    assert bounds==nodes==hot==0
            pos += raw[pos]+5
        assert raw[pos:] == plan.command(seeds[-1],slots,17)
        for index,value in ((1,0),(1,257),(2,0),(2,2**32-1),(3,ddr.BATCH)):
            bad = cmd.copy()
            bad[index] = value
            assert capture(*chunks,bad).returncode
        assert capture(*chunks,cmd[:-4]+[0]*4).returncode
        assert capture(*chunks,cmd[:-1]).returncode
