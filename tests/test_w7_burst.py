"""Large programmable models and session repricing without a connected board."""
from types import SimpleNamespace
from dataclasses import replace
import struct
import zlib

import pytest

from ssafpga import Session, ddr, ddr_cache, images, net


@pytest.fixture
def session(tmp_path, monkeypatch):
    monkeypatch.setenv("SSA_MODEL_CACHE", str(tmp_path))
    path = tmp_path/"rates.net"
    count = 8192
    with path.open("w") as f:
        print("begin species\n1 A 300\n2 B 300\nend species\nbegin reactions", file=f)
        for j in range(count):
            print(j+1, "1,1 2" if j%2 else "2 1", ".0001", file=f)
        print("end reactions", file=f)
    with Session(path, .01) as s:
        b = s._board
        b.variant = images.W7_DDR_BURST
        b.problem = s._problem
        b.program = ddr.compile_model(b.problem, .01, variant=b.variant)
        yield s


def test_rates(session, monkeypatch):
    base = session._board.program
    initial = session._problem.network.reactions[1].c
    session.update_rates({1: .004, 8191: .002})
    q = session._board.program
    assert q.positions is base.positions
    assert q.rate_request[:7] == (ddr.RATES, base.ticket, len(base.words), *base.identity)
    assert q.ticket == zlib.crc32(struct.pack(f"<{len(q.words)}I", *q.words))
    assert q.identity != base.identity and q.payload != base.payload
    assert session._problem.network.reactions[1].k_bng == .002
    fresh = ddr.LaneB.compile(session._problem.network, .01)
    assert q.lane.channels == [fresh.channels[j] for j in q.order]
    assert q.lane.channels[q.positions[1]].propensity([3, 0]) / 2**40 == pytest.approx(.012, rel=1e-7)
    key = session._problem._session_cache["key"]
    for bad in ({1: -1}, {8192: 1}, {1: float("nan")}, {True: 1}):
        with pytest.raises(ValueError):
            session.update_rates(bad)
        assert session._board.program is q
    session.update_rates({8191: initial, 1: initial})
    assert session._board.program.identity == base.identity
    session.update_rates({8191: .002})
    session.update_rates({1: .004})
    assert session._problem._session_cache["key"] == key
    requests = []
    def submit(link, part):
        requests.append(part[0])
        if part[0] == ddr.RATES:
            raise ddr.StaleModel("base no longer resident")
        return SimpleNamespace(records=part[2]+len(part)-7, udp={"retries":0}, out=[])
    monkeypatch.setattr(ddr, "submit", submit)
    monkeypatch.setattr(ddr, "require_idle", lambda *a: None)
    result = ddr.upload(None, q)
    assert result["words"] == len(q.words)
    assert requests == [ddr.RATES]+[ddr.STAGE]*result["chunks"]
    session.close()
    with pytest.raises(RuntimeError):
        session.update_rates({})


def test_feedback_isolated(session):
    p = session._board.program
    old = replace(p, variant=images.W7_DDR_QUAD)
    ddr_cache.learn(p, 16, [5000,500000], [0], row=dict(
        scheduler_cycles={"cold": 10000000, "service": 1200}, restored=4096,
        load_s=.002, reused_list=True))
    assert ddr_cache.observed(old, 16) is None
    decision = p.residency(16)
    assert decision["pins"][0] == 1
    assert decision["miss_us"] == pytest.approx(.105)
    assert decision["change_cost_us"] > 1.25*len(p.order)
    ddr_cache.learn(p, 16, [1000000,1], [0,1])
    assert p.residency(16)["source"] == "reuse"
    assert p.residency(16)["pins"] == [0,1]


def test_rate_acknowledgment(session, monkeypatch):
    session.update_rates({7: .0007})
    p = session._board.program
    monkeypatch.setattr(ddr, "require_idle", lambda *a: None)
    monkeypatch.setattr(ddr, "submit", lambda *a: SimpleNamespace(records=0, out=[]))
    with pytest.raises(net.NetError, match="rate acknowledgment"):
        ddr.upload(None, p)
