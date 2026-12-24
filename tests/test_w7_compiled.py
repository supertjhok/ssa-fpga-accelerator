"""Persistent W7 programs, schedules and board-residency checks."""
from dataclasses import replace
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from ssafpga import images, ddr, ddr_cache, net, w7_envelope as E
from ssafpga.w7_volume import Volume
from study.w7_volume_board import case


@pytest.fixture
def compile_one(tmp_path,monkeypatch):
    monkeypatch.setenv("SSA_MODEL_CACHE",str(tmp_path))
    model,T,laws,_ = case("Lu",None)
    def compile_model(horizon=T,volume=laws,**options):
        return E.compile_model(model,horizon,volume,variant=images.W7_DDR_COMPILED,
                               history=False,**options)
    return compile_model,model.network,laws


def test_content_and_policy_are_part_of_key(compile_one):
    build,nw,laws = compile_one
    p = build()
    assert p.program.cache_status=="miss"
    assert build().program.cache_status=="hit"
    assert build(bounds="legacy").program.policy=="legacy"
    assert build(bounds="sparse").program.policy=="sparse"
    assert build(horizon=2).program.cache_status=="miss"
    assert build(capacity=2).program.cache_status=="miss"
    nw.reactions[0].c *= 2
    assert build().program.ticket!=p.program.ticket
    nw.reactions[0].c /= 2
    nw.x0[2] += 1
    assert build().program.cache_status=="miss"
    nw.x0[2] -= 1
    assert build().program.cache_status=="hit"
    linear = {j:(Volume(v.fold,"linear"),power) for j,(v,power) in laws.items()}
    q = build(volume=linear)
    assert q.program.cache_status=="miss"
    assert q.base.header!=p.base.header and q.program.identity==p.program.identity
    assert build(volume={1:(Volume(2.),-1)}).program.cache_status=="miss"
    assert build(volume={0:(Volume(2.),1)}).program.cache_status=="miss"
    assert build(volume={0:(Volume(1.5),-1)}).program.cache_status=="miss"


def test_program_and_schedule_disk_roundtrip(compile_one,monkeypatch):
    build,_,_ = compile_one
    original = build(steps=8)
    cmd = original.schedule.command(111,3,17)
    ddr_cache._channel_slot.cache_clear()
    def forbidden(*args,**kwargs):
        raise AssertionError("unexpected recompilation")
    monkeypatch.setattr(E,"tighten",forbidden)
    monkeypatch.setattr(E.LaneB,"compile",forbidden)
    loaded = build(steps=8)
    assert loaded.program.cache_status=="hit"
    assert loaded.schedule.command(111,3,17)==cmd
    assert loaded.schedule.command(112,3,17)!=cmd
    assert loaded.program.lane.text()==original.program.lane.text()
    loaded.program.lane.channels.clear()
    loaded.program.words.clear()
    loaded.program.order.clear()
    assert build(steps=8).schedule.command(111,3,17)==cmd
    with pytest.raises(ValueError):
        build(steps=7)


def test_damage_read_only_and_opt_out(compile_one,monkeypatch,tmp_path):
    build,_,_ = compile_one
    original = build(steps=8)
    folder = tmp_path/"envelopes"
    path = next(folder.glob("*.bin"))
    target = next(folder.glob("*.dat"))
    target.write_bytes(b"x"*target.stat().st_size)
    assert build(steps=8).schedule.tables==original.schedule.tables
    path.write_bytes(b"broken")
    assert build().program.cache_status=="miss"
    assert build(cache=False).program.cache_status=="disabled"
    def readonly(*args):
        raise PermissionError
    monkeypatch.setattr(ddr_cache,"write",readonly)
    p = build(horizon=3,steps=2)
    assert p.program.cache_status=="unavailable" and p.schedule.command(7)
    monkeypatch.setenv("SSA_MODEL_CACHE","off")
    assert build().program.cache_status=="disabled"


def test_probe_and_fallback(compile_one,monkeypatch):
    build,_,_ = compile_one
    build()
    p = build().program
    sent = []
    answers = iter([1,0,2])
    def submit(link,words):
        sent.append(words)
        records = next(answers) if words[0]==ddr.PROBE else len(p.words)
        return SimpleNamespace(records=records,flagged=0,events=0,out=[],udp=dict(retries=0))
    monkeypatch.setattr(ddr,"submit",submit)
    monkeypatch.setattr(ddr,"require_idle",lambda *args: None)
    assert ddr.upload(None,p)["chunks"]==0
    assert sent==[[ddr.PROBE,p.ticket,len(p.words),*p.identity]]
    assert ddr.upload(None,p)["chunks"]==1
    assert sent[1:]==[sent[0],*p.chunks()]
    with pytest.raises(net.NetError,match="probe"):
        ddr.upload(None,p)
    legacy = replace(p,variant=images.W7_DDR_GROUPS)
    assert ddr.upload(None,legacy)["chunks"]==1


def test_published_cache_results():
    from study.w7_compiled_board import audit
    root = Path(__file__).resolve().parents[1]/"study"/"results"
    boot = json.loads((root/"w7_compiled_bringup.json").read_text())
    assert boot["server"]==36 and boot["transport"]=="10G UDP"
    assert boot["capacity_checks"]["runs"][0]["checked"]==65536
    result = json.loads((root/"w7_compiled_board.json").read_text())
    rows = result["records"]
    assert result["summary"]==audit(rows,result["training"],result["control"])
    for order in rows["36"].values():
        for name,r in order["repeat"].items():
            if r["chosen"]==1:
                assert r["descriptor_warm"] and r["descriptor_list"]
                assert not order["restart"][name]["descriptor_warm"]
    rows["36"]["reverse"]["restart"]["Lu"]["uploaded"]["chunks"] = 0
    with pytest.raises(ValueError,match="upload"):
        audit(rows,result["training"],result["control"])
