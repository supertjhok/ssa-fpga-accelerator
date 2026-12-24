"""PS DDR model swaps and count-rate updates to programmable envelopes."""
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from ssafpga import ddr, images, net, w7_envelope as E
from study.w7_volume_board import case


def plan_for(name="Lu",steps=1):
    return E.compile_model(*case(name,None)[:3],variant=images.W7_DDR_RESIDENT,
                           steps=steps,cache=False,history=False)


@pytest.mark.parametrize("steps",[1,4,32])
@pytest.mark.parametrize("name",["Lu","Jia"])
def test_rates_match_full_compilation(steps,name,tmp_path):
    model,T,laws,_ = case(name,None)
    def compile_model():
        return E.compile_model(model,T,laws,variant=images.W7_DDR_RESIDENT,
                               steps=steps,cache=tmp_path,history=False,bounds="sparse")
    base = compile_model()
    plan = compile_model()
    assert plan.program.cache_status=="hit"
    old = base.schedule.command(1)
    edits = {j:r.c*1.2 for j,r in enumerate(model.network.reactions)}
    updated = plan.with_rates(edits)
    for j,value in edits.items():
        model.network.reactions[j].c = value
    full = compile_model()
    assert updated.program.payload==full.program.payload
    assert updated.program.upper_total==full.program.upper_total
    assert updated.schedule.command(133,3,17)==full.schedule.command(133,3,17)
    assert updated.program.rate_request[:3]==(ddr.RATES,plan.program.ticket,len(plan.program.words))
    assert updated.program.policy==plan.program.policy
    assert plan.schedule.command(1)==old and base.schedule.command(1)==old
    assert plan.with_rates({}) is plan and plan.with_rates(edits).with_rates(edits).program.ticket==full.program.ticket


def test_invalid_rates_and_chained_updates():
    plan = plan_for()
    for changes in ({-1:2.},{len(plan.program.order):1.},{0:-1.},{0:float("nan")},{0:float("inf")}):
        with pytest.raises(ValueError):
            plan.with_rates(changes)
    zero = plan.with_rates({0:0.})
    assert zero.program.lane.channels[zero.program.positions[0]].mantissa==0
    assert zero.with_rates({0:10.}).program.identity==plan.program.identity
    assert plan.with_rates({0:10.}) is plan


def test_residency_probe_and_evicted_parent(monkeypatch):
    plan = plan_for()
    q = plan.with_rates({2:123.}).program
    replies = iter([2,1,0,3])
    sent = []
    def submit(link,words):
        sent.append(words)
        if words[0]==ddr.RATES:
            raise ddr.StaleModel("evicted")
        records = next(replies) if words[0]==ddr.ACTIVATE else len(q.words)
        return SimpleNamespace(records=records,flagged=0,events=0,out=[],udp=dict(retries=0))
    monkeypatch.setattr(ddr,"require_idle",lambda *args:None)
    monkeypatch.setattr(ddr,"submit",submit)
    assert ddr.upload(None,q)["residency"]=="switched"
    assert ddr.upload(None,q)["residency"]=="active"
    assert ddr.upload(None,q)["residency"]=="uploaded"
    assert [w[0] for w in sent]==[ddr.ACTIVATE]*3+[ddr.RATES,ddr.STAGE]
    assert sent[-1]==next(q.chunks())
    with pytest.raises(net.NetError,match="probe"):
        ddr.upload(None,q)
    assert ddr.upload(None,q,force=True)["words"]==len(q.words)


def test_resident_board_results():
    from study.w7_resident_board import audit, verify_control
    root = Path(__file__).resolve().parents[1]/"study"/"results"
    boot = json.loads((root/"w7_resident_bringup.json").read_text())
    assert boot["server"]==37 and boot["transport"]=="10G UDP"
    assert boot["capacity_checks"]["runs"][0]["checked"]==65536
    proof = json.loads((root/"w7_resident_checks.json").read_text())
    assert proof["mismatched_fields"]==6
    activations = proof["activations"]
    assert [a["upload"]["residency"] for a in activations[16:]]==[
        "switched","uploaded","switched","uploaded","switched","active",
        "patched","patched","switched","switched"]
    assert activations[-4]["events"]==activations[-2]["events"]
    assert activations[18]["events"]==activations[-1]["events"]
    data = json.loads((root/"w7_resident_board.json").read_text())
    verify_control(data["records"],data["controls"])
    assert data["summary"]==audit(data["records"],data["initial"])
    data["records"]["37"]["forward"]["ST"]["rates"]["upload"]["words"] = 17
    with pytest.raises(ValueError,match="staging"):
        audit(data["records"],data["initial"])
