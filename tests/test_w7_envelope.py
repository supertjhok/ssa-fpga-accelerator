"""Independent checks of local thinning envelopes and v34 board records."""
import json
from pathlib import Path

import pytest

from ssafpga import ddr, images, w7_envelope as E, w7_thinning as H
from ssafpga.w7_volume import Volume
from study.w7_volume_board import case, continuous_model


@pytest.mark.parametrize("kind", ["linear","exponential"])
@pytest.mark.parametrize("fold,power", [(.5,-1),(1.5,1),(2.,-2),(3.,.5)])
def test_segment_factors_and_interpolation(kind,fold,power):
    model,T,_,_ = case("Lu",None)
    laws = {0:(Volume(fold,kind),power)}
    base = E.compile_model(model,T,laws).base
    assert base.command(54) == H.compile_model(model,T,laws).command(54)
    plan = E.tighten(base,8)
    assert sum(plan.ends) == base.program.lane.end
    def rate(t):
        return (fold**t if kind=="exponential" else 1+t*(fold-1))**power
    for i,(scales,table) in enumerate(zip(plan.factors,plan.tables,strict=True)):
        assert plan.ends[i] == 1 << (28+table[0])
        factor = scales[0]
        shift = ((factor>>24)+128)%256-128
        peak = max(1.,fold**power)*(factor&0xffffff)*2.**shift
        assert peak == pytest.approx(max(rate(i/8),rate((i+1)/8)),rel=1e-7)
        for j in (0,61,255):
            left,raw = table[1+2*j:3+2*j]
            delta = raw if raw<2**31 else raw-2**32
            for t in (0,.5,1):
                inv = (left+t*delta)/2**27
                assert inv >= 1
                assert peak/inv == pytest.approx(rate((i+(j+t)/256)/8),rel=1e-6)


def test_interval_policy_and_protocol():
    model,T = continuous_model("Lu",None)
    p = E.compile_model(model,T)
    assert images.identify(0x55CB0101,34) == p.program.variant == images.W7_DDR_ENVELOPE
    assert images.identify(0x55CB0101,33) == images.W7_DDR_THIN
    assert E.choose(p.base,dict(events=900,candidates=901)) == 1
    assert E.choose(p.base,dict(events=100,candidates=10**8)) == 16
    with pytest.raises(ValueError):
        E.choose(p.base,dict(events=500,candidates=400))
    for count in (0,3,32,2.5):
        with pytest.raises(ValueError):
            E.tighten(p.base,count)
    model,T,laws,_ = case("Lu",None)
    laws.update({2:(Volume(1.5,"linear"),2),4:(Volume(2.),1)})
    plan = E.compile_model(model,T,laws,steps=4).schedule
    cmd = plan.command(12,3,7)
    assert cmd[:4] == [ddr.ENVELOPE,4,3,5]
    for i in range(4):
        start = 6+i*(1+512*3+3+26)
        assert tuple(cmd[start:start+1537]) == plan.tables[i]
        assert cmd[start+1540] == ddr.RUN
    with pytest.raises(ValueError):
        plan.command(12,3,2**64-11)
    with pytest.raises(ValueError):
        E.compile_model(model,T,{**laws,1:(Volume(4.),1)})


def test_envelope_board():
    from study.w7_envelope_board import audit
    root = Path(__file__).resolve().parents[1]/"study"/"results"
    data = json.loads((root/"w7_envelope_board.json").read_text())
    assert data["path"] == "10G" and data["summary"] == audit(data["records"])
    for rows in data["summary"].values():
        assert all(abs(z) < 5 for row in rows.values() for z in row["z"])
    from study.w7_volume_board import check
    controls = data["sensitivity"]
    assert [(row["model"],row["chosen"]) for row in controls] == [
        ("egfr_net",1),("egfr_net",2),("egfr_net",2),("egfr_net",1),("ST",8),("ST",16)]
    for row in controls:
        check(row)
        assert all(c["intervals"] == row["chosen"] for c in row["calls"])
    for i in (0,1):
        assert controls[i]["final_sha256"] == controls[3-i]["final_sha256"]
    init = json.loads((root/"w7_envelope_bringup.json").read_text())
    assert init["first_fault"] is None and init["transport"] == "10G UDP"
    assert init["server"] == 34 and init["image_id"] == "55CB0101"
    assert init["capacity_checks"]["runs"][0]["checked"] == 16*4096
