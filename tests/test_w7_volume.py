import json
import math
from pathlib import Path

import pytest
from scipy.integrate import quad

from ssafpga import images, w7_volume as V
from study.w7_volume_board import (CASES, GROWTH, NETWORKS, VARIANT, check, configurations,
                                   continuous_model, moments)

RESULTS = Path(__file__).resolve().parents[1]/"study"/"results"


@pytest.mark.parametrize("kind", ["exponential", "linear"])
@pytest.mark.parametrize("fold", [.25, 1., 1.00000000001, 2.])
def test_integrated_multiplier(kind,fold):
    v = V.Volume(fold,kind)
    def ratio(t):
        return fold**t if kind == "exponential" else 1+(fold-1)*t
    for p in (-3, -2, -1, 0, .5, 1):
        avg = quad(lambda t: ratio(t)**p, .125, .875)[0]/.75
        assert v.average(p,.125,.875) == pytest.approx(avg,rel=1e-12)


def test_volume_identity_and_stream_ranges():
    ident = images.RELEASES[VARIANT]
    assert images.identify(ident,30) == images.W7_DDR_PARALLEL
    assert images.identify(ident,31) == VARIANT
    assert images.identify(ident,29) is None
    from types import SimpleNamespace
    assert images.live_variant(SimpleNamespace(words=lambda *_: [31]), ident) == VARIANT
    assert images.live_variant(None,images.RELEASES[images.W7_AUTO]) == images.W7_AUTO
    model,T = continuous_model("Lu",None)
    plan = V.compile_model(model,T,7,cache=False)
    program = plan.program
    assert sum(plan.ends) == program.lane.end
    assert plan.classes[program.positions[0]] == 1
    assert plan.lane_at(0).channels != plan.lane_at(6).channels
    cmd = plan.command(7,3,9)
    assert cmd[:4] == [0x57474437,7,1,len(program.order)]
    seeds = []
    for i in range(7):
        offset = 4+(len(program.order)+3)//4+i*(14+12+1)+1
        seeds.extend(tuple(cmd[j:j+4]) for j in range(offset+12,offset+24,4))
    assert len(set(seeds)) == 21
    with pytest.raises(ValueError):
        plan.command(7,3,2**64-3)
    for law in ({}, {-1:(V.Volume(2.),1)}, {0:(V.Volume(2.),float("nan"))}):
        with pytest.raises(ValueError):
            V.schedule(program,law,1)
    with pytest.raises(ValueError):
        V.schedule(program,{0:(V.Volume(2.),1)},0)
    with pytest.raises(ValueError):
        V.Volume(0.)
    with pytest.raises(ValueError):
        V.compile_model(model.with_growth(.1), T, 3,cache=False)


def test_ir_initial_scale():
    model,T = continuous_model("Lu",None)
    model.ir.compartment("v0").size = 2
    model.ir.parameters["gain"] = 6.
    model.ir.reactions[0].prop.scales["P:gain"] = 1
    plan = V.compile_model(model,T,1,cache=False)
    prog = plan.program
    ch = prog.lane.channels[prog.positions[0]]
    assert ch.propensity([1,0,0]) == 30*(1 << prog.lane.frac)
    model.ir.reactions[0].prop.scales["V:cell"] = 1
    model.ir.compartment("cell").law = model.ir.compartment("v0").law
    with pytest.raises(ValueError, match="multiple varying"):
        V.compile_model(model,T,1,cache=False)


@pytest.mark.parametrize("name", list(GROWTH))
def test_window_convergence(name):
    ref = moments(name)
    errors = [abs(moments(name,n)["mean"]/ref["mean"]-1) for n in [1,4,16,64]]
    assert errors == sorted(errors, reverse=True)
    assert errors[-1] < 2e-5


def test_volume_records():
    data = json.loads((RESULTS/"w7_volume_board.json").read_text())
    assert data["path"] == "10G" and data["server"] == 31
    assert data["image_id"] == f"{images.RELEASES[VARIANT]:08X}"
    assert [(r["model"], r["windows"]) for r in data["records"]] == [
        (name,w) for name in CASES for w in configurations(name)]
    for row in data["records"]:
        name, w = row["model"], row["windows"]
        check(row)
        if name in NETWORKS:
            other = row["reverse"]
            check(other)
            for field in ("mean", "sd", "first_sha256", "ticket", "events", "laws", "windows"):
                assert row[field] == other[field]
            if w == 16:
                cpu = row["thinning"]
                for a,b,s,t in zip(row["mean"],cpu["mean"],row["sd"],cpu["sd"],strict=True):
                    assert abs(a-b) < 4*math.sqrt(s*s/row["trajectories"]+t*t/cpu["trajectories"])
        else:
            ref = moments(name,w)
            assert row["piecewise"] == pytest.approx(ref)
            assert row["continuous"] == pytest.approx(moments(name))
            assert row["z"] == pytest.approx((row["mean"][1]-ref["mean"])*64/ref["sd"])
