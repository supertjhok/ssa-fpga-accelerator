"""Counter-based interval decisions, independent streams and persisted history."""
import json
from dataclasses import replace
from pathlib import Path

import pytest

from ssafpga import w7_envelope as E, w7_intervals as I
from ssafpga.w7_volume import Volume
from study.w7_volume_board import case


def base(**kwargs):
    model,T,laws,_ = case("Lu",None)
    return E.compile_model(model,T,laws,**kwargs)


def test_estimates_account_for_setup_and_reject_bad_splits():
    plan = base().base
    first = [1,10_000_000,2_000_000,1000]
    n = I.estimate(plan,[first],I.COUNTS)
    assert n in (8,16)
    assert I.estimate(plan,[[1,10_000_000,2_000_000,1_000_000]],I.COUNTS)==1
    assert I.estimate(plan,[first,[n,9_900_000,2_000_000,1000]],I.COUNTS)==1
    useful = [n,6_000_000,2_000_000,1000]
    assert I.estimate(plan,[first,useful],I.COUNTS)==2*n
    assert I.estimate(plan,[first,useful],(1,n))==n
    assert I.estimate(plan,[first,useful,[2*n,6_000_000,2_000_000,1000]],I.COUNTS)==n
    assert I.estimate(plan,[first,useful,[2*n,5_000_000,2_000_000,1000]],I.COUNTS)==2*n
    assert I.estimate(plan,[[1,0,0,0]],I.COUNTS)==1
    assert I.estimate(replace(plan,groups=((Volume(1.),-1),)),[first],I.COUNTS)==1


def test_history_scope_and_malformed_data(tmp_path,monkeypatch):
    p = base().base
    def path(plan,slots=16):
        return I.path_for(plan,slots,tmp_path)
    f = path(p)
    sample = [[1,20000,15000,200]]
    I.save(f,sample)
    assert I.read(path(base().base)) == sample
    assert path(p,1) != f
    assert path(replace(p,header=p.header[:-1]+(0,))) != f
    assert path(replace(p,groups=((Volume(1.5),-1),))) != f
    assert path(base(bounds="legacy").base)!=path(base(bounds="sparse").base)
    assert I.path_for(p,16,False) is None
    monkeypatch.setenv("SSA_MODEL_CACHE","off")
    assert I.path_for(p,16,None) is None
    for bad in ([],[[1,1,2,0]],[[2,10,5,2]],[[1,1,1,-1]],[[1,1,True,4]],sample*2):
        I.save(f,bad)
        assert I.read(f)==[]
    f.write_text(json.dumps(dict(key="other",samples=sample)))
    assert I.read(f)==[]
    f.write_bytes(b"{")
    assert I.read(f)==[]
    monkeypatch.setattr(I.ddr_cache,"write",lambda *_: (_ for _ in ()).throw(OSError()))
    I.save(f,sample)


def test_online_selection_and_resume(tmp_path,monkeypatch):
    def single(self,link,seed,slots,first):
        return dict(events=2_000_000,candidates=10_000_000,setup_bytes=8000),[seed]
    def segmented(self,link,seed,slots,first):
        n = len(self.ends)
        return dict(events=2_000_000,windows=[dict(candidates=6_000_000//n,setup_beats=1000)]*n),[seed]
    monkeypatch.setattr(E.Thinning,"run",single)
    monkeypatch.setattr(E.Schedule,"run",segmented)
    p = base(history=tmp_path)
    a,b,c,d = [p.run(None,s)[0] for s in range(4)]
    assert a["selection"]=="initial" and a["intervals"]==1
    assert b["intervals"]==a["next_intervals"]
    assert c["intervals"]==2*b["intervals"]
    assert d["intervals"]==b["intervals"]
    assert p.run(None,4,slots=3)[0]["selection"]=="initial"
    restarted = base(history=tmp_path)
    row,x = restarted.run(None,5)
    assert row["selection"]=="history" and row["intervals"]==b["intervals"] and x==[5]
    assert base(history=False).run(None,6)[0]["intervals"]==1
    assert base(history=tmp_path,steps=4).run(None,7)[0]["intervals"]==4
    assert base(history=tmp_path,selector="v34").run(None,8)[0]["intervals"]==1


def test_table_capacity_and_time_bits():
    p = base().base
    assert len(E.tighten(p,32).command(141)) <= E.net.PROG_MAX_W
    wide = replace(p,groups=p.groups*3,classes=bytes(61440))
    assert E._limits(wide,16) and not E._limits(wide,32)
    assert not E._limits(replace(p,shift=4),32)
    with pytest.raises(ValueError):
        base(selector="unknown")


def test_timed_runs():
    from study.w7_interval_board import audit, IMAGE
    from study.w7_volume_board import check
    path = Path(__file__).resolve().parents[1]/"study/results/w7_interval_board.json"
    data = json.loads(path.read_text())
    assert data["path"]=="10G" and data["image"]==IMAGE
    assert data["summary"]==audit(data["records"],data["training"])
    for modes in data["summary"].values():
        assert all(abs(z)<5 for result in modes.values() for z in result["z"])
    for n,row in zip((16,32),data["sweep"],strict=True):
        check(row)
        assert row["model"]=="ST" and row["chosen"]==n
        assert all(c["intervals"]==n for c in row["calls"])
