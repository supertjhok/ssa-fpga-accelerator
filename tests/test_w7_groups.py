"""W7 v35 transfer boundaries, selector stability and measured equivalence."""
from dataclasses import replace
import json
from pathlib import Path
from time import perf_counter

import pytest

from ssafpga import ddr, images, net, w7_envelope, w7_groups as G
from study.w7_groups_board import audit
from study.w7_volume_board import case


def ensemble(variant=images.W7_DDR_GROUPS,steps=1):
    return w7_envelope.compile_model(*case("Lu",None)[:3],variant=variant,
                                     steps=steps,history=False)


class Frames:
    def decode(self,template,result,seed,slots,first,start,replay):
        assert len(result.out)==44 and result.records==slots
        return dict(seed=seed,events=result.events,replay=replay,udp=result.udp,
                    wall_s=0,job_s=0),result.out


def reply():
    return net.JobResult(status=net.ST_DONE,records=6,flagged=0,events=2**32+12,
                         drain_s=(2**32+100)/net.GT_HZ,job_s=30,wall_s=31,
                         out=[44,7,1,20,0]+[1]*44+[44,5,0,80,1]+[2]*44,
                         udp=dict(requests=5,retries=1),mom=None)


def decode(r):
    return G.decode(Frames(),[7,8,9],3,123,[],r,perf_counter(),True)


def test_prefix_and_accounting():
    (a,x),(b,y) = decode(reply())
    assert (a["seed"],b["seed"])==(7,8) and x==[1]*44 and y==[2]*44
    assert a["events"]==2**32+7 and b["events"]==5
    assert a["replay"] and not b["replay"]
    assert a["submission"]==1 and b["submission"]==0
    assert a["batch_job_s"]==30 and "batch_job_s" not in b
    assert a["udp"]["requests"]==5 and b["udp"]["requests"]==0


def test_reject_corrupt_or_truncated_replies():
    r = reply()
    for fields in (dict(records=0),dict(records=12),dict(records=5),dict(flagged=1),
                   dict(events=12),dict(drain_s=1),dict(out=r.out[:-1]),dict(out=r.out[:49]),
                   dict(out=r.out+[0]),dict(out=[0]+r.out[1:])):
        with pytest.raises(net.NetError):
            decode(replace(r,**fields))


def test_resume_at_first_unreturned_seed(monkeypatch):
    plan = ensemble()
    requests = []
    def submit(link,compiled,seeds,slots,first):
        assert (slots,first)==(3,17)
        requests.append(seeds)
        return [(dict(seed=s,submission=int(i==0)),[s]) for i,s in enumerate(seeds[:2])]
    monkeypatch.setattr(G,"_submit",submit)
    rows = plan.run_groups(None,range(6),3,17,batch_size=4)
    assert requests==[[0,1,2,3],[2,3,4,5],[4,5]]
    assert [x for row,x in rows]==[[i] for i in range(6)]
    assert all(row["selection"]=="fixed" and row["intervals"]==1 for row,x in rows)


def test_serial_fallback_and_limits(monkeypatch):
    def single(self,link,seed,slots,first):
        return dict(seed=seed),[seed]
    plan = ensemble()
    monkeypatch.setattr(type(plan.base),"run",single)
    legacy = ensemble(images.W7_DDR_ENVELOPE)
    monkeypatch.setattr(net,"PROG_MAX_W",len(plan.base.command(1)))
    for p in (plan,legacy):
        assert p.run_groups(None,[])==[]
        rows = p.run_groups(None,[3,1,2])
        assert [r["seed"] for r,x in rows]==[3,1,2]
        assert all(r["batch_groups"]==r["submission"]==1 for r,x in rows)
    for args in (dict(slots=0),dict(slots=17),dict(first=-1),dict(first=2**64-15),
                 dict(batch_size=257),dict(batch_size=0)):
        with pytest.raises(ValueError):
            plan.run_groups(None,[1,2],**args)
    with pytest.raises(ValueError):
        plan.run_groups(None,[1,2**64])


def test_timeout_does_not_replay(monkeypatch):
    attempts = []
    def timeout(link,words):
        attempts.append(words)
        raise TimeoutError
    monkeypatch.setattr(ddr,"require_idle",lambda *args: None)
    monkeypatch.setattr(ddr,"submit",timeout)
    with pytest.raises(TimeoutError):
        ensemble().run_groups(None,[123,456])
    assert len(attempts)==1


def test_explicit_discard_allows_one_retry(monkeypatch):
    plan = ensemble()
    hot = replace(reply(),status=net.ST_ERROR,err=(51,(2600<<12)|2625))
    attempts, resets = [], []
    replies = iter([hot,reply(),hot,hot])
    def job(link,words,**kwargs):
        attempts.append(words)
        return next(replies)
    monkeypatch.setattr(net,"run_job",job)
    monkeypatch.setattr(ddr,"require_idle",lambda *args: None)
    monkeypatch.setattr(ddr,"temperature",lambda link,**kwargs: resets.append(kwargs))
    monkeypatch.setattr(type(plan.base),"decode",Frames.decode)
    rows = plan.run_groups(None,[1,2],slots=3)
    assert [row["replay"] for row,x in rows]==[True,False]
    with pytest.raises(ddr.ThermalDrift):
        plan.run_groups(None,[3,4],slots=3)
    assert resets==[dict(recalibrate=True,variant=images.W7_DDR_GROUPS)]*2
    assert len(attempts)==4 and attempts[0]==attempts[1] and attempts[2]==attempts[3]


def test_new_policy_learns_before_batching(monkeypatch):
    plan = ensemble(steps=None)
    launches = []
    def probe(self,link,seed,slots,first):
        launches.append([seed])
        return dict(candidates=0,events=0),[]
    def submit(link,compiled,seeds,slots,first):
        launches.append(seeds)
        return [({},[]) for seed in seeds]
    monkeypatch.setattr(type(plan.base),"run",probe)
    monkeypatch.setattr(G,"_submit",submit)
    rows = plan.run_groups(None,[11,12,13])
    assert launches==[[11],[12,13]]
    assert [r["selection"] for r,x in rows]==["initial","counters","counters"]


def test_board_records():
    root = Path(__file__).resolve().parents[1]/"study"/"results"
    boot = json.loads((root/"w7_groups_bringup.json").read_text())
    assert boot["server"]==35 and boot["transport"]=="10G UDP"
    assert boot["capacity_checks"]["runs"][0]["checked"]==65536
    data = json.loads((root/"w7_groups_board.json").read_text())
    stats = audit(data["records"],data["training"],data["control"])
    assert stats==data["summary"]
    for name,modes in stats.items():
        assert modes["repeat"]["35"]["submissions"]==1
        assert modes["cold"]["35"]["submissions"]==(4 if name=="ST" else 2)
        for result in modes.values():
            assert all(abs(z)<5 for z in result["35"]["z"])
    data["records"]["35"]["reverse"]["cold"]["Lu"]["calls"][1]["batch_index"] = 42
    with pytest.raises(ValueError,match="group sequence"):
        audit(data["records"],data["training"],data["control"])
