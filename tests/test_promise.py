"""Finishing-time promises (ssafpga/promise.py): the statistics, the lanes' timing model, when a promise is
refused, and that plans without deadline_p are untouched. No board needed."""
import heapq
import json
import subprocess
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from ssafpga import Model, cli, config, engines as E, net, promise as P, supervise as S

ROOT = Path(__file__).resolve().parents[1]
TESTS = ROOT / "third_party" / "converted" / "tests"
IMAGE = 0x55A10910
lane = pytest.mark.skipif(not config.lane_exe().exists(), reason="lane_a.exe is not built")


def rates(**tps):
    dev = {c.name: c.device for c in E.ALL}
    return {k: S.Rate(k, dev[k], v, 0.05, 100.0, "test") for k, v in tps.items()}


# ---- input -------------------------------------------------------------------------------------------

def test_preferences_and_cli_validate():
    assert S.Preferences(deadline_s=1.0, deadline_p=0.99).deadline_p == 0.99
    for bad in (0.0, 1.0, -0.1, 1.5, float("nan"), True):
        with pytest.raises(ValueError, match="between 0 and 1"):
            S.Preferences(deadline_s=1.0, deadline_p=bad)
    with pytest.raises(ValueError, match="needs a deadline"):
        S.Preferences(deadline_p=0.99)


def test_cli_passes_the_probability(monkeypatch):
    seen = {}
    monkeypatch.setattr(S, "run", lambda model, T, prefs, **k: seen.update(prefs=prefs) or (_ for _ in ()).throw(ValueError("stop")))
    model = str(TESTS / "birth_death.net")
    assert cli.main(["supervise", model, "1", "--deadline", "2", "--deadline-p", "0.9"]) == 2
    assert (seen["prefs"].deadline_s, seen["prefs"].deadline_p) == (2.0, 0.9)
    seen.clear()
    assert cli.main(["supervise", model, "1", "--deadline-p", "0.9"]) == 2 and not seen


# ---- observed promises -----------------------------------------------------------------------------------

def test_observed_needs_enough_runs():
    x = list(np.random.default_rng(1).normal(1, .1, 99))
    assert P.observed(x[:98], .99) is None and P.observed(x, .99) == max(x)
    assert P.runs_needed(.99) == 99 and P.runs_needed(.999) == 999 and P.runs_needed(.5) == 1
    assert P.observed([], .5) is None and P.observed([3., 1., 2.], .5) == 2.


def test_observed_is_kept_often_enough():
    rng = np.random.default_rng(2)
    X = rng.lognormal(0, .5, (4000, 100))
    kept = np.mean([row[99] <= P.observed(row[:99], .99) for row in X])
    assert kept > .99 - 3 * (.01 * .99 / 4000) ** .5


def test_drift_withdraws_and_recovers():
    rng = np.random.default_rng(3)
    quiet = [list(rng.normal(1, .05, 300)) for _ in range(200)]
    assert sum(P.drifted(x, .99) is not None for x in quiet) <= 12          # two tests at 1 % each
    slower = quiet[0] + list(rng.normal(1.12, .05, 25))
    assert "conditions changed" in P.drifted(slower, .99)
    assert P.drifted(slower + list(rng.normal(1.12, .05, 400)), .99) is None    # the new normal
    assert P.drifted([1.0] * 5, .99) is None


# ---- the lanes' timing model ------------------------------------------------------------------------------

def queue_model(turns, record_s):
    """One job from an event queue, written independently of job_times."""
    ends = []
    for own in turns:
        q = [(64 * int(t) + i, i) for i, t in enumerate(own[:64])]
        heapq.heapify(q)
        for t in own[64:]:
            at, i = heapq.heappop(q)
            ends.append(at)
            heapq.heappush(q, (at + 64 * int(t), i))
        ends += [at for at, _ in q]
    free = 0.0
    for at in sorted(ends):
        free = max(free, at / 200e6) + record_s
    return free


@pytest.mark.parametrize("spread", [0, 3, 200])
def test_job_times_match_an_event_queue(spread):
    rng = np.random.default_rng(4)
    for per in (65, 100, 300):
        turns = 1000 + rng.integers(0, spread + 1, (5, 3, per))
        got = P.job_times(turns, 5e-7)
        assert np.allclose(got, [queue_model(j, 5e-7) for j in turns], rtol=1e-12)


@lane
def test_job_times_match_lane_replays(tmp_path):
    """Trajectories of real streams: which slot gets the refill follows from the C lane's own event counts."""
    from ssa_model.lane_a import export_text
    m = Model.load(TESTS / "dimerisation.net")
    cm, cfg = m.compiled(17)
    (tmp_path / "m.txt").write_text(export_text(cm, cfg, 5.0))
    (tmp_path / "c.txt").write_text(" ".join(["8"] * 64))
    out = subprocess.run([str(config.lane_exe()), str(tmp_path / "m.txt"), "9", "0", "64", "seq", str(tmp_path / "c.txt"), "4"],
                         capture_output=True, text=True, env=config.tool_env(), check=True).stdout
    ev = np.array([int(x.split()[1]) for x in out.splitlines()]).reshape(64, 8)
    # event queue over the slots' own streams, noting the order in which trajectories start
    q, order, used = [(64 * (ev[i, 0] + 1) + i, i) for i in range(64)], list(ev[:, 0]), [1] * 64
    heapq.heapify(q)
    ends = []
    for _ in range(136):
        at, i = heapq.heappop(q)
        ends.append(at)
        order.append(ev[i, used[i]])
        heapq.heappush(q, (at + 64 * (ev[i, used[i]] + 1), i))
        used[i] += 1
    last = max(q)[0]
    turns = np.array(order).reshape(1, 1, -1) + 1
    assert P.job_times(turns, 0.0)[0] == pytest.approx(last / 200e6, rel=1e-12)


def test_simulated_promise_is_kept_by_fresh_jobs():
    rng = np.random.default_rng(5)
    pilot = rng.gamma(30, 30, 8000).astype(int)
    t = P.simulate(pilot, 9, 65, 1e-6, jobs=10_000)
    assert np.array_equal(t, P.simulate(pilot, 9, 65, 1e-6, jobs=10_000, threads=3))
    fresh = P.job_times(rng.gamma(30, 30, (6000, 9, 65)).astype(int) + 1, 1e-6)
    for p in (.9, .99):
        assert np.mean(fresh <= np.quantile(t, p)) > p - .012


# ---- which promises are given --------------------------------------------------------------------------------

def book(tmp_path, monkeypatch, model="birth_death.net", T=5.0, n=585, history=(), live=(IMAGE, 5), p=.99, events=1000., **prefs):
    prob = E.Problem(Model.load(TESTS / model), T)
    log = tmp_path / "runs.jsonl"
    log.write_text("".join(json.dumps(dict(timing=h)) + "\n" for h in history))
    monkeypatch.setattr(P, "live_board", lambda: live)
    monkeypatch.setattr(P, "_SEEN", set())
    monkeypatch.setattr(P, "_CALCULATED", type(P._CALCULATED)())
    monkeypatch.setattr(E.Board, "_direct_image", lambda self, p: (tmp_path, IMAGE, 9))
    monkeypatch.setattr(E.Board, "net_image", lambda self, p: tmp_path)
    r = rates(board=1e5, rssa_cpu=1e4, dm_gpu=1e5)
    r["board"].events_per_traj = events
    pr = S.Preferences(deadline_s=prefs.pop("deadline_s", 1.), deadline_p=p, n=n, **prefs)
    return P.Book(prob, dict(key="k"), pr, n, 1, {c.name: c() for c in E.ALL}, r, log)


def one(name, **k):
    return S.Plan([name], None, None, 585, 0, .1, 1., {}, {name: 1.}, **k)


def test_same_job_only(tmp_path, monkeypatch):
    b = book(tmp_path, monkeypatch)
    sig, _ = b.signature(one("rssa_cpu"))
    mixed = np.random.default_rng(6).permutation(99)                        # in rising order it would be a drift
    b._past = [dict(job=sig, wall_s=1 + i / 1000) for i in mixed]
    q = b(one("rssa_cpu"))
    assert (q.basis, q.samples, q.time_s) == ("observed", 99, 1.098)
    for change in (dict(n=586), dict(key="x"), dict(threads=4), dict(first=False), dict(session=True)):
        b._past = [dict(job={**sig, **change}, wall_s=1.) for _ in range(99)]
        q = b(one("rssa_cpu"))
        assert q.time_s is None and "0 earlier runs" in q.reason
    old, _ = b.signature(one("board"))
    b._live = (IMAGE, 6)                                                    # another job server
    assert b.signature(one("board"))[0] != old


def test_first_runs_and_image_loads_are_kept_apart(tmp_path, monkeypatch):
    b = book(tmp_path, monkeypatch)
    pl = one("board")
    chunk = lambda **i: SimpleNamespace(engine="board", n=585, wall_s=.2, info=dict(path="10G", refill=1, drain_s=.1, **i))
    sig = b.signature(pl)[0]
    assert sig["first"] and b.record(sig, pl, [chunk(programmed=True)], .2) is None
    assert not b.signature(pl)[0]["first"]
    t = b.record(b.signature(pl)[0], pl, [chunk(programmed=False)], .2)
    assert t["direct"] and t["engine_s"] == .1 and t["calls"] == [["board", 585, .2]]


@lane
def test_calculated_promise_adds_the_overhead(tmp_path, monkeypatch):
    # 1,000 births on average: slow enough for the ARM
    f = tmp_path / "b.net"
    f.write_text("begin parameters\n 1 k 2000\nend parameters\nbegin species\n 1 A() 0\nend species\n"
                 "begin reactions\n 1 0 1 k\nend reactions\n")
    b = book(tmp_path, monkeypatch, events=2000.)
    b.p = E.Problem(Model.load(f), 1.0)
    first = b(one("board"))
    assert first.time_s is None and "needs 111 earlier board jobs" in first.reason and "0 logged" in first.reason
    assert first.engine_s == pytest.approx(2 * 64 * 2050 / 200e6, rel=.08)   # two rounds of about 2,000 events
    job = dict(key="another network", first=True, session=False, image=IMAGE, server=5)
    past = lambda n, **k: [dict(job=job, wall_s=.1 + .02 + i * 1e-5, engine_s=.1, values=1, direct=True, **k)
                           for i in np.random.default_rng(6).permutation(n)]
    b._past = past(110)
    assert b(one("board")).time_s is None
    b._past = past(111)
    q = b(one("board"))
    assert q.basis == "calculated" and q.overhead_runs == 111 and q.samples >= 4000
    assert first.engine_s + .0211 <= q.time_s <= first.engine_s + .0213
    b.p.ir  # another network with more values must not borrow from jobs with fewer
    b._past = [dict(r, values=0) for r in past(111)]
    assert b(one("board")).time_s is None


@lane
def test_drain_limited_network_is_refused(tmp_path, monkeypatch):
    q = book(tmp_path, monkeypatch, "telegraph.net", 50., events=75.)(one("board"))
    assert q.time_s is None and q.engine_s is None and "ARM cannot drain the records" in q.reason
    load = float(q.reason.split("come at ")[1].split(" x")[0])
    assert 6 < load < 7.3                                                    # 6.6 measured on the board


@lane
def test_other_refusals(tmp_path, monkeypatch):
    why = lambda pl=None, **k: book(tmp_path, monkeypatch, **k)(pl or one("board")).reason
    assert "not loaded" in why(live=(0x55A10410, 5))
    assert "does not serve" in why(live=None)
    assert "more than one board call" in why(n=10_000_000)
    assert "budget" in why(events=1e9)
    t0 = time.perf_counter()
    assert "budget" in why(model="dimerisation_big.net", T=1e5, pilot_s=.3)  # its cost is not known beforehand
    assert time.perf_counter() - t0 < 3
    checked = S.Plan(["board"], "hybrid_cpu", "rssa_cpu", 585, 100, .1, 1., {}, {"board": 1.})
    assert "exact rerun" in why(checked)
    assert "direct lanes alone" in why(one("rssa_cpu"))
    monkeypatch.setattr(P, "IMAGES", set())
    assert "has not been checked" in why()


def nonlinear(**k):
    """One Michaelis-Menten conversion, on a lane with rate tables."""
    import sys
    sys.path.insert(0, str(ROOT / "compiler"))
    import ir as I
    law = [["c", 5000.0], ["n", 0], ["*"], ["c", 300.0], ["n", 0], ["+"], ["/"]]
    rx = [I.Reaction("in", {0: 1}, I.MassAction(2000.0, {}), "c"), I.Reaction("mm", {0: -1, 1: 1}, I.Program("rational", law), "c"),
          I.Reaction("out", {1: -1}, I.MassAction(4.0, {1: 1}), "c")]
    ir = I.ModelIR("mm", ["S", "P"], [100, 0], rx, ["c", "c"], [I.Compartment("c", 1.0)], **k)
    return Model(None, ROOT / "mm.net", ir)


@lane
def test_rate_table_models_with_one_stop_are_calculated(tmp_path, monkeypatch):
    b = book(tmp_path, monkeypatch, live=(0x55A40810, 5), events=2400.)
    monkeypatch.setattr(E.Board, "_direct_image", lambda self, p: (tmp_path, 0x55A40810, 8))
    b.p = E.Problem(nonlinear(), .5)
    q = b(one("board"))
    ev = np.array(E.LaneC().events(b.p, 4000, 11, threads=4))
    assert "needs 111 earlier board jobs" in q.reason and q.samples >= 4000
    assert 64 * ev.max() / 200e6 < q.engine_s < 2 * 64 * 1.2 * ev.max() / 200e6            # 585 on 512 slots: up to two rounds
    for p in (E.Problem(nonlinear(), .5, times=(.25, .5)), ):
        b.p = p
        assert not E.one_stop(p)
        monkeypatch.setattr(P, "TIMELINE_IMAGES", {0x55A40810})
        assert b(one("board")).engine_s == pytest.approx(q.engine_s, rel=.15)            # an output time more changes little
        monkeypatch.setattr(P, "TIMELINE_IMAGES", set())
        assert "has not been checked" in b(one("board")).reason
    b.p = E.Problem(nonlinear(), .5)
    rec = lambda **k: dict(direct=True, values=2, wall_s=.2, engine_s=.001, job=dict(image=1, server=5, session=False, first=False), **k)
    sig = dict(image=1, server=5, session=False, first=False)
    b._past = [rec(tables=1), rec(), rec(tables=3)]
    assert len(b._overheads(sig, .001)) == 2                                               # not from a job that sent fewer tables


def test_promises_from_a_pilot_are_kept_often_enough():
    """Thin tails, where a fit to the pilot alone is too short (study/promise_tail.py)."""
    from scipy import stats
    miss = []
    for seed in range(12):
        rng = np.random.default_rng(seed)
        pilot = np.ceil(stats.gamma(12, scale=1e4).rvs(16000, random_state=rng))
        t = P.simulate(pilot, 8, 64, 0.0, seed=seed, jobs=4000, resamples=40, threads=4)
        miss.append(1 - (1 - stats.gamma(12, scale=1e4).sf(np.quantile(t, .99) * P.HZ / P.SLOTS)) ** 512)
    assert np.mean(miss) < .01


# ---- plans ------------------------------------------------------------------------------------------------

def test_plans_without_probability_never_ask():
    prof, r = dict(key="none"), rates(rssa_cpu=1e3, dm_gpu=1e4, board=1e5)
    for kw in (dict(), dict(deadline_s=.5), dict(deadline_s=1e-6)):
        got = S.plan(prof, r, S.Preferences(**kw), 10_000)
        assert all(q.promise is None for q in got)
    assert not got[0].feasible and got[0].why == "misses the deadline"


def test_the_promise_decides_not_the_prediction():
    prof, r = dict(key="none"), rates(rssa_cpu=1e3, board=1e5)
    pr = S.Preferences(deadline_s=1., deadline_p=.99)
    times = {"rssa_cpu": None, "board": .9}
    ask = lambda q: P.Promise(.99, times.get(q.label()), "observed", reason="3 earlier runs")
    got = S.plan(prof, r, pr, 100, ask)                                     # rssa_cpu is predicted at 0.15 s
    assert [q.label() for q in got if q.feasible] == ["board"] and got[0].label() == "board"
    assert "no 99 % promise: 3 earlier runs" in next(q for q in got if q.label() == "rssa_cpu").why
    times["board"] = 1.1
    assert "less than 99 %" in next(q for q in S.plan(prof, r, pr, 100, ask) if q.label() == "board").why


def test_loose_deadline_leaves_the_choice_to_the_score():
    """All can promise the deadline: the ordinary score picks the GPU or the CPU, not the board."""
    prof = dict(key="none")
    r = rates(rssa_cpu=1e3, dm_gpu=1e6, board=1e5)
    ask = lambda q: P.Promise(.99, 5., "calculated" if q.label() == "board" else "observed")
    plain = S.plan(prof, r, S.Preferences(weight=0.), 100_000)
    loose = S.plan(prof, r, S.Preferences(weight=0., deadline_s=1e4, deadline_p=.99), 100_000, ask)
    assert loose[0].label() == plain[0].label() and "board" not in loose[0].engines[:1]
    assert [(q.label(), q.score) for q in loose] == [(q.label(), q.score) for q in plain]
    assert next(q for q in loose if q.label() == "board").feasible


def test_v19_rank_uses_promises():
    from ssafpga import v19_cost
    p = E.Problem(Model.load(TESTS / "dimerisation.net"), 5.0)
    pr = S.Preferences(deadline_s=100., deadline_p=.9)
    rows = v19_cost.rank(p, pr, ("rssa_cpu", "dm_gpu"), [1000], events=70.,
                         late={"rssa_cpu": "", "dm_gpu": "no 90 % promise: why"})
    assert rows[0]["engine"] == "rssa_cpu" and rows[0]["feasible"]
    assert not rows[1]["feasible"] and rows[1]["why"] == "no 90 % promise: why"


def test_planning_never_loads_an_image(monkeypatch, tmp_path):
    def refuse(*a, **k):
        raise AssertionError("planning tried to load an image")
    monkeypatch.setattr(net, "bring_up", refuse)
    monkeypatch.setattr(S, "LOG", tmp_path / "log.jsonl")
    monkeypatch.setattr(E, "ALL", (E.LaneC, E.Board))
    monkeypatch.setattr(E.Board, "link", None)
    monkeypatch.setattr(net.Link, "_req", lambda *a, **k: (_ for _ in ()).throw(net.NetError("no board")))
    r = S.run(Model.load(TESTS / "dimerisation.net"), 5.0,
              S.Preferences(n=1000, deadline_s=1., deadline_p=.9, devices=("cpu", "board"), pilot_s=.3),
              plan_only=True, verbose=False)
    assert not r.plan.feasible and "no 90 % promise" in r.plan.why and r.promise is None


# ---- after the run --------------------------------------------------------------------------------------------

@lane
def test_late_job_is_complete_and_reported(monkeypatch, tmp_path):
    monkeypatch.setattr(S, "LOG", tmp_path / "log.jsonl")
    monkeypatch.setattr(P, "_SEEN", set())
    monkeypatch.setattr(E, "ALL", (E.LaneC,))
    pr = S.Preferences(n=500, devices=("cpu",), pilot_s=.3, metering="off")
    m = Model.load(TESTS / "birth_death.net")
    r = S.run(m, 5.0, pr, verbose=False, force="lane_c")
    rec = json.loads(S.LOG.read_text().splitlines()[-1])["timing"]
    assert r.promise is None and rec["job"]["first"] and rec["wall_s"] == r.wall_s and "promise" not in rec
    assert "promise" not in r.to_json() and "promise" not in r.report()
    # a history of impossibly fast runs: the promise will be missed
    job = dict(rec["job"], first=False)
    with S.LOG.open("a") as f:
        for _ in range(9):
            f.write(json.dumps(dict(key="", timing=dict(job=job, wall_s=1e-6))) + "\n")
    r = S.run(m, 5.0, S.Preferences(**{**vars(pr), "deadline_s": 10., "deadline_p": .9}), verbose=False, force="lane_c")
    assert r.n == 500 and r.promise["kept"] is False and r.promise["met_deadline"]
    assert "LATE" in r.report() and any("not cut short" in x for x in r.notes)
    assert json.loads(S.LOG.read_text().splitlines()[-1])["timing"]["promise"]["kept"] is False
    assert r.to_json()["promise"]["samples"] == 9
