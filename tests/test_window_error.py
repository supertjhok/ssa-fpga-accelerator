"""Volumes averaged over time windows on the direct lanes: the measured effect and what the supervisor makes of it."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "compiler"), str(ROOT / "stage1"), str(ROOT / "study")]
import ir as I  # noqa: E402

from ssafpga import config, lane_w5  # noqa: E402
from ssafpga import engines as E  # noqa: E402
from ssafpga import supervise as S  # noqa: E402
from ssafpga import window_error as W  # noqa: E402
from ssafpga.model import Model  # noqa: E402

needs_exe = pytest.mark.skipif(not config.lane_exe().is_file(), reason="lane_a.exe not built")


def model(reactions, growth="exponential", rate=0.6, x0=(5,)):
    ir = I.ModelIR("m", [f"S{i}" for i in range(len(x0))], list(x0), [I.Reaction(f"r{k}", d, p, "c") for k, (d, p) in enumerate(reactions)],
                   ["c"] * len(x0), [I.Compartment("c", 1.0, I.VolumeLaw(growth, rate))])
    return Model(None, ROOT / "m.net", ir)


FEED = ({0: 1}, I.MassAction(20.0, {}, {"V:c": 1.0}))
LOSS = ({0: -1}, I.MassAction(1.0, {0: 1}))
MM = ({0: -1}, I.Program("rational", [["c", 30.0], ["n", 0], ["*"], ["c", 10.0], ["V", "c"], ["*"], ["n", 0], ["+"], ["/"]]))


def test_every_rate_that_reads_a_changing_volume_counts_as_averaged():
    plain = ({0: 1}, I.MassAction(20.0, {}))
    assert S._windowed_lanes(E.Problem(model([plain, LOSS]), 1.0)) == []
    assert S._windowed_lanes(E.Problem(model([FEED, LOSS]), 1.0)) == ["board", "lane_c"]
    assert S._windowed_lanes(E.Problem(model([plain, MM]), 1.0)) == ["board", "lane_c"]      # only a nonlinear law reads it


@needs_exe
@pytest.mark.parametrize("growth", ["exponential", "linear"])
def test_weighted_mean_is_the_law_with_the_volume_of_every_instant(growth):
    g, T = 0.6, 2.0
    p = E.Problem(model([FEED, LOSS], growth, g), T)
    logw, x, _ = W.paths(W.compiled(p, 0.4, 1), 100_000, 1)             # windows 40 times the lane's
    x, w = x[:, 0, 0], np.exp(logw[:, 0])
    t = np.linspace(0, T, 20001)
    V = np.exp(g * t) if growth == "exponential" else 1 + g * t
    true = 5 * np.exp(-T) + np.trapezoid(20 * V * np.exp(t - T), t)       # d mean / dt = 20 V - mean
    y = x + (w - 1) * (x - x.mean())
    assert abs(w.mean() - 1) < 5 * w.std() / np.sqrt(w.size)
    assert abs(y.mean() - true) < 4 * y.std() / np.sqrt(y.size)
    assert abs(x.mean() - true) > 8 * x.std() / np.sqrt(x.size)


@needs_exe
def test_a_tabulated_law_and_a_binomial_count_are_weighted_too():
    """Two compartments of the check: a table's law, and pairs x (x - 1) / 2, each against rssa_cpu."""
    pair = ({0: -2}, I.MassAction(0.1, {0: 2}, {"V:c": -1.0}))
    for loss in (MM, pair):
        p = E.Problem(model([FEED, loss]), 2.0)
        logw, x, _ = W.paths(W.compiled(p, 0.4, 1), 100_000, 1)
        w, x = np.exp(logw[:, 0]), x[:, 0, 0]
        y = x + (w - 1) * (x - x.mean())
        ex = E.RssaCpu().run(p, 200_000, 2, threads=4).mom
        se = np.hypot(y.std() / np.sqrt(y.size), np.sqrt(ex.var[0] / ex.n))
        assert abs(y.mean() - ex.mean[0]) < 4 * se
        assert abs(x.mean() - ex.mean[0]) > 5 * se


@needs_exe
def test_measure_narrows_the_windows_when_they_are_too_wide(monkeypatch):
    p = E.Problem(model([FEED, LOSS]), 2.0)
    usual = W.measure(p, 0.05)
    assert usual["status"] == "pass" and max(usual["upper"].values()) <= 0.05 and usual["eps"] == E.LaneC.eps
    monkeypatch.setattr(E.LaneC, "eps", 0.15)
    narrow = W.measure(p, 0.01, ["mean"], budget_s=10)
    assert narrow["status"] == "pass" and narrow["eps"] < 0.01 and narrow["windows"] <= W.WINDOWS
    monkeypatch.setattr(W, "_finest", lambda *a: None)
    assert W.measure(p, 0.001, ["mean"], budget_s=20)["status"] == "fail"


def test_the_lanes_run_the_windows_that_were_measured():
    p = E.Problem(model([FEED, LOSS]), 2.0)
    assert E.window_eps(p, 0.01) == 0.01
    p.window_eps = 0.004
    assert E.window_eps(p, 0.01) == 0.004


def test_a_few_paths_with_most_of_the_weight_settle_nothing():
    rng = np.random.default_rng(1)
    r = W.compare(rng.normal(-0.5, 1.0, (4096, 1)), rng.poisson(20, (4096, 1, 1)).astype(float), 10.0, ["mean"])
    assert r["status"] == "unresolved" and "coarse" in r["why"]


def test_an_output_that_did_not_move_settles_nothing_unless_nothing_can_move_it():
    rng = np.random.default_rng(1)
    x = np.stack([rng.poisson(20, (4096, 1)), np.zeros((4096, 1))], 2).astype(float)
    logw = rng.normal(0, 1e-3, (4096, 1))
    assert W.compare(logw, x, 0.05, ["mean", "var"])["status"] == "unresolved"
    assert W.compare(logw, x, 0.05, ["mean", "var"], still=[1])["status"] == "pass"
    m = model([FEED, LOSS], x0=(5, 3))                                   # nothing changes the second species
    assert W._still(E.Problem(m, 1.0), None) == [1] and W._still(E.Problem(m, 1.0), [1]) == [0]


@needs_exe
def test_a_session_measures_once_and_keeps_the_windows(monkeypatch, tmp_path):
    monkeypatch.setattr(S, "LOG", tmp_path / "runs.jsonl")
    calls, real = [], W.measure
    monkeypatch.setattr(W, "measure", lambda *a, **k: calls.append(1) or dict(real(*a, **k), eps=0.004))
    prefs = S.Preferences(accuracy=.05, order=2, n=5000, devices=("cpu",), threads=4, pilot_s=.3, metering="off")
    with S.Session(model([FEED, LOSS]), 1.0, prefs, allow_board=False) as s:
        runs = [s.run(seed=k) for k in (1, 2)]
        assert len(calls) == 1 and all(r.profile["window_error"]["eps"] == 0.004 for r in runs)
        assert s._problem.window_eps == 0.004


def test_measured_lanes_need_no_check_but_are_no_reference(monkeypatch):
    monkeypatch.setattr(S, "_learned", lambda key: {})
    rates = {k: S.Rate(k, d, t, .01, None, "test") for k, d, t in
             [("rssa_cpu", "cpu", 50), ("lane_c", "cpu", 500), ("board", "board", 5000), ("tauleap_gpu", "gpu", 9000)]}
    we = dict(status="pass", upper=dict(mean=.01, var=.02, skew=.03, exkurt=.04))
    prof = dict(key="m", windowed=["lane_c", "board"], window_error=we)
    plans = S.plan(prof, rates, S.Preferences(accuracy=.2), 100000)
    alone = next(p for p in plans if p.engines == ["board"])
    assert alone.approx is alone.check is None and alone.bias["var"] == pytest.approx(.02)
    leap = [p for p in plans if p.approx == "tauleap_gpu"]
    assert leap and all(not {"board", "lane_c"} & {*p.engines, p.check} for p in leap)
    # not settled: as before, an exact engine checks them; exact requests never use them
    prof["window_error"] = dict(we, status="unresolved")
    assert all(p.approx for p in S.plan(prof, rates, S.Preferences(accuracy=.2), 100000) if "board" in p.engines)
    assert all("board" not in p.engines for p in S.plan(prof, rates, S.Preferences(), 100000))


def test_lanes_that_cannot_hold_every_window_are_not_offered():
    p = E.Problem(model([FEED, LOSS], "linear", 0.6), 1.0)
    assert E.LaneC().capable(p) is None
    c = p.ir.compartments[0]
    ir = I.ModelIR("m", p.ir.species, p.ir.x0, p.ir.reactions, ["c"], [I.Compartment("c", 1.0, c.law, I.Division(at=2.0, reset=1.0))])
    many = E.Problem(Model(None, ROOT / "m.net", ir), 600.0)
    assert lane_w5.refuse(many.ir, many.times) is None and "windows" in E.LaneC().capable(many)


@needs_exe
def test_supervisor_returns_the_lanes_result_for_a_growing_cell(monkeypatch, tmp_path):
    monkeypatch.setattr(S, "LOG", tmp_path / "runs.jsonl")
    prefs = S.Preferences(accuracy=.05, order=2, n=20000, devices=("cpu",), threads=4, pilot_s=.3, metering="off")
    r = S.run(model([FEED, MM]), 1.0, prefs, allow_board=False, force="lane_c", verbose=False)
    assert {c["engine"] for c in r.chunks} == {"lane_c"} and r.bias_check is None
    assert any("average the changing volume" in n for n in r.notes)
    assert r.provenance["engines"]["lane_c"]["exact"] is False


def test_windows_sent_in_parts_are_the_windows_of_one_program():
    sys.path.insert(0, str(ROOT / "stage2"))
    import host

    from ssafpga import net
    from ssa_model.lane_a import LaneConfig

    from ssafpga.lane_w5 import compile_tl
    p = E.Problem(model([FEED, LOSS]), 2.0)
    cm, tl, _ = compile_tl(p.ir, p.T, p.times, eps=0.01)
    g, cfg = host.Geometry(16, 16), LaneConfig(count_bits=17)
    whole, rest = host.Program(), host.Program()
    host.load_timeline(whole, g, cm, tl, cfg, p.T, 1, tables=False)
    host.load_timeline(rest, g, cm, tl, cfg, p.T, 1, tables=False, windows=False)
    parts = host.window_programs(g, cm, tl, 1, net.encode, 3000)
    assert len(parts) > 2 and all(len(net.encode(q.ops)) <= 3000 for q in parts)
    select = rest.ops[0]
    sent = [select] + [op for q in parts for op in q.ops[q.ops.index(select) + 1:]] + rest.ops[1:]
    assert sent == whole.ops


def test_a_large_request_is_worth_a_longer_measurement(monkeypatch):
    """The busiest cells need more paths for the kurtosis than the plain time limit allows."""
    looks, clock = [], [0.0]

    def sample(texts, columns, n, first, seed, threads, timeout):
        looks.append(first + n)
        clock[0] += n * 1e-3                                             # 1 ms per trajectory
        rng = np.random.default_rng(first)
        return np.zeros((n, 1)), rng.normal(size=(n, 1, 1)), 1e-3, 0.0
    monkeypatch.setattr(W, "_sample", sample)
    monkeypatch.setattr(W.time, "perf_counter", lambda: clock[0])
    monkeypatch.setattr(W, "compare", lambda *a, **k: dict(status="unresolved", sd_weight=0.0))
    run = lambda worth: (looks.clear(), W._looks((), .05, ["exkurt"], None, 2.0, 4, 1, None, worth), looks[-1])[-1]
    assert run(0) == run(500) == 1024                                    # 4,096 would take 4 s
    assert run(5000) == 4096 and run(20_000) == 16_384
