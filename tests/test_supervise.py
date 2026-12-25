"""The supervisor's pieces: exact moment merging, jackknife errors, the engines' moment output,
scheduling and plan choice. Fast; the engine test needs stage1/c/lane_a.exe and study/netstat.exe."""
import json
import os
import subprocess

import numpy as np
import pytest

from ssafpga import Model, config
from ssafpga import supervise as S
from ssafpga.moments import Moments, compare, jackknife_se

ROOT = config.ROOT
DIMER = ROOT / "third_party" / "converted" / "tests" / "dimerisation.net"
need_lane = pytest.mark.skipif(not config.lane_exe().exists(), reason="build stage1/c/lane_a.exe first")
need_netstat = pytest.mark.skipif(not (ROOT / "study" / "netstat.exe").exists(), reason="build study/netstat.exe")


def test_merge_is_exact():
    rng = np.random.default_rng(3)
    X = rng.gamma(2.0, 3.0, size=(30000, 4)) + 1e4          # offset: raw power sums would lose it all
    parts = [Moments.from_samples(c) for c in np.array_split(X, 13)]
    m, f = Moments.merge_all(parts), Moments.from_samples(X)
    assert np.allclose(m.mean, f.mean, rtol=1e-14)
    for k in ("M2", "M3", "M4"):
        assert np.allclose(getattr(m, k), getattr(f, k), rtol=1e-8)
    assert m.merge(Moments.empty(4)).n == m.n


def test_jackknife_is_calibrated():
    rng = np.random.default_rng(11)
    est, jk = {s: [] for s in ("var", "exkurt")}, {s: [] for s in ("var", "exkurt")}
    for _ in range(150):
        ch = [Moments.from_samples(c) for c in np.array_split(rng.gamma(2, 3, size=(8000, 1)), 24)]
        m, se = Moments.merge_all(ch), jackknife_se(ch)
        for s in est:
            est[s].append(m.stat(s)[0])
            jk[s].append(se[s][0] ** 2)
    for s in est:
        assert 0.8 < np.sqrt(np.mean(jk[s])) / np.std(est[s], ddof=1) < 1.25


@need_lane
def test_c_moments_match_trajectories():
    from ssafpga.simulate import _run
    m = Model.load(DIMER)
    os.environ["SSA_MOMENTS"], os.environ["SSA_MOMENT_BATCHES"] = "1", "5"
    out, _ = _run(m, 10.0, 2000, 3, 0, 4, "moments", 17)
    d = json.loads(out.strip().splitlines()[-1])
    traj, _ = _run(m, 10.0, 2000, 3, 0, 4, "traj", 17)
    X = np.array([[int(v) for v in l.split()[9:]] for l in traj.splitlines() if l.strip()])
    c, p = Moments.from_json(d["mom"]), Moments.from_samples(X)
    for k in ("mean", "M2", "M3", "M4"):
        assert np.allclose(getattr(c, k), getattr(p, k), rtol=1e-10, atol=1e-9)
    b = [Moments.from_json(q) for q in d["mom_b"]]
    assert len(b) == 5 and sum(q.n for q in b) == 2000
    assert np.allclose(Moments.merge_all(b).M4, c.M4, rtol=1e-10)
    del os.environ["SSA_MOMENT_BATCHES"]


@need_lane
@need_netstat
def test_two_exact_engines_agree():
    from ssafpga import engines as E
    p = E.Problem(Model.load(DIMER), 10.0)
    a = E.LaneC().run(p, 20000, 1, first=0, threads=8).parts
    b = E.RssaCpu().run(p, 20000, 2, threads=8).parts
    c = compare(a, b)
    assert all(c[s]["max_abs_z"] < 4.5 for s in c)


def _rates(**tps):
    dev = dict(lane_c="cpu", rssa_cpu="cpu", hybrid_cpu="cpu", tauleap_cpu="cpu", dm_gpu="gpu", board="board")
    fixed = dict(dm_gpu=0.6, board=15.0)
    return {k: S.Rate(k, dev[k], v, fixed.get(k, 0.05), 1000.0, "test") for k, v in tps.items()}


def test_schedule_finishes_together():
    r = list(_rates(rssa_cpu=1000.0, dm_gpu=4000.0).values())
    T, sh = S._schedule(r, 100000)
    assert abs(sum(sh.values()) - 1) < 1e-9
    assert abs(1000 * (T - 0.05) + 4000 * (T - 0.6) - 100000) < 1e-6
    T1, sh1 = S._schedule(list(_rates(rssa_cpu=1000.0, board=1e6).values()), 100)   # board's fixed cost too big
    assert list(sh1) == ["rssa_cpu"] and abs(sh1["rssa_cpu"] - 1) < 1e-12


def test_plan_respects_accuracy_and_weight():
    prof = dict(key="test-no-log")
    rates = _rates(rssa_cpu=100.0, hybrid_cpu=5000.0, dm_gpu=400.0)
    exact_only = S.plan(prof, rates, S.Preferences(accuracy=0.0, weight=0.0), 10000)
    assert all(p.approx is None for p in exact_only)
    loose = S.plan(prof, rates, S.Preferences(accuracy=0.2, weight=0.0), 10000)
    assert loose[0].approx == "hybrid_cpu"                       # 50x faster wins on speed
    tight = S.plan(prof, rates, S.Preferences(accuracy=0.04, weight=0.0), 10000)
    assert all(p.approx is None for p in tight)                  # its prior bias (var 0.05) is over the limit
    fast = S.plan(prof, rates, S.Preferences(accuracy=0.0, weight=0.0), 10000)[0]
    frugal = S.plan(prof, rates, S.Preferences(accuracy=0.0, weight=1.0), 10000)[0]
    assert fast.time_s <= frugal.time_s and frugal.energy_j <= fast.energy_j
    assert len(fast.engines) >= len(frugal.engines)              # splitting buys time with energy
    late = S.plan(prof, rates, S.Preferences(accuracy=0.0, deadline_s=1e-3), 10000)
    assert not late[0].feasible                                  # reported, not refused


def test_n_from_precision():
    prof = dict(pilot_exkurt_p90=0.5)
    assert S._n_for(S.Preferences(precision=0.05, order=4), prof) == 9600
    assert S._n_for(S.Preferences(precision=0.05, order=2), prof) == 1000    # (2 + 0.5) / 0.05^2
    assert S._n_for(S.Preferences(n=123), prof) == 123


def test_regroup_keeps_the_ensemble():
    from ssafpga.moments import regroup
    rng = np.random.default_rng(5)
    X = rng.poisson(50, size=(3000, 2)).astype(float)
    tiny = [Moments.from_samples(X[i:i + 1]) for i in range(3000)]       # one trajectory per part
    g = regroup(tiny, 32)
    assert 28 <= len(g) <= 33 and sum(q.n for q in g) == 3000
    assert np.allclose(Moments.merge_all(g).M4, Moments.from_samples(X).M4, rtol=1e-9)
    assert all(q.M2.min() > 0 for q in g)


def test_execute_tail_remainder_is_taken():
    """Three engines whose tail rule would all decline a small remainder: it still gets run."""
    from ssafpga import supervise as S, engines as E

    class Fake(E.Engine):
        exact, uses_streams, device, method = True, False, "cpu", "fake"

        def __init__(self, name, rate, fixed):
            self.name, self.rate, self.fixed = name, rate, fixed

        def run(self, p, n, seed, first=None, threads=20, timeout=None):
            X = np.random.default_rng(seed).poisson(5, size=(n, 1))
            return E.Chunk(self.name, n, seed, first, [Moments.from_samples(X)], float(n), self.fixed + n / self.rate, {})

    engs = {"a": Fake("a", 1e4, 0.5), "b": Fake("b", 3e4, 0.6), "c": Fake("c", 2e4, 0.4)}
    rates = {k: S.Rate(k, "cpu", e.rate, e.fixed, 10.0, "test") for k, e in engs.items()}
    chunks = S._execute(None, None, rates, engs, S.Preferences(), 1, {"next": 0}, 50_123, list(engs))
    assert sum(c.n for c in chunks) == 50_123


def test_schedule_charges_the_smallest_job():
    # a GPU job lasts at least as long as its slowest trajectory, one per thread
    cpu = S.Rate("rssa_cpu", "cpu", 700.0, 0.05, None, "pilot")
    gpu = S.Rate("dm_gpu", "gpu", 800.0, 0.6, None, "table", min_s=13.0)
    T_cpu, _ = S._schedule([cpu], 1000)
    _, both = S._schedule([cpu, gpu], 1000)
    assert abs(T_cpu - (0.05 + 1000 / 700)) < 1e-9
    assert both["dm_gpu"] == 0                    # the CPU ends long before 13.6 s: no plan with the GPU at this n
    assert S._schedule([gpu], 1000)[0] >= 13.6
    T_big, _ = S._schedule([cpu, gpu], 1_000_000)
    assert T_big < 1_000_000 / 800               # at large n the floor does not bind


def test_cpu_alternatives_lists_every_exact_cpu_engine():
    rates = {"rssa_cpu": S.Rate("rssa_cpu", "cpu", 700.0, 0.05, 1e5, "pilot"),
             "jump_cpu": S.Rate("jump_cpu", "cpu", 600.0, 0.02, None, "pilot"),
             "dm_gpu": S.Rate("dm_gpu", "gpu", 800.0, 0.6, 1e5, "table")}
    prof = dict(key="test-cpu-alternatives", name="x")
    labels = {q.label() for q in S.plan(prof, rates, S.Preferences(n=10000, cpu_alternatives=False), 10000)}
    assert "jump_cpu" not in labels and "rssa_cpu" in labels
    alt = {q.label() for q in S.plan(prof, rates, S.Preferences(n=10000, cpu_alternatives=True), 10000)}
    assert {"jump_cpu", "rssa_cpu", "dm_gpu"} <= alt
    assert not any("rssa_cpu" in x and "jump_cpu" in x for x in alt)      # one engine per device


def test_execute_keeps_an_engine_the_plan_counted_on():
    """An engine whose smallest job outlasts the water-filled finish time still takes its first job:
    the plan counted on it (before, the dispatcher dropped it and the others did all the work)."""
    from ssafpga import supervise as S, engines as E

    class Fake(E.Engine):
        exact, uses_streams, method = True, False, "fake"

        def __init__(self, name, device, rate, fixed):
            self.name, self.device, self.rate, self.fixed = name, device, rate, fixed

        def run(self, p, n, seed, first=None, threads=20, timeout=None):
            X = np.random.default_rng(seed).poisson(5, size=(n, 1))
            return E.Chunk(self.name, n, seed, first, [Moments.from_samples(X)], float(n), self.fixed + n / self.rate, {})

    engs = {"a": Fake("a", "cpu", 300.0, 0.05), "g": Fake("g", "gpu", 2000.0, 0.6)}
    rates = {"a": S.Rate("a", "cpu", 300.0, 0.05, 10.0, "test"),
             "g": S.Rate("g", "gpu", 2000.0, 0.6, 10.0, "test", min_s=5.0)}
    chunks = S._execute(None, None, rates, engs, S.Preferences(), 1, {"next": 0}, 3000, list(engs))
    assert sum(c.n for c in chunks) == 3000
    assert sum(c.n for c in chunks if c.engine == "g") > 0


def test_energy_uses_learned_power_and_the_smallest_job():
    gpu = S.Rate("dm_gpu", "gpu", 800.0, 0.6, None, "table", min_s=13.0, power_w=45.0)
    J = S._energy([gpu], {"dm_gpu": 1.0}, 10, 13.6, S.Preferences())
    assert abs(J - 45.0 * (13.0 + 0.6)) < 1e-3                 # busy for its smallest job, at 45 W
    cpu = S.Rate("jump_cpu", "cpu", 1000.0, 0.02, None, "pilot", power_w=90.0)
    shared = {r.engine: r for r in S._shared([cpu, gpu], S.Preferences())}
    assert shared["jump_cpu"].power_w < 90.0                    # fewer threads beside the GPU: less power


def test_board_power_follows_the_image():
    from types import SimpleNamespace as N
    from ssafpga import images
    assert S.board_power(N(name="board")) == S.BOARD_POWER["direct"]
    assert S.board_power(N(name="board_vx")) == S.BOARD_POWER["voxel"]
    assert S.board_power(N(name="board_b", variant=None)) == S.BOARD_POWER["array"]
    assert S.board_power(N(name="board_b", variant=images.W7_AUTO)) == S.BOARD_POWER["array"]
    assert S.board_power(N(name="board_b", variant=images.AUTO_DDR_IMAGES[0])) == S.BOARD_POWER["ddr"]
    busy, idle = S.BOARD_POWER["array"]
    r = S.Rate("board_b", "board", 100.0, 0.0, None, "test", power_w=busy, idle_w=idle)
    for basis, watts in (("marginal", busy), ("gross", busy + idle)):
        assert abs(S._energy([r], {"board_b": 1.0}, 1000, 10.0, S.Preferences(energy_basis=basis)) - 10 * watts) < 1e-9


def test_check_is_sized_for_the_variance():
    # E5: a check of 1,000 exact trajectories caught a 0.13 variance bias 0 times in 20 at limit 0.1
    nc = S._n_check(S.Preferences(accuracy=0.1), 1_000_000, 9)
    assert 4000 < nc < 7000
    assert S._n_check(S.Preferences(accuracy=0.1), 5000, 9) == 5000          # never more than n
    assert S._n_check(S.Preferences(accuracy=0.1, order=1), 1_000_000, 9) < 2500   # mean only: smaller


def test_no_plan_lists_an_engine_without_work():
    # a cold board (100 s bring-up) gets no share of 100 trajectories: "cpu + board" would only
    # repeat the CPU plan under a misleading label (E7's first plan map showed such ties)
    cpu = S.Rate("jump_cpu", "cpu", 2600.0, 0.02, None, "pilot")
    brd = S.Rate("board", "board", 14000.0, 100.1, None, "table")
    labels = [q.label() for q in S.plan(dict(key="test-zero-share", name="x"), {"jump_cpu": cpu, "board": brd},
                                        S.Preferences(n=100), 100)]
    assert "jump_cpu + board" not in labels and "jump_cpu" in labels


def test_a_short_run_does_not_replace_a_long_runs_rate(tmp_path, monkeypatch):
    log = tmp_path / "log.jsonl"
    rec = lambda tps, wall: json.dumps(dict(key="k", model="m", rates={"jump_cpu": dict(traj_per_s=tps, wall_s=wall)}))
    log.write_text(rec(2600.0, 40.0) + "\n" + rec(726.0, 0.16) + "\n")
    monkeypatch.setattr(S, "LOG", log)
    assert S._learned("k")["jump_cpu"]["rate"]["traj_per_s"] == 2600.0
    log.write_text(log.read_text() + rec(2400.0, 5.0) + "\n")
    assert S._learned("k")["jump_cpu"]["rate"]["traj_per_s"] == 2400.0


def test_a_thread_scaled_rate_yields_to_one_measured_on_all_threads(tmp_path, monkeypatch):
    # RSSA on multistate: 11.3k/s scaled up from 15 threads in a CPU+GPU+board run, 7.5k/s on all 20
    log = tmp_path / "log.jsonl"
    rec = lambda r: json.dumps(dict(key="k", model="m", rates={"rssa_cpu": r}))
    log.write_text(rec(dict(traj_per_s=7500.0, wall_s=8.0)) + "\n"
                   + rec(dict(traj_per_s=11300.0, wall_s=93.0, scaled_threads=True)) + "\n")
    monkeypatch.setattr(S, "LOG", log)
    assert S._learned("k")["rssa_cpu"]["rate"]["traj_per_s"] == 7500.0


def test_a_power_from_a_mixed_run_is_learned_but_yields_to_one_measured_alone(tmp_path, monkeypatch):
    # E11: the hybrid only ever ran beside the board, so no power was learned and the plan priced it
    # at the 60 W default (half its measured energy)
    log = tmp_path / "log.jsonl"
    rec = lambda w, shared: json.dumps(dict(key="k", model="m", rates={"hybrid_cpu": dict(
        traj_per_s=50.0, wall_s=7.0, busy_W=w, **({"power_shared": True} if shared else {}))}))
    log.write_text(rec(125.0, True) + "\n")
    monkeypatch.setattr(S, "LOG", log)
    assert S._learned("k")["hybrid_cpu"]["busy_W"] == 125.0          # mixed run: better than the default
    log.write_text(log.read_text() + rec(100.0, False) + "\n" + rec(130.0, True) + "\n")
    assert S._learned("k")["hybrid_cpu"]["busy_W"] == 100.0          # the device alone wins
    # A noisy idle baseline must not poison the logarithmic energy score.
    log.write_text(log.read_text() + rec(-2.49, False) + "\n")
    assert S._learned("k")["hybrid_cpu"]["busy_W"] == 100.0
    log.write_text(rec(-2.49, False) + "\n")
    learned = S._learned("k")["hybrid_cpu"]
    assert "busy_W" not in learned and learned["rate"]["traj_per_s"] == 50.0


def test_ddr_whole_wave_split_and_contention():
    from ssafpga import engines as E

    prefs = S.Preferences(threads=20)
    cpu = S.Rate("jump_cpu", "cpu", 950, .01, None, "test")
    board = S.Rate("board_b", "board", 150, 0, None, "test", min_s=16/150, ddr_wave=16)
    shared = S._shared([cpu, board], prefs)
    assert shared[1].traj_per_s < board.traj_per_s
    assert S._shared([board], prefs)[0].traj_per_s == board.traj_per_s
    assert S._schedule(shared, 256)[0] > S._schedule([cpu], 256)[0]

    class Fake(E.Engine):
        def __init__(self, r):
            self.name, self.device = r.engine, r.device
            self.uses_streams = bool(r.ddr_wave)

        def streams(self, p):
            return 16

        def run(self, p, n, seed, first=None, threads=20, timeout=None):
            if self.uses_streams:
                assert n % 16 == 0
            return E.Chunk(self.name, n, seed, first, [], float(n), .01, {})

    board.traj_per_s = 1200
    rates = {r.engine: r for r in [cpu, board]}
    engines = {k: Fake(r) for k, r in rates.items()}
    for n in (9, 257, 8193):
        _, split = S._schedule(S._shared(list(rates.values()), prefs), n)
        for order in (list(rates), list(reversed(rates))):
            chunks = S._execute(None, None, rates, engines, prefs, 1, {"next": 0}, n, order)
            assert sum(c.n for c in chunks) == n
            assert sum(c.n for c in chunks if c.engine == "board_b") == round(split["board_b"]*n)


def test_array_gets_whole_rounds():
    """A part of a W7 round takes as long as a whole one: EGFR took 7.0 s in chunks of 512, 5.7 s in 640."""
    from ssafpga import engines as E

    board = S.Rate("board_b", "board", 224.7, 0, None, "test", min_s=320 / 224.7, wave=320, host=.06)
    assert S._schedule([board], 1000)[0] == pytest.approx(1280 / 224.7)
    sizes, firsts = [], []

    class Fake(E.Engine):
        name, device, uses_streams = "board_b", "board", True

        def streams(self, p):
            return 64

        def run(self, p, n, seed, first=None, threads=20, timeout=None):
            sizes.append(n), firsts.append(first)
            return E.Chunk(self.name, -(-n // 64) * 64, seed, first, [], float(n), .01, {})

    S._execute(None, None, {"board_b": board}, {"board_b": Fake()}, S.Preferences(), 1, {"next": 0}, 1500, ["board_b"])
    assert sizes == [640, 640, 220] and firsts == [0, 640, 1280]


def test_cpu_leaves_more_cores_when_the_board_needs_the_pc(monkeypatch):
    monkeypatch.setattr(S.os, "cpu_count", lambda: 20)
    prefs = S.Preferences(threads=20)
    cpu = S.Rate("jump_cpu", "cpu", 4470, .02, None, "test")

    def board(host):
        return S.Rate("board_b", "board", 5120, 0, None, "test", min_s=.0625, wave=320, host=host)
    names = ["jump_cpu", "board_b"]
    for host, threads in ((.38, 14), (0., 18)):              # many transfers per round; none
        assert S.cpu_threads(names, {"jump_cpu": cpu, "board_b": board(host)}, prefs) == threads
    slow = S._shared([cpu, board(.38)], prefs)
    assert slow[0].traj_per_s == pytest.approx(4470 * .7, rel=.02)
    assert slow[1].traj_per_s == pytest.approx(5120 / 1.38) and slow[1].min_s == pytest.approx(.0625 * 1.38)
    assert S._shared([board(.38)], prefs)[0].traj_per_s == 5120                    # alone: as measured


def test_default_gpu_power_follows_its_load():
    gpu = S.Rate("dm_gpu", "gpu", 1000., 0., None, "table")

    def watts(n):
        return S._energy([gpu], {"dm_gpu": 1.}, n, n / 1000, S.Preferences()) / (n / 1000)
    assert watts(1280) < 45 and watts(100_000) == pytest.approx(S.POWER["gpu"][0])


def test_gpu_time_from_its_floor_to_its_rate():
    """Measured 2026-12-24: seconds of run time, oscillator to T = 50 and multisite2 to T = 1."""
    osc = S.Rate("dm_gpu", "gpu", 2.3e9 / 1.447e5, .25, None, "table", min_s=1.15 * .668)
    multi = S.Rate("dm_gpu", "gpu", 1.72e8 / 5.216e4, .25, None, "table", min_s=1.15 * 2.117)
    for r, n, s in ((osc, 1024, .76), (osc, 8192, .89), (osc, 16384, 1.43), (osc, 65536, 5.07),
                    (multi, 1280, 2.41), (multi, 8192, 2.76), (multi, 16384, 5.0)):
        assert S._run_s(r, n) == pytest.approx(s, rel=.2)
        assert S._count(r, S._run_s(r, n)) == pytest.approx(n)
    # a set: every engine with a share ends together, and the shares add up
    board = S.Rate("board", "board", 12551., .1, None, "test")
    T, sh = S._schedule([board, osc], 20000)
    assert sum(sh.values()) == pytest.approx(1)
    assert osc.fixed_s + S._run_s(osc, 20000 * sh["dm_gpu"]) == pytest.approx(T, rel=1e-6)
    assert board.fixed_s + 20000 * sh["board"] / board.traj_per_s == pytest.approx(T, rel=1e-6)


def test_gpu_job_stays_within_its_cache():
    from types import SimpleNamespace as N
    from ssafpga import engines as E
    assert S._gpu_most(N(M=288, N=66)) == E.DmGpu.full_occupancy and S._gpu_most(N(M=18, N=9)) > 100_000
    sizes = []

    class Fake(E.Engine):
        name, device, uses_streams = "dm_gpu", "gpu", False

        def run(self, p, n, seed, first=None, threads=20, timeout=None):
            sizes.append(n)
            return E.Chunk(self.name, n, seed, first, [], float(n), .01, {})
    rate = S.Rate("dm_gpu", "gpu", 10_000., .25, None, "table", min_s=.7)
    S._execute(N(M=288, N=66), None, {"dm_gpu": rate}, {"dm_gpu": Fake()}, S.Preferences(), 1, {"next": 0}, 52_000, ["dm_gpu"])
    assert sum(sizes) == 52_000 and max(sizes) <= 1.25 * E.DmGpu.full_occupancy
