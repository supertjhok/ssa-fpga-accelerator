"""Supervisor v2 (docs/work_plan.md W2): output grid, engine capabilities, routing of models an
engine cannot run, the IR reference engine, per-time bias check, provenance."""
import math
import sys

import numpy as np
import pytest

from ssafpga import Model, config
from ssafpga import engines as E
from ssafpga import supervise as S
from ssafpga.ir_engine import simulate, why_not
from ssafpga.moments import Moments

sys.path.insert(0, str(config.ROOT / "compiler"))
import ir as I  # noqa: E402

ROOT = config.ROOT
BD = ROOT / "third_party" / "converted" / "tests" / "birth_death.net"
DIMER = ROOT / "third_party" / "converted" / "tests" / "dimerisation.net"
VILAR = ROOT / "stage0" / "models" / "vilar_oscillator.net"


def birth_death(k=20.0, gam=0.5):
    return I.ModelIR("bd", ["X"], [0], [I.Reaction("prod", {0: 1}, I.MassAction(k, {}), "cell"),
                                        I.Reaction("deg", {0: -1}, I.MassAction(gam, {0: 1}), "cell")],
                     ["cell"], [I.Compartment("cell", 1.0)])


def _z(X, theory):
    return (X.mean(0) - theory) / np.sqrt(np.maximum(theory, 1e-9) / X.shape[0])


# ---- the reference engine against theory (linear birth-death from 0 stays Poisson) -------------
def test_ir_ref_constant_volume_grid():
    times = [0.5, 1.0, 2.0, 4.0]
    X, _ = simulate(birth_death().to_json(), times, 3000, 1)
    th = np.array([40 * (1 - math.exp(-0.5 * t)) for t in times])
    assert np.max(np.abs(_z(X, th))) < 4
    assert np.allclose(X.var(0, ddof=1) / th, 1, atol=0.12)


def test_ir_ref_growth():
    g, times = 0.2, [1.0, 2.0, 3.0]
    X, _ = simulate(I.with_growth(birth_death(), g, None).to_json(), times, 3000, 2)
    th = np.array([20 / (0.5 + g) * (math.exp(g * t) - math.exp(-0.5 * t)) for t in times])
    assert np.max(np.abs(_z(X, th))) < 4
    assert np.allclose(X.var(0, ddof=1) / th, 1, atol=0.12)        # binomial thinning keeps it Poisson


def test_ir_ref_growth_division():
    g, times = 0.5, [1.0, 2.0, 3.0]                                  # divisions at 1.39 and 2.77
    X, _ = simulate(I.with_growth(birth_death(), g, 2.0).to_json(), times, 3000, 3)

    def ode(T):
        td, x, t, birth = math.log(2) / g, 0.0, 0.0, 0.0
        while t < T - 1e-12:
            h = min(1e-4, T - t, birth + td - t)
            x += (20 * math.exp(g * (t - birth)) - 0.5 * x) * h
            t += h
            if t >= birth + td - 1e-12:
                x, birth = x / 2, t
        return x
    th = np.array([ode(t) for t in times])
    assert np.max(np.abs(_z(X, th))) < 4
    assert np.allclose(X.var(0, ddof=1) / th, 1, atol=0.12)


def test_ir_ref_time_event():
    """k doubles at t = 2 (a parameter scale changed by an event)."""
    m = birth_death()
    m.parameters["kp"] = 1.0
    m.reactions[0].prop.scales["P:kp"] = 1.0
    m.events.append(I.Event("e", {"time": 2.0}, [I.Assignment("parameter", "kp", [("c", 2.0)])]))
    times = [2.0, 4.0]
    X, _ = simulate(m.to_json(), times, 3000, 4)
    m2 = 40 * (1 - math.exp(-1.0))
    th = np.array([m2, 80 + (m2 - 80) * math.exp(-1.0)])
    assert np.max(np.abs(_z(X, th))) < 4


def test_ir_ref_reproducible():
    js = I.with_growth(birth_death(), 0.3, 2.0).to_json()
    a, _ = simulate(js, [1.0, 3.0], 50, 7, first=10)
    b, _ = simulate(js, [1.0, 3.0], 50, 7, first=10)
    assert np.array_equal(a, b)


def test_why_not():
    m = birth_death()
    assert why_not(m) is None
    m.reactions[1].prop = I.Program("time", [("n", 0), ("t",), ("*",)])
    assert why_not(m) is None                            # W3: interval bounds over a window
    m.events.append(I.Event("e", {"time": 1.0}, [I.Assignment("compartment", "cell", [("c", 2.0)])]))
    assert "assigns a compartment" in why_not(m)


# ---- capabilities and routing -----------------------------------------------------------------
def test_problem_grid_and_features():
    m = Model.load(BD)
    p = E.Problem(m, 4.0)
    assert p.times == (4.0,) and p.plain and p.features == {"mass_action"}
    assert E.Problem(m, 4.0, times=[4, 1, 2]).times == (1.0, 2.0, 4.0)
    with pytest.raises(ValueError):
        E.Problem(m, 4.0, times=[1, 2])
    g = E.Problem(m.with_growth(0.1), 4.0)
    assert not g.plain and {"division", "volume_exponential"} <= g.features and g.M == 2 and g.N == 2


def test_capabilities():
    m = Model.load(BD)
    plain, grown = E.Problem(m, 4.0), E.Problem(m.with_growth(0.1), 4.0)
    grid = E.Problem(m, 4.0, times=[1, 2, 4])
    for cls in E.ALL:
        e = cls() if cls is not E.Board else cls(False)
        if e.name in ("ode_cpu", "ode_gpu"):
            assert all("rate rules" in e.capable(q) for q in (plain, grown, grid))
            continue
        if e.name in ("ir_ref", "rssa_cpu", "hybrid_cpu", "jump_cpu", "tauleap_cpu", "dm_gpu",    # W3/W4: they read the IR
                      "lane_c", "board", "tauleap_gpu"):                                         # W5: timeline; W6
            assert e.capable(plain) is None and e.capable(grown) is None and e.capable(grid) is None
            continue
        if e.name == "mfk_ssa":
            assert e.capable(plain) is None and e.capable(grown) and e.capable(grid) is None
            continue
        if e.name == "board_b":
            assert e.capable(plain) is None and e.capable(grown) and e.capable(grid)
            continue
        assert e.name in ("split_cpu", "split_gpu", "board_vx")         # lattices only (W6)
        assert all("lattice" in e.capable(q) for q in (plain, grown, grid))


def test_lattice_routing():
    """W6: an IR lattice keeps growth inside the voxels; the board and lane_c refuse it, every IR engine and the
    splitting engines take it."""
    m = Model.load(BD).with_growth(0.1).on_lattice((2, 2), {Model.load(BD).species[0]: 1.0})
    p = E.Problem(m, 4.0, times=[1, 2, 4])
    assert {"lattice", "division", "volume_exponential"} <= p.features and p.N == 8
    hops = [r for r in m.ir.reactions if r.note == "hop"]
    assert len(hops) == 8 and all(r.prop.scales == {f"V:{m.ir.compartments[0].id}": -1.0} for r in hops)
    for cls in E.ALL:
        e = cls() if cls is not E.Board else cls(False)
        why = e.capable(p)
        if e.name in ("ode_cpu", "ode_gpu"):
            assert "rate rules" in why
        elif e.name in ("lane_c", "board", "board_b", "mfk_ssa"):
            assert "lattice" in why
        else:
            assert why is None, (e.name, why)


def test_order3_capability():
    """tauleap.c computes C(x, k) only for k <= 2: tauleap_cpu sends order 3 to hybrid.c's tau-leaping mode."""
    net = I.ModelIR("tri", ["A", "B"], [30, 0], [I.Reaction("r", {0: -3, 1: 1}, I.MassAction(1e-3, {0: 3}), "c"),
                                                  I.Reaction("b", {1: -1, 0: 3}, I.MassAction(1.0, {1: 1}), "c")],
                    ["c", "c"], [I.Compartment("c", 1.0)])
    p = E.Problem(Model(None, ROOT / "tri.net", net), 1.0)
    assert E.TauLeapCpu().capable(p) is None and E.TauLeapCpu()._exe(p) == "hybrid.exe"
    assert E.RssaCpu().capable(p) is None
    assert E.JumpCpu().capable(p) is None and E.DmGpu().capable(p) is None


def test_key_unchanged_for_plain_single_time():
    """Rates learned before v2 still apply: the key of a plain model at one time is the old one."""
    import hashlib
    from run_netstat import export
    m = Model.load(DIMER)
    old = hashlib.sha1((export(m) + "|T=3").encode()).hexdigest()[:16]
    assert S._key(E.Problem(m, 3.0)) == old
    assert S._key(E.Problem(m, 3.0, times=[1, 3])) != old


def test_routed_not_failed():
    """Growth + division: only the engines that run it are used (W3: rssa_cpu, jump_cpu, hybrid.c; W2: ir_ref;
    W5: lane_c); the others are listed with the reason; moments at every grid time, with provenance."""
    m = Model.load(BD).with_growth(0.3)
    r = S.run(m, 3.0, S.Preferences(n=400, threads=4, devices=("cpu",)), times=[1.0, 2.0, 3.0], verbose=False)
    eng = r.plan.engines[0]
    assert r.plan.engines in (["rssa_cpu"], ["jump_cpu"], ["ir_ref"])
    assert "window-averaged" in r.profile["excluded"]["lane_c"]  # capable, but growth uses W5 rate averages
    assert "jump_cpu" not in r.profile["excluded"]          # runs division on the IR since W3
    assert r.n == 400 and r.times == [1.0, 2.0, 3.0] and len(r.stats["mean"]) == 3 * len(r.species)
    assert r.provenance["engines"][eng]["share"] == 1.0
    assert "division" in r.provenance["engines"][eng]["features"]
    assert r.at(2.0)["t"] == 2.0 and r.at()["t"] == 3.0
    assert r.at(1.0)["stats"]["mean"][0] < r.at(3.0)["stats"]["mean"][0]


def test_plain_model_keeps_fast_engines():
    m = Model.load(DIMER)
    r = S.run(m, 1.0, S.Preferences(n=200, threads=4, devices=("cpu",), pilot_s=1.0), plan_only=True, verbose=False)
    assert r.profile["excluded"]["ir_ref"] == "a faster exact engine covers this model"
    assert "ir_ref" not in r.plan.engines and r.times == [1.0]


# ---- bias check per grid time -----------------------------------------------------------------
def test_bias_check_per_time():
    rng = np.random.default_rng(5)
    G, K = 3, 2
    exact = [Moments.from_samples(rng.normal(10, 1, size=(400, G * K))) for _ in range(32)]
    shift = np.zeros(G * K)
    shift[2 * K] = 0.5                                                 # a bias at the last time only
    approx = [Moments.from_samples(rng.normal(10, 1, size=(400, G * K)) + shift) for _ in range(32)]
    bc = S._bias_check(approx, exact, S.Preferences(accuracy=0.1, order=2), "x", (1.0, 2.0, 3.0))
    assert not bc["pass"] and "mean" in bc["failed"]
    w = bc["worst_per_time"]["mean"]
    assert w[2] > 0.4 and max(w[:2]) < 0.1


def test_board_pilot_is_priced_as_a_10g_job(monkeypatch):
    """A serving board without a log: 50 ms per call, not the JTAG path's 48 s, and the lanes' own rate."""
    from types import SimpleNamespace
    L, ev, clock = 9, 2000.0, 200e6
    p = SimpleNamespace(name="x")
    b = E.Board()
    monkeypatch.setattr(b, "prepare", lambda *a: None)
    monkeypatch.setattr(b, "costs", lambda p: (E.Board.net_fixed_s, E.Board.net_program_s, 0.0))

    def run(p, n, seed, first=0, threads=20, timeout=None):
        drain = (n + 64 * L) * ev / (L * clock)
        return E.Chunk("board", n, seed, first, [], n * ev, drain + 0.05, dict(path="10G", streams=64 * L, drain_s=drain))
    monkeypatch.setattr(b, "run", run)
    r, chunks = S._pilot(b, p, S.Preferences(), None, n0=1024, budget=12.0)
    assert r.traj_per_s == pytest.approx(L * clock / ev) and r.events_per_traj == ev
    for n in (585, 100_000):
        assert S._schedule([r], n)[0] == pytest.approx(run(p, n, 1).wall_s, rel=1e-6)
    # the plan now sees that the board is the faster engine
    cpu = S.Rate("rssa_cpu", "cpu", 1e4, 0.05, ev, "test")
    best = S.plan(dict(key="none"), dict(board=r, rssa_cpu=cpu), S.Preferences(weight=0.5), 100_000)[0]
    assert "board" in best.engines
