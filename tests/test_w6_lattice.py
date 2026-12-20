"""W6 (docs/work_plan.md): lattices in the model IR (compiler/lattice.py) and the splitting engines on them."""
import math
import sys

import numpy as np
import pytest

from ssafpga import Model, config
from ssafpga import engines as E

for d in ("compiler", "study", "stage0"):
    sys.path.insert(0, str(config.ROOT / d))
import bngnet  # noqa: E402
import ir as I  # noqa: E402
import lattice  # noqa: E402
import spatial  # noqa: E402


def _bind(n0=200, c=5e-3):
    rx = [bngnet.Reaction(reactants={0: 1, 1: 1}, products={2: 1}, c=c, k_bng=c, rate_expr=repr(c), name="on"),
          bngnet.Reaction(reactants={2: 1}, products={0: 1, 1: 1}, c=1.0, k_bng=1.0, rate_expr="1.0", name="off")]
    return bngnet.Network(name="bind", species=["A", "B", "C"], x0=[n0, n0, 0], reactions=rx, params={})


HOP = {"A": 4.0, "B": 4.0, "C": 2.0}


def test_neighbours():
    nb = lattice.neighbours((2, 3))
    assert nb[0] == [3, 1] and sorted(nb[4]) == [1, 3, 5] and sum(map(len, nb)) == 2 * (1 * 3 + 2 * 2)
    assert lattice.neighbours((3,)) == [[1], [0, 2], [1]]


def test_matches_study_compartmentalize():
    """The IR expansion equals study/spatial.compartmentalize's network: same species order, initial counts,
    and the same reactions with the same constants (as a multiset of (reactants, net change, c))."""
    net = _bind()
    a = lattice.on_lattice(I.from_network(net), (2, 2, 2), HOP)
    b = spatial.compartmentalize(net, (2, 2, 2), HOP)
    assert list(a.x0) == list(b.x0) and len(a.reactions) == len(b.reactions)

    def key_ir(r):
        return (tuple(sorted(r.prop.pattern.items())), tuple(sorted((k, v) for k, v in r.net.items() if v)), round(r.prop.c, 12))

    def key_net(r):
        return (tuple(sorted(r.reactants.items())), tuple(sorted((k, v) for k, v in r.net().items() if v)), round(r.c, 12))

    assert sorted(map(key_ir, a.reactions)) == sorted(map(key_net, b.reactions))
    assert sum(r.note == "hop" for r in a.reactions) == 3 * 2 * 12
    assert "lattice" in a.features


def test_text_carries_hops_and_voxels():
    m = lattice.on_lattice(I.from_network(_bind()), (2, 2), HOP)
    lines = I.to_text(m, (1.0,)).splitlines()
    hops = next(l for l in lines if l.startswith("hops ")).split()
    vox = next(l for l in lines if l.startswith("voxels ")).split()
    assert int(hops[1]) == 3 * 2 * 4 and int(vox[1]) == 4 and vox[2:] == [str(i // 3) for i in range(12)]


def test_volume_law_refused_without_volume():
    """A rate-law program in the lattice compartment that reads its species but not V(cid) cannot be split per
    voxel correctly: refused unless programs="per_voxel"."""
    code = [["c", 2.0], ["n", 0], ["*"], ["c", 3.0], ["n", 0], ["+"], ["/"]]
    m = I.ModelIR("mm", ["S", "P"], [50, 0], [I.Reaction("mm", {0: -1, 1: 1}, I.Program("rational", code), "c")],
                  ["c", "c"], [I.Compartment("c", 1.0)])
    with pytest.raises(ValueError):
        lattice.on_lattice(m, (2,), {"S": 1.0})
    assert len(lattice.on_lattice(m, (2,), {"S": 1.0}, programs="per_voxel").reactions) == 2 + 2


need_cpu = pytest.mark.skipif(not (config.ROOT / "study" / "hybrid.exe").exists(), reason="build study/hybrid.exe")


@need_cpu
def test_startup_cuts_preserve_grid_and_time_events():
    ir = lattice.on_lattice(I.from_network(_bind()), (2, 2), HOP)
    h = 1 / 64
    ir.events.append(I.Event("dose", {"time": 3*h/16}, [I.Assignment("species", "0", [["c", 7.]])]))
    m = Model(None, config.ROOT / "bind.net", ir)
    grid = (h/16, h, 2*h)
    p = E.Problem(m, 2*h, times=grid)
    engine = E.SplitCpu(kdt=4*h, levels=3)
    c = engine.run(p, 512, 811, threads=1)
    # h/16 (grid), h/8, 3h/16 (event), h/4, h/2, h, 2h
    assert c.info["steps_per_traj"] == 14
    assert c.mom.mean.size == 3 * p.N
    explicit = E.Problem(m, 2*h, times=(h/16, h/8, h/4, h/2, h, 2*h))
    ref = E.SplitCpu(kdt=4*h).run(explicit, 512, 811, threads=1)
    for stat in ("mean", "var", "skew", "exkurt"):
        np.testing.assert_allclose(c.mom.stat(stat).reshape(3, -1),
                                   ref.mom.stat(stat).reshape(6, -1)[[0, 4, 5]])


@pytest.mark.parametrize("args", [dict(levels=-1), dict(levels=2.5), dict(levels=21),
                                  dict(kdt=0), dict(kdt=float("nan"))])
def test_invalid_split_settings(args):
    with pytest.raises(ValueError):
        E.SplitCpu(**args)


@need_cpu
def test_early_refinement_reduces_crowded_corner_bias():
    # W6 lin2d, with fewer trajectories than the full numerical comparison.
    from w6_growth_check import cases
    make, T, _, _ = cases()["lin2d"]
    p = E.Problem(Model(None, config.ROOT / "lin2d.net", make(True)), T)
    ref = E.RssaCpu().run(p, 1024, 19100).mom
    ordinary = E.SplitCpu().run(p, 512, 19101)
    early = E.SplitCpu(levels=6).run(p, 512, 19102)
    assert early.info["steps_per_traj"] == ordinary.info["steps_per_traj"] + 12
    j = p.values.index("B@0")
    sd = np.sqrt(ref.var[j])
    assert abs(ordinary.mom.mean[j] - ref.mean[j]) > 2 * sd
    assert abs(early.mom.mean[j] - ref.mean[j]) < .5 * sd


@need_cpu
def test_supervised_startup_with_unresolved_check(monkeypatch, tmp_path):
    import json
    from ssafpga import supervise as S
    model = Model(_bind(), config.ROOT / "bind.net").on_lattice((2, 2), HOP)
    monkeypatch.setattr(E, "ALL", [E.RssaCpu, E.SplitCpu])
    monkeypatch.setattr(S, "LOG", tmp_path / "runs.jsonl")
    monkeypatch.setattr(S, "_Meter", lambda: NoMeter())

    class NoMeter:
        def start(self):
            pass

        def stop(self):
            return {}

    # A small ensemble cannot establish equivalence. Reuse exact check
    # trajectories in the fallback, or clearly label retained approximations.
    keys = []
    for fallback, levels in [(True, 6), (False, 0)]:
        prefs = S.Preferences(devices=("cpu",), n=128, order=2, accuracy=.1, threads=2,
                              split_cpu_levels=levels, split_cpu_kdt=.0125, pilot_s=.3,
                              fallback_exact=fallback)
        r = S.run(model, .05, prefs, verbose=False, force="split_cpu, then check on rssa_cpu")
        keys.append(r.profile["key"])
        assert r.bias_check["status"] == "unresolved"
        assert r.bias_check["fallback_used"] is fallback
        assert "UNRESOLVED" in r.report()
        assert f"startup levels {levels}" in r.profile["eligible"]["split_cpu"]
        if fallback:
            assert set(r.provenance["engines"]) == {"rssa_cpu"} and r.n == 128
            assert set(json.loads(S.LOG.read_text())["rates"]) == {"rssa_cpu", "split_cpu"}
        else:
            assert "split_cpu" in r.provenance["engines"]
            assert "without validation" in r.report()
    assert keys[0] != keys[1]


def _two_sample(a, b, na, nb):
    ok = (a.mean > 1) & (a.var > 0.5)
    z = np.abs(a.mean - b.mean)[ok] / np.sqrt((a.var + b.var)[ok] / ((na + nb) / 2))
    return float(np.sqrt((z ** 2).mean())), float(z.max())


@need_cpu
def test_split_cpu_against_exact():
    p = E.Problem(Model(None, config.ROOT / "bind.net", lattice.on_lattice(I.from_network(_bind()), (2, 2, 2), HOP)), 1.0)
    n = 4000
    ex = E.RssaCpu().run(p, n, 3).mom
    sp = E.SplitCpu()
    c = sp.run(p, n, 4)
    assert c.info["hops_per_traj"] > 0 and c.info.get("mode") == "split"
    rms, zmax = _two_sample(ex, c.mom, n, n)
    assert rms < 1.6 and zmax < 5, (rms, zmax)


need_gpu = pytest.mark.skipif(not E.GPU_IR_EXE.exists(), reason="build stage0/cuda/ssa_ir.exe")


@need_gpu
@pytest.mark.parametrize("vox", [0, 2])
def test_gpu_startup_matches_explicit_cuts(vox, monkeypatch):
    """Identical random streams with internal cuts or equivalent output times."""
    monkeypatch.setenv("SSA_IR_VOX", str(vox))
    ir = lattice.on_lattice(I.from_network(_bind()), (4, 4), HOP)
    h = 1 / 64
    ir.events.append(I.Event("dose", {"time": 3*h/16}, [I.Assignment("species", "0", [["c", 7.]])]))
    m = Model(None, config.ROOT / "bind.net", ir)
    # The prefix spans the initial four-step launch of the voxel kernel.
    p = E.Problem(m, 2*h, times=(h/16, h, 2*h))
    c = E.SplitGpu(kdt=4*h, levels=6).run(p, 256, 811)
    assert c.info["voxel_parallel"] == int(vox == 2)
    assert c.info["split_levels"] == 6
    if vox:
        assert c.info["launches"] > 1
    explicit = E.Problem(m, 2*h, times=(h/64, h/32, h/16, h/8, h/4, h/2, h, 2*h))
    ref = E.SplitGpu(kdt=4*h).run(explicit, 256, 811)
    for stat in ("mean", "var", "skew", "exkurt"):
        np.testing.assert_array_equal(c.mom.stat(stat).reshape(3, -1),
                                      ref.mom.stat(stat).reshape(8, -1)[[2, 6, 7]])


@need_gpu
def test_gpu_reference_ignores_standalone_split_options(monkeypatch):
    for name in ("SSA_IR_SPLIT", "SSA_IR_SPLIT_LEVELS", "SSA_IR_TAU"):
        monkeypatch.setenv(name, "invalid")
    m = Model(_bind(), config.ROOT / "bind.net").on_lattice((2, 2), HOP)
    p = E.Problem(m, .01)
    assert E.DmGpu().run(p, 32, 13).info["mode"] == "exact"
    assert E.SplitGpu(levels=2).run(p, 32, 13).info["split_levels"] == 2
    assert E.TauLeapGpu().run(p, 32, 13).info["mode"] == "tau"


def test_automatic_cpu_and_gpu_startup():
    from ssafpga import supervise as S
    from w6_growth_check import cases
    prefs = S.Preferences(split_cpu_levels="auto", split_gpu_levels="auto", split_gpu_kdt=.0125)
    cpu, gpu = E.SplitCpu(), E.SplitGpu()
    for name in ("lin2d", "exp1e3"):
        make, T, _, _ = cases()[name]
        p = E.Problem(Model(None, config.ROOT / "bind.net", make(True)), T)
        schedules = S._configure_splits(p, prefs, [cpu, gpu])
        if name == "lin2d":
            assert (cpu.levels, gpu.levels) == (6, 4)
            assert schedules["split_cpu"]["initial_loss_rate"] == pytest.approx(1638.4)
            assert schedules["split_gpu"]["limiting_species"] == "A@0"
        else:
            assert (cpu.levels, gpu.levels) == (0, 0)
        assert gpu._mode_env(p)["SSA_IR_SPLIT_LEVELS"] == str(gpu.levels)


@need_cpu
@need_gpu
def test_supervised_gpu_startup_and_cpu_reference(monkeypatch, tmp_path):
    from ssafpga import supervise as S
    from w6_growth_check import cases
    make, T, _, _ = cases()["lin2d"]
    model = Model(None, config.ROOT / "lin2d.net", make(True))
    monkeypatch.setattr(E, "ALL", [E.RssaCpu, E.SplitGpu])
    monkeypatch.setattr(S, "LOG", tmp_path / "trial.jsonl")
    # Skip calibration only. Dispatch actual CUDA and RSSA chunks.
    monkeypatch.setattr(S, "_learned", lambda key: {
        e.name: {"rate": {"traj_per_s": 1000}} for e in E.ALL})
    keys = []
    for levels in (0, "auto"):
        prefs = S.Preferences(accuracy=.1, order=2, threads=4, n=128, split_gpu_levels=levels,
                              fallback_exact=False)
        r = S.run(model, T, prefs, plan_only=levels == 0, verbose=False,
                  force="split_gpu, then check on rssa_cpu")
        keys.append(r.profile["key"])
    assert keys[0] != keys[1]
    assert r.profile["split_schedules"]["split_gpu"]["levels"] == 6
    assert r.bias_check["exact_n"] == r.bias_check["approx_n"] == 128
    assert set(r.provenance["engines"]) == {"split_gpu", "rssa_cpu"}
    assert "startup levels 6" in r.provenance["engines"]["split_gpu"]["method"]


@need_gpu
@need_cpu
@pytest.mark.parametrize("shape", [(2, 2, 2), (4, 4, 2)])
def test_split_gpu_against_cpu(shape):
    """Both GPU paths: one thread per trajectory (< 32 voxels) and voxel-parallel (32 voxels)."""
    p = E.Problem(Model(None, config.ROOT / "bind.net", lattice.on_lattice(I.from_network(_bind()), shape, HOP)), 1.0)
    n = 4096
    a, b = E.SplitCpu().run(p, n, 5), E.SplitGpu().run(p, n, 6)
    assert b.info["voxel_parallel"] == (1 if shape[0] * shape[1] * shape[2] >= 32 else 0)
    rms, zmax = _two_sample(a.mom, b.mom, n, n)
    assert rms < 1.6 and zmax < 5, (rms, zmax)


need_vl = pytest.mark.skipif(not (config.ROOT / "study" / "voxel_lane.exe").exists(), reason="build study/voxel_lane.exe")


@need_vl
@pytest.mark.parametrize("n0,shape,steps", [(1000, (4, 4, 4), 4), (100000, (4, 4, 2), 3), (3000, (5, 3), 4), (500, (7,), 3)])
def test_diffusion_spec_c_copy_bit_exact(tmp_path, n0, shape, steps):
    """study/voxel_lane.c SPEC mode against stage1/ssa_model/diffuse.py: counts and every job's RNG state after
    several half steps (alias and normal paths; 1-, 2- and 3-D lattices)."""
    import math
    import random
    import subprocess
    sys.path.insert(0, str(config.ROOT / "stage1"))
    from ssa_model import diffuse as D
    net = bngnet.Network(name="b", species=["A", "B", "C"], x0=[n0, n0 // 3, n0 // 7],
                         reactions=[bngnet.Reaction(reactants={0: 1, 1: 1}, products={2: 1}, c=1e-3, k_bng=1e-3,
                                                    rate_expr="0.001", name="on")], params={})
    hop = {"A": 16.0, "B": 0.0, "C": 8.0}
    (tmp_path / "in.txt").write_text(spatial.os_input(net, shape, hop))
    h = 0.05 / 16 / 2
    q = [1 - math.exp(-hop[s] * h) if hop[s] else 0 for s in net.species]
    nbr = D.neighbours(shape)
    leave, split = D.leave_tables(q, [len(b) for b in nbr]), D.split_tables()
    (tmp_path / "tabs.txt").write_text(D.export_tables(leave, split, 3))
    V = len(nbr)
    rnd = random.Random(n0)
    seeds = [(rnd.getrandbits(64), rnd.getrandbits(64)) for _ in range(V * 3)]
    (tmp_path / "st.txt").write_text(f"{steps}\n" + "".join(f"{a} {b}\n" for a, b in seeds))
    lines = (tmp_path / "in.txt").read_text().split("\n")
    x = [list(map(int, lines[2 + v].split())) for v in range(V)]
    rngs = [[D.Rng(*seeds[v * 3 + i]) for i in range(3)] for v in range(V)]
    for _ in range(steps):
        D.half_step(x, rngs, nbr, [qi > 0 for qi in q], leave, split)
    env = dict(config.tool_env(), VL_SPEC=str(tmp_path / "tabs.txt"), VL_SELFTEST=str(tmp_path / "st.txt"))
    r = subprocess.run([str(config.ROOT / "study" / "voxel_lane.exe"), str(tmp_path / "in.txt"), "1", "1", "1", "0.003125"],
                       capture_output=True, text=True, env=env)
    out = r.stdout.split("\n")
    assert list(map(int, out[0].split())) == [c for row in x for c in row]
    assert [tuple(map(int, l.split())) for l in out[1:1 + 3 * V]] == [(g.s0, g.s1) for row in rngs for g in row]


def test_voxel_lane_reference_conserves_and_ends_together():
    """stage1/ssa_model/voxel.py (the voxel-slot lane's reference): every slot ends at T_end with a FINAL
    record, A + C and B + C are conserved by reactions and diffusion, and the barrier count is checked."""
    import math
    import random
    sys.path.insert(0, str(config.ROOT / "stage1"))
    from ssa_model import diffuse as D
    from ssa_model import voxel as VX
    from ssa_model.lane_a import FINAL, CompiledModel, LaneConfig
    rx = lambda r, p, c, n: bngnet.Reaction(reactants=r, products=p, c=c, k_bng=c, rate_expr=repr(c), name=n)
    net = bngnet.Network(name="b", species=["A", "B", "C"], x0=[0, 0, 0],
                         reactions=[rx({0: 1, 1: 1}, {2: 1}, 0.064, "on"), rx({2: 1}, {0: 1, 1: 1}, 1.0, "off")], params={})
    m, cfg = CompiledModel.from_network(net, LaneConfig.Mc), LaneConfig(count_bits=17)
    T, steps = 0.0625, 16
    Ft = 62 - max(1, math.ceil(math.log2(T + 1)))
    h_int = (1 << Ft) // 256
    nbr = D.neighbours((4, 4, 4))
    q = [1 - math.exp(-k / 512) for k in (16.0, 16.0, 8.0)]
    leave, split = D.leave_tables(q, [len(b) for b in nbr]), D.split_tables()
    rnd = random.Random(5)
    x0 = [[1000 if v == 0 else 5, 300 + v, 40] for v in range(64)]
    streams = [(rnd.getrandbits(64), rnd.getrandbits(64)) for _ in range(64)]
    dr = [[D.Rng(rnd.getrandbits(64), rnd.getrandbits(64)) for _ in range(3)] for _ in range(64)]
    recs = VX.simulate(m, cfg, VX.timeline(m, h_int), T, x0, streams, steps + 1, nbr, [True] * 3, leave, split, dr)
    fin = [r[-1] for r in recs]
    assert all(r.kind == FINAL and r.t == h_int * steps for r in fin)
    tot = lambda xs, i: sum(x[i] for x in xs)
    assert tot([f.x for f in fin], 0) + tot([f.x for f in fin], 2) == tot(x0, 0) + tot(x0, 2)
    assert tot([f.x for f in fin], 1) + tot([f.x for f in fin], 2) == tot(x0, 1) + tot(x0, 2)
    assert sum(f.stats[0] for f in fin) > 0
    with pytest.raises(ValueError):          # T_end not reached by the barriers: a slot ends early
        VX.simulate(m, cfg, VX.timeline(m, h_int), T, x0, streams, steps + 3, nbr, [True] * 3, leave, split, dr)


def test_diffuse_pkg_matches_its_generator():
    """stage2/rtl/diffuse_pkg.sv (the diffusion unit's normal bin edges and square-root table) is what
    stage2/sim_diffuse.py's pkg_text() builds from stage1/ssa_model/diffuse.py."""
    for d in ("stage1", "stage2"):
        sys.path.insert(0, str(config.ROOT / d))
    from sim_diffuse import pkg_text
    assert (config.ROOT / "stage2" / "rtl" / "diffuse_pkg.sv").read_text(encoding="utf-8") == pkg_text()


def _vx_ir(law, div=None, shape=(4, 4, 4), hop=(16.0, 16.0, 8.0), n0=1024):
    for d in ("stage1", "stage2"):
        sys.path.insert(0, str(config.ROOT / d))
    from sim_voxel import _bind_ir
    return _bind_ir(n0, 1e-3, shape, hop, I.VolumeLaw(*law), div=div)


def test_lane_vx_tau_barriers():
    """R2 on voxel lanes (ssafpga/lane_vx.py): the diffusion barriers sit at equal steps of
    tau = integral (V / V0)^(-2/D), so with fixed tables each half step's hop exposure is k h0 / 2."""
    import math
    from ssafpga.lane_vx import _tau_schedule, compile_vx
    j = compile_vx(_vx_ir(("exponential", 0.7)), 1.0)
    a = 2 / 3
    tau = lambda t: -math.expm1(-a * 0.7 * t) / (a * 0.7)
    gaps = [tau(b) - tau(a_) for a_, b in zip([0.0] + j.barriers[:-1], j.barriers)]
    assert max(abs(g - j.h0) for g in gaps) < 1e-12
    assert j.barriers[-1] == 1.0 and j.nbar == len(j.barriers) + 1 and not j.divisions
    assert all(q == -math.expm1(-k * j.h0 / 2) for q, k in zip(j.q, j.k))
    # constant volume: tau = t, barriers in equal t steps
    j0 = compile_vx(_vx_ir(("constant", 0.0)), 1.0)
    assert max(abs(b - (i + 1) * j0.h0) for i, b in enumerate(j0.barriers)) < 1e-12
    # linear growth, D = 2 (the log closed form), across a division: tau continuous, inverse consistent
    c = I.Compartment("c", 1.0, I.VolumeLaw("linear", 4.0), I.Division(2.0, 1.0))
    tau2, tinv2, divs = _tau_schedule(c, 2, 0.6)
    assert [round(d, 12) for d in divs] == [0.25, 0.5]
    for t in (0.1, 0.25, 0.3, 0.55, 0.6):
        assert abs(tinv2(tau2(t)) - t) < 1e-12
    assert abs(tau2(0.25) - 0.25 * math.log(2)) < 1e-12           # integral of 1 / (1 + 4 t) over [0, 1/4]


def test_refined_voxel_banks_and_bus_words():
    from ssafpga import board_vx
    from ssafpga.lane_vx import _tau_schedule, compile_vx
    from ssa_model import diffuse as D
    import host
    ir = _vx_ir(("linear", 16.0), div=(2.0, 1.0, []), shape=(8, 8), hop=(8., 0., 4.))
    T = 3 / 32
    base = compile_vx(ir, T)
    job = compile_vx(ir, T, levels=6)
    assert job.nbar == base.nbar + 6 and job.barriers[6:] == base.barriers
    tau, _, _ = _tau_schedule(ir.compartments[0], 2, T)
    widths = np.diff([0.] + [tau(t) for t in job.barriers])
    np.testing.assert_allclose(widths[:7] / job.h0, [1/64, 1/64, 1/32, 1/16, 1/8, 1/4, 1/2])
    entries = board_vx.table_entries(job)
    words = {(op, a): d for op, a, d in entries}
    ids = [a for op, a, d in entries if op == 3]
    assert len(ids) <= 32 < sum(map(len, [job.leave, *job.extra_leave]))
    halves = []
    for w, (nh, div) in job.kinds.items():
        word = words[host.VX_WK, w]
        assert (word & 7) == nh + 4 * div
        halves += [(word >> (3 + 3 * i)) & 7 for i in range(nh)]
    np.testing.assert_allclose([job.h0 / (1 << b) for b in halves], np.repeat(widths, 2))
    for b in set(halves):
        for i in (0, 2):
            for degree in (2, 3, 4):
                table = words[1, b * 256 + 16 * i + degree]
                prob = -math.expm1(-job.k[i] * job.h0 / (2 << b)) * degree
                assert (words[3, table] & ((1 << 33) - 1)) == round(prob * D.ONE)
    assert all(base.barrier_word(w) < 8 for w in base.kinds)


def test_voxel_refinement_limits_and_image_guard(monkeypatch, tmp_path):
    from ssafpga import supervise as S
    from ssafpga.lane_vx import Refused, compile_vx
    from w6_growth_check import cases
    make, T, _, _ = cases()["lin2d"]
    p = E.Problem(Model(None, config.ROOT / "lin2d.net", make(True)), T)
    board = E.BoardVx()
    base = board.job(p)
    assert board.accepts_image(0x55A10410)
    S._configure_splits(p, S.Preferences(board_vx_levels="auto"), [board])
    assert board.levels == 6 and board.job(p).nbar == base.nbar + 6
    assert not board.accepts_image(0x55A10410) and board.accepts_image(0x55A20410)
    monkeypatch.setattr(board, "probe", lambda p: False)
    monkeypatch.setattr(board, "image", tmp_path)
    monkeypatch.setattr(board, "refined_image", tmp_path / "banked")
    for path in (board.image, board.refined_image):
        path.mkdir(exist_ok=True)
        (path / "ssa_zc706.bit").touch()
        (path / "ssa_zc706_ps7_init.tcl").touch()
    assert "55A20410" in board.eligible(p)
    (board.refined_image / "image_id.txt").write_text("55A20410\n")
    assert board.local_image() == board.refined_image
    board.configure(.05, 0)
    assert board.local_image() == board.image
    board.configure(.05, 8)
    assert "0 to 7" in board.capable(p)
    with pytest.raises(Refused, match="sampler tables"):
        compile_vx(_vx_ir(("constant", 0.), shape=(8, 8), hop=(8., 7., 6.)), T, levels=6)
    with pytest.raises(Refused, match="windows"):
        compile_vx(p.ir, T, k_dt=.001)


def test_lane_vx_division_kinds_and_masks():
    """A dividing lattice: one division-only barrier per division, thin passes of the species not kept."""
    from ssafpga.lane_vx import compile_vx
    j = compile_vx(_vx_ir(("exponential", 8.0), div=(2.0, 1.0, [2])), 0.2)
    assert len(j.divisions) == 2 and j.div_masks == [[0, 1]]
    divk = [k for k in j.kinds.values() if k[1]]
    assert len(divk) == 2 and all(nh == 0 for nh, _ in divk)
    assert sum(1 for nh, _ in j.kinds.values() if nh) == len(j.barriers) + 1 == j.nbar - 2
    assert compile_vx(_vx_ir(("linear", 16.0), div=(2.0, 1.0, []), shape=(8, 8), hop=(8.0, 0.0, 4.0)),
                      3 / 32, div_pass=2).div_masks == [[0, 1], [2]]


def test_lane_vx_refusals():
    from ssafpga.lane_vx import compile_vx
    from ssafpga.lane_w5 import Refused
    with pytest.raises(Refused):                                   # nothing hops
        compile_vx(_vx_ir(("constant", 0.0), hop=(0.0, 0.0, 0.0)), 1.0)
    with pytest.raises(Refused):                                   # more voxels than slots
        compile_vx(_vx_ir(("constant", 0.0), shape=(9, 9)), 1.0)


def test_thin_pass_spec():
    """diffuse.thin: Bin(n, 1/2) leavers per voxel and divided species, the rest untouched; its draws come
    from the job memory by v H + r; mean and variance of the kept half."""
    import random
    from ssa_model import diffuse as D
    t = D.thin_table()
    rnd = random.Random(3)
    x = [[400, 7, 90000] for _ in range(2000)]
    jobs = [D.Rng(rnd.getrandbits(64) | 1, rnd.getrandbits(64)) for _ in range(2000 * 2)]
    D.thin(x, jobs, [0, 2], t)
    a = np.array([v[0] for v in x]); c = np.array([v[2] for v in x])
    assert all(v[1] == 7 for v in x)
    assert abs(a.mean() - 200) < 4 * math.sqrt(100 / 2000) and abs(a.var() / 100 - 1) < 0.15
    assert abs(c.mean() - 45000) < 4 * math.sqrt(22500 / 2000) and abs(c.var() / 22500 - 1) < 0.15
    assert all(g.draws == 1 for g in jobs[1::2])                   # n = 90000: one normal draw


def test_board_vx_completion_requires_every_lane_and_slot(monkeypatch):
    monkeypatch.syspath_prepend(str(config.ROOT / "stage3"))
    from net_vx_check import complete
    lanes = {l: [3, 0, 100, 0, 50, 0] for l in range(4)}
    counts = {l: [3] * 64 for l in lanes}
    assert complete(lanes, counts, 4, 3)
    lanes[2][1] = 1
    assert not complete(lanes, counts, 4, 3)
    lanes[2][1] = 0
    counts[3][63] = 2
    assert not complete(lanes, counts, 4, 3)
    del counts[3]
    assert not complete(lanes, counts, 4, 3)


def test_board_vx_ensemble_program_and_streams():
    """Voxel ensembles on the board (ssafpga/board_vx.py, ssajob.c op 11): the set-up splits into mailbox-sized
    jobs, the ensemble job carries the slots' counts, every lane has its own job streams, and the reference
    carries the jobs' RNGs from one trajectory to the next (two trajectories in one call = one, then the
    next from where the first left the jobs)."""
    import host
    from ssafpga import board_vx as B, net
    from ssafpga.lane_vx import compile_vx
    from ssa_model.lane_a import LaneConfig
    cfg = LaneConfig(count_bits=17)
    j = compile_vx(_vx_ir(("constant", 0.0)), 0.25, cfg=cfg)
    g = host.Geometry(16, 16)
    words = net.encode(B.setup_program(j, g, cfg, 4, 15).ops)
    pcs = B.pieces(net.encode, B.setup_program(j, g, cfg, 4, 15).ops, 4096)
    assert sum(map(len, pcs)) == len(words) and max(map(len, pcs)) <= 4096
    e = net.encode(B.ensemble_program(j, g, 4, 2, 9, [0, 2, 4, 6], 2).ops)
    i = e.index(11)
    while e[i + 1] != 15 or e[i + 3] != 2:          # the op 11 header: mask 15, mode 2
        i = e.index(11, i + 1)
    assert e[i + 5] == len(j.nbr) and e[i + 6] == j.nbar and e[i + 7] == 2 and e[i + 10:i + 14] == [0, 2, 4, 6]
    assert len(e) == i + 27 + 64 * g.nxw + 9 or e[i + 26] == g.nxw
    J = B.njobs(j)
    assert len({s for f in (0, 2, 4, 6) for s in B.job_states(9, f, J)}) == 4 * J
    two = B.reference(j, cfg, 2, 9, 0)
    one = B.reference(j, cfg, 1, 9, 0)
    assert two[0] == one[0] and two[1] != two[0]
    assert sum(r.x[0] for rs in two[1][:len(j.nbr)] for r in rs if r.kind == 0) > 0


def test_board_vx_engine_routes_lattices():
    """The supervisor's board route for lattices (engines.BoardVx): mass-action lattices with growth and
    division are capable; observables, rational laws and the Design A board are not."""
    from ssafpga.lane_vx import compile_vx  # noqa: F401  (paths)
    ir = _vx_ir(("exponential", 0.7))
    m = Model(None, config.ROOT / "vx.net", ir)
    p = E.Problem(m, 1.0)
    assert E.BoardVx().capable(p) is None and E.Board().capable(p) is not None
    assert E.BoardVx(False).eligible(p) == "board not allowed for this job"
    ir.observables.append(I.Observable("A0", [["n", 0]]))
    assert "observables" in E.BoardVx().capable(E.Problem(Model(None, config.ROOT / "vx2.net", ir), 1.0))
