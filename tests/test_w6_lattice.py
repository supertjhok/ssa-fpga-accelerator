"""W6 (docs/work_plan.md): lattices in the model IR (compiler/lattice.py) and the splitting engines on them."""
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
