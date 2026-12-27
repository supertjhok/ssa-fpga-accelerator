"""XSIM check of the voxel-slot lane (stage2/rtl/voxel_lane.sv: lane_a + the diffusion unit + barriers)
against stage1/ssa_model/voxel.py, bit for bit: every GRID and FINAL record of every slot (kind, index,
time, counts, statistics, absorbed flag) and every diffusion job's RNG state at the end.

    python stage2/sim_voxel.py [--case NAME] [--full] [--S 4] [--C 24]
"""
from __future__ import annotations

import argparse
import math
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "stage1"), str(ROOT / "stage2"), str(ROOT / "stage0"), str(ROOT)]
import bngnet  # noqa: E402
from gen_model import package  # noqa: E402
from sim import glbl, netlist_adapter, run, tool  # noqa: E402
from sim_diffuse import config_cmds  # noqa: E402
from ssa_model import diffuse as D  # noqa: E402
from ssa_model import voxel as VX  # noqa: E402
from ssa_model.lane_a import FINAL, NEVER, CompiledModel, LaneConfig  # noqa: E402

RTL = [ROOT / "stage2" / "rtl" / f for f in ("ssa_common.sv", "rate_table.sv", "lane_a.sv", "diffuse_unit.sv", "voxel_lane.sv")]
TB = ROOT / "stage2" / "tb" / "tb_voxel.sv"
MMAX, NMAX, K = 4, 4, 64


def rx(r, p, c, n):
    return bngnet.Reaction(reactants=r, products=p, c=c, k_bng=c, rate_expr=repr(c), name=n)


# name: shape, per-voxel x0 maker, (c_on, c_off) per voxel, hop rates, log2 h, steps, grid (dg in steps, n) or None
CASES = {
    "corner":  ((4, 4, 4), lambda v, r: [1000 if v == 0 else 5, 300 + v, 40], (0.064, 1.0), (16.0, 16.0, 8.0), -8, 16, None),
    "bind1e3": ((4, 4, 4), lambda v, r: [16, 16, 0], (0.064, 1.0), (16.0, 16.0, 8.0), -8, 24, (4, 6)),
    "bind1e5": ((4, 4, 4), lambda v, r: [1562, 1562, 300], (6.4e-4, 1.0), (16.0, 16.0, 8.0), -8, 8, None),
    "line7":   ((7,), lambda v, r: [r.randrange(0, 900), 30, 5], (0.01, 0.5), (1.0, 0.0, 0.5), -5, 12, (3, 4)),
    # the sizing harness (study/voxel_lane_check.py: 10^3 and 10^5 copies of A and B, k dt ~ 0.06, T = 1)
    "full1e3": ((4, 4, 4), lambda v, r: [16, 16, 0], (0.064, 1.0), (16.0, 16.0, 8.0), -8, 256, None),
    "full1e5": ((4, 4, 4), lambda v, r: [1562, 1562, 0], (6.4e-4, 1.0), (16.0, 16.0, 8.0), -8, 256, None),
}
QUICK = ("corner", "bind1e3", "bind1e5", "line7")


def _bind_ir(n0: int, con: float, shape, hop, law, init="uniform", div=None):
    """A + B <-> C (whole-compartment on-rate con, per volume) on a lattice of a compartment of volume 1;
    div = (at, reset, keep species) divides it."""
    sys.path.insert(0, str(ROOT / "compiler"))
    import ir as I
    import lattice
    rx_ = [I.Reaction("on", {0: -1, 1: -1, 2: 1}, I.MassAction(con, {0: 1, 1: 1}, {"V:cell": -1.0}), "cell"),
           I.Reaction("off", {0: 1, 1: 1, 2: -1}, I.MassAction(1.0, {2: 1}), "cell")]
    m = I.ModelIR("bind", ["A", "B", "C"], [n0, n0, 0], rx_, ["cell"] * 3, [I.Compartment("cell", 1.0, law, I.Division(div[0], div[1], keep=list(div[2])) if div else None)], {}, [], [])
    return lattice.on_lattice(m, shape, dict(zip("ABC", hop)), init=init)


def _law(kind, rate):
    sys.path.insert(0, str(ROOT / "compiler"))
    import ir as I
    return I.VolumeLaw(kind, rate)


# Growing compartments (R2), compiled from the model IR by ssafpga/lane_vx.py: barriers at equal steps of
# tau = integral of (V / V0)^(-2/D), reactions in volume windows.
# name: IR maker, T, k dt, output grid, optional species per thin pass and startup levels
IR_CASES = {
    # 4^3, 10^3 copies, V x 1.65 in T = 1/16 (exponential, rate 8): alias path
    "grow1e3": (lambda: _bind_ir(1024, 1e-3, (4, 4, 4), (16.0, 16.0, 8.0), _law("exponential", 8.0)), 1 / 16, 0.05,
                tuple(i / 64 for i in range(1, 5))),
    # 4^3, 10^5 copies, V x 1.4 in T = 1/32: normal path
    "grow1e5": (lambda: _bind_ir(100000, 1e-5, (4, 4, 4), (16.0, 16.0, 8.0), _law("exponential", 10.0)), 1 / 32, 0.05, None),
    # 8 x 8 (D = 2), linear growth V x 3 in T = 1/8, B does not hop, crowded first voxel
    "growlin": (lambda: _bind_ir(6400, 4e-3, (8, 8), (8.0, 0.0, 4.0), _law("linear", 16.0), init="first"), 1 / 8, 0.05,
                tuple(i / 32 for i in range(1, 5))),
    # 4^3, 10^3 copies, exponential growth (rate 8), division at V = 2 (t = ln 2 / 8 = 0.0866) and again at
    # 0.1733; T = 0.2: two thin passes per voxel (A, B divide; C is kept: replicated)
    "divide": (lambda: _bind_ir(1024, 1e-3, (4, 4, 4), (16.0, 16.0, 8.0), _law("exponential", 8.0), div=(2.0, 1.0, [2])),
               0.2, 0.05, tuple(i / 16 for i in range(1, 4))),
    # 8 x 8, linear growth: one division (V 1 -> 2 at t = 1/16), every species divides, in two thin passes
    # ({A, B}, {C}: passes of 2 here, to exercise them)
    "dividelin": (lambda: _bind_ir(6400, 4e-3, (8, 8), (8.0, 0.0, 4.0), _law("linear", 16.0), init="first", div=(2.0, 1.0, [])),
                  3 / 32, 0.05, tuple(i / 32 for i in range(1, 3)), 2),
}


IR_CASES["refine"] = (*IR_CASES["dividelin"], 6)
# Four growth cycles in one base step. The first division falls inside the refined prefix.
IR_CASES["refine_short"] = (
    lambda: _bind_ir(128, 4e-3, (8, 8), (8., 0., 4.), _law("linear", 256.), init="first", div=(2., 1., [])),
    1 / 64, .1, None, 2, 3)


def _jobs(rnd, dr, hs: list, H: int, Hmax: int, dseeds) -> tuple[list, list]:
    """The unit's RNG memory (job j): v H + r is the diffusion job (v, hs[r]) (the same Rng object as dr), any
    further jobs (a thin pass of more species than hop: Hmax > H) get seeds of their own. Returns the Rngs and
    the seeds (s0, s1)."""
    jobs, seeds = [], []
    for j in range(K * max(H, Hmax)):
        if j < K * H:
            v, r = divmod(j, H)
            jobs.append(dr[v][hs[r]])
            seeds.append(dseeds[v][hs[r]])
        else:
            sd = (rnd.getrandbits(64), rnd.getrandbits(64))
            jobs.append(D.Rng(*sd))
            seeds.append(sd)
    return jobs, seeds


def prepare_ir(name: str) -> dict:
    """An IR case (IR_CASES): as prepare()."""
    from ssafpga.lane_vx import compile_vx
    mk, T, kdt, times, *dp = IR_CASES[name]
    cfg = LaneConfig(count_bits=17)
    j = compile_vx(mk(), T, times, k_dt=kdt, cfg=cfg, div_pass=dp[0] if dp else 4,
                   levels=dp[1] if len(dp) > 1 else 0)
    rnd = random.Random(sum(map(ord, name)))
    V = len(j.nbr)
    ns = len(j.species)
    x0 = [list(x) for x in j.x0] + [[0] * ns for _ in range(K - V)]
    nbr_k = j.nbr + [[] for _ in range(K - V)]
    streams = [(rnd.getrandbits(64), rnd.getrandbits(64)) for _ in range(K)]
    dseeds = [[(rnd.getrandbits(64), rnd.getrandbits(64)) for i in range(NMAX)] for v in range(K)]
    t0 = time.time()
    dr = [[D.Rng(*dseeds[v][i]) for i in range(ns)] for v in range(K)]
    hs = [i for i in range(ns) if j.hop[i]]
    jobs, jseeds = _jobs(rnd, dr, hs, len(hs), max([0] + [len(sp) for sp in j.div_masks]), dseeds)
    recs = VX.simulate(j.cm, cfg, j.tl, T, x0, streams, j.nbar, nbr_k, j.hop, j.leave, j.split, dr,
                       kinds=j.kinds, div_masks=j.div_masks, jobs=jobs, thin_t=j.thin,
                       banks=j.banks, extra_leave=j.extra_leave)
    t_py = time.time() - t0
    hop = [float(k) for k in j.k]
    return dict(m=j.cm, cfg=cfg, T=T, tl=j.tl, nbar=j.nbar, shape=j.shape, V=V, hop=hop, hs=hs, H=len(hs),
                h_int=j.tl.D[1], G0=j.tl.G0, DG=j.tl.DG, GN=j.tl.GN, grid=None, x0=x0, streams=streams, dseeds=dseeds,
                recs=recs, dr=dr, t_py=t_py, leave=j.leave, split=j.split, nbr=nbr_k, job=j, jobs=jobs,
                jseeds=jseeds, kinds=j.kinds, div_masks=j.div_masks, thin=j.thin)


def prepare(name: str) -> dict:
    """A case: the model, timeline, lattice, initial state, RNG seeds and the reference's records."""
    if name in IR_CASES:
        return prepare_ir(name)
    shape, mk, (con, coff), hop, lh, steps, grid = CASES[name]
    rnd = random.Random(sum(map(ord, name)))
    net = bngnet.Network(name=name, species=["A", "B", "C"], x0=[0, 0, 0],
                         reactions=[rx({0: 1, 1: 1}, {2: 1}, con, "on"), rx({2: 1}, {0: 1, 1: 1}, coff, "off")],
                         params={})
    m = CompiledModel.from_network(net, LaneConfig.Mc)
    cfg = LaneConfig(count_bits=17)
    h = 2.0 ** lh
    T = steps * h
    Ft = 62 - max(1, math.ceil(math.log2(T + 1)))
    h_int = int(h * (1 << Ft))
    assert h_int * steps == int(round(T * (1 << Ft)))
    G0, DG, GN = (h_int // 2, grid[0] * h_int, grid[1]) if grid else (NEVER, 0, 0)
    tl = VX.timeline(m, h_int, G0, DG, GN)
    nbar = steps + 1
    nbr = D.neighbours(shape)
    V = len(nbr)
    q = [1 - math.exp(-k * h / 2) if k else 0.0 for k in hop]
    leave, split = D.leave_tables(q, [len(b) for b in nbr]), D.split_tables()
    x0 = [mk(v, rnd) for v in range(V)] + [[0, 0, 0] for _ in range(K - V)]
    nbr_k = nbr + [[] for _ in range(K - V)]                 # slots beyond the lattice: no neighbours
    streams = [(rnd.getrandbits(64), rnd.getrandbits(64)) for _ in range(K)]
    dseeds = [[(rnd.getrandbits(64), rnd.getrandbits(64)) for i in range(NMAX)] for v in range(K)]
    # the reference
    t0 = time.time()
    dr = [[D.Rng(*dseeds[v][i]) for i in range(3)] for v in range(K)]
    recs = VX.simulate(m, cfg, tl, T, x0, streams, nbar, nbr_k, [k > 0 for k in hop], leave, split, dr)
    t_py = time.time() - t0
    hs = [i for i in range(3) if hop[i]]                      # diffusion jobs j = v H + rank
    jobs, jseeds = _jobs(rnd, dr, hs, len(hs), 0, dseeds)
    return dict(jobs=jobs, jseeds=jseeds, kinds={}, div_masks=[], thin=None, m=m, cfg=cfg, T=T, tl=tl, nbar=nbar, shape=shape, V=V, hop=hop, hs=hs, H=len(hs), h_int=h_int,
                G0=G0, DG=DG, GN=GN, grid=grid, x0=x0, streams=streams, dseeds=dseeds, recs=recs, dr=dr,
                t_py=t_py, leave=leave, split=split, nbr=nbr_k)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default=None)
    ap.add_argument("--S", type=int, default=4)
    ap.add_argument("--C", type=int, default=24)
    ap.add_argument("--full", action="store_true", help="also the two T = 1 harness cases")
    ap.add_argument("--netlist", action="store_true",
                    help="gate-level: the build directory's voxel_lane_funcsim.v (synth_voxel.tcl funcsim) instead of the RTL")
    ap.add_argument("--size", type=int, nargs=2, default=(MMAX, NMAX), metavar=("M", "N"),
                    help="the configurable lane's reactions and species (default 4 4)")
    a = ap.parse_args()
    mmax, nmax = a.size
    fails = 0
    for name, (shape, mk, (con, coff), hop, lh, steps, grid) in CASES.items():
        if (a.case and name != a.case) or (not a.case and not a.full and name not in QUICK):
            continue
        build = ROOT / "stage2" / "build" / "voxel" / f"{name}_{a.size[0]}x{a.size[1]}"
        build.mkdir(parents=True, exist_ok=True)
        c = prepare(name)
        m, cfg, T, tl, nbar, shape, V, hop, hs, H = (c[k] for k in ("m", "cfg", "T", "tl", "nbar", "shape", "V", "hop", "hs", "H"))
        h_int, G0, DG, GN, grid, x0, streams, dseeds, recs, dr, t_py = (
            c[k] for k in ("h_int", "G0", "DG", "GN", "grid", "x0", "streams", "dseeds", "recs", "dr", "t_py"))
        leave, split = c["leave"], c["split"]
        # the commands
        (build / "lane_model_pkg.sv").write_text(package(m, cfg, T, K, mmax, nmax))
        cmd = config_cmds(shape, leave, split)
        cmd += [f"0 {v:x} 0" for v in range(V, K)]               # slots beyond the lattice: no neighbours
        for v in range(K):
            for r, i in enumerate(hs):
                s0, s1 = dseeds[v][i]
                cmd.append(f"6 {v * H + r:x} {(s1 << 64) | s0:x}")
        cmd.append(f"7 0 {sum(1 << i for i in range(3) if hop[i]):x}")
        cmd.append(f"9 0 {(0 << 65) | (1 << 64) | 0:x}")          # window 0: length 0, pause
        cmd.append(f"9 1 {(1 << 65) | (1 << 64) | h_int:x}")      # window 1: length h, pause, wrap
        cmd.append(f"11 0 {nbar:x}")
        cmd.append("11 1 1")
        if grid:
            cmd += [f"11 2 {G0:x}", f"11 3 {DG:x}", f"11 4 {GN:x}"]
        for v in range(K):
            xs = sum(x0[v][i] << (17 * i) for i in range(3))
            s0, s1 = streams[v]
            cmd.append(f"10 {v:x} {(((s1 << 64) | s0) << (nmax * 17)) | xs:x}")
        cmd.append("12 0 0")
        (build / "case.cmd").write_text("\n".join(cmd) + "\n")
        (build / "top.sv").write_text(f'module top; tb_voxel #(.S({a.S}), .C({a.C}), .CMD("case.cmd"), .OUT("case.out")) tb(); endmodule\n')
        if a.netlist:
            adapter, gl = netlist_adapter(build, "voxel_lane", ROOT / "stage2" / "rtl" / "voxel_lane.sv")
            run([tool("xvlog"), str(gl), str(glbl())], build)
            run([tool("xvlog"), "-sv", "-d", "NETLIST", str(build / "lane_model_pkg.sv"), str(adapter), str(TB), str(build / "top.sv")], build)
            run([tool("xelab"), "-debug", "off", "-O3", "-L", "unisims_ver", "top", "glbl", "-s", "tb"], build)
        else:
            run([tool("xvlog"), "-sv", str(build / "lane_model_pkg.sv"), str(ROOT / "stage2" / "rtl" / "diffuse_pkg.sv"), *map(str, RTL),
                 str(TB), str(build / "top.sv")], build)
            run([tool("xelab"), "-debug", "off", "-O3", "top", "-s", "tb"], build)
        t0 = time.time()
        (build / "case.out").unlink(missing_ok=True)          # a failed run (e.g. a licence limit) leaves none
        run([tool("xsim"), "tb", "--runall"], build)
        t_sim = time.time() - t0
        # compare
        lines = (build / "case.out").read_text().split("\n")
        hw = [[] for _ in range(K)]
        for l in lines:
            if l.startswith("rec "):
                f = l.split()
                slot, kind, k, t = int(f[1]), int(f[2]), int(f[3]), int(f[4])
                xv, sv = int(f[5], 16), int(f[6], 16)
                x = tuple((xv >> (17 * i)) & 0x1FFFF for i in range(3))
                st = (sv & (2**40 - 1), (sv >> 40) & (2**32 - 1), (sv >> 72) & (2**32 - 1), (sv >> 104) & 0xFFFF,
                      (sv >> 120) & 0xFFFF, (sv >> 136) & (2**32 - 1))
                hw[slot].append((kind, k, t, x, st, bool(int(f[7]))))
        sw = [[(r.kind, r.k, r.t, tuple(r.x), tuple(r.stats), bool(r.absorbed)) for r in rs] for rs in recs]
        ok_rec = hw == sw
        hr = {int(l.split()[1]): int(l.split()[2], 16) for l in lines if l.startswith("r ") and "x" not in l.split()[2]}
        ok_r = all(hr[v * H + r] == ((dr[v][i].s1 << 64) | dr[v][i].s0) for v in range(K) for r, i in enumerate(hs))
        vx = [l for l in lines if l.startswith("vx ")][0].split()
        bar, dcyc, draws, cyc = map(int, vx[1:])
        ev = sum(rs[-1].stats[0] for rs in recs)
        ok = ok_rec and ok_r and bar == nbar
        fails += not ok
        if not ok_rec:
            bad = next(v for v in range(K) if hw[v] != sw[v])
            print(f"  first mismatching slot {bad}:\n    rtl {hw[bad][:3]}\n    ref {sw[bad][:3]}")
        print(f"{name:8s} V={V:2d} S={a.S}: {'bit-exact' if ok else 'MISMATCH'} (records {ok_rec}, rng {ok_r}, "
              f"barriers {bar}/{nbar}); events {ev}, draws {draws}, cycles {cyc} (diffusion {dcyc}), "
              f"{sum(len(r) for r in recs)} records; python {t_py:.1f} s, xsim {t_sim:.0f} s", flush=True)
    return 1 if fails else 0


if __name__ == "__main__":
    raise SystemExit(main())
