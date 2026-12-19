#!/usr/bin/env python3
"""Voxel ensembles in XSIM, before the board (ssafpga/board_vx.py; stage3/arm/ssajob.c op 11).

The ARM's op 11 written out as plain bus operations, which tb_top replays through ssa_top: the model set-up
(board_vx.setup_program), every lane's job streams, then per trajectory: stop, the slots' loads (at the first
trajectory lane by lane with seeded streams; after it the counts to every lane at once, LOAD_SLOT keeping
each slot's RNG), run, drain the record DMA, and each lane's barrier status. Checked against
board_vx.reference (voxel.py, the slots' and jobs' streams carried on from one trajectory to the next):
every GRID and FINAL record of every slot of every trajectory, and the barrier counts.

    python stage2/sim_vens.py [CASE ...] [--ntraj 2] [--size 4 4]      (cases of stage3/net_vx_check.py)
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT), str(ROOT / "stage1"), str(HERE), str(ROOT / "stage0"), str(ROOT / "compiler"),
                str(ROOT / "stage3")]
import host  # noqa: E402
from gen_model import package  # noqa: E402
from sim import run, tool  # noqa: E402
from sim_top import RTL, TB, cfg_pkg  # noqa: E402

from ssafpga import board_vx as B  # noqa: E402
from net_vx_check import case, decode  # noqa: E402


def program(job, g, cfg, L: int, ntraj: int, seed: int, firsts: list[int]) -> host.Program:
    used = (1 << L) - 1
    p = B.setup_program(job, g, cfg, L, used)
    e = B.ensemble_program(job, g, L, ntraj, seed, firsts, 0)
    ops = [op for op in e.ops if not op.startswith("X ")]
    i = next(k for k, op in enumerate(e.ops) if op.startswith("X "))
    p.ops += ops[:i]                                    # the jobs' streams, the DMA set-up
    xs = B.x0_slots(job)
    for n in range(ntraj):
        p.w(host.A_RUN, 0)
        p.poll(host.A_IDLE, used, used)
        if n == 0:
            for l in range(L):
                p.w(host.A_SEL, 1 << l)
                for k, (s0, s1) in enumerate(B.slot_states(seed, firsts[l])):
                    for q, wd in enumerate(host.words(host.pack(xs[k] + [0] * (g.N - len(xs[k])), g.CB), g.nxw)):
                        p.w(host.A_STG_X + q, wd)
                    for q, wd in enumerate(host.words(s0 | (s1 << 64), 4)):
                        p.w(host.A_STG_RNG + q, wd)
                    p.cmd(host.OP_LOAD_SLOT, k)
        else:
            p.w(host.A_SEL, used)
            last = None
            for k in range(B.K):
                wds = host.words(host.pack(xs[k] + [0] * (g.N - len(xs[k])), g.CB), g.nxw)
                for q, wd in enumerate(wds):
                    if last is None or last[q] != wd:
                        p.w(host.A_STG_X + q, wd)
                last = wds
                p.w(host.A_CMD, (host.OP_LOAD_SLOT << 28) | 0x100 | k)
        p.w(host.A_RUN, used)
        p.dma_drain(used, g.rec_words)
        p.w(host.A_RUN, 0)
        p.poll(host.A_IDLE, used, used)
        for l in range(L):
            p.w(host.A_RDSEL, l << 8)
            p.r(host.A_VX_ST)
    p.w(host.A_DMA_CTL, 0)
    return p


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", nargs="*", default=["growlin", "divide"])
    ap.add_argument("--ntraj", type=int, default=2)
    ap.add_argument("--size", type=int, nargs=2, default=(4, 4), metavar=("M", "N"))
    ap.add_argument("--seed", type=int, default=0x5EED0002)
    a = ap.parse_args()
    g = host.Geometry(*a.size)
    bad = 0
    for name in a.case:
        job, cfg = case(name)
        L = 2
        firsts = [l * a.ntraj for l in range(L)]
        build = HERE / "build" / "vens" / f"{name}_{g.M}x{g.N}"
        build.mkdir(parents=True, exist_ok=True)
        p = program(job, g, cfg, L, a.ntraj, a.seed, firsts)
        (build / "lane_model_pkg.sv").write_text(package(job.cm, cfg, job.barriers[-1], g.K, g.M, g.N))
        (build / "tb_top_cfg.sv").write_text(cfg_pkg(L, 2, (1 << L) - 1))
        (build / "top_prog.txt").write_text(p.text())
        t0 = time.time()
        run([tool("xvlog"), "-sv", str(build / "lane_model_pkg.sv"), str(build / "tb_top_cfg.sv"), *map(str, RTL), str(TB)], build)
        run([tool("xelab"), "-debug", "off", "-O3", "tb_top", "-s", "tb_top_sim"], build)
        out = run([tool("xsim"), "tb_top_sim", "--runall"], build)
        if "RESULT" not in out:
            sys.stdout.write(out[-3000:])
            raise SystemExit("simulation did not finish")
        lines = (build / "top_reads.txt").read_text().split("\n")
        reads = [int(x.split()[1], 16) for x in lines if x and not x.startswith(("M ", "REC "))]
        ns = len(job.species)
        hw = [[[] for _ in range(B.K)] for _ in range(L)]
        for x in lines:
            if x.startswith("REC "):
                w = [int(v, 16) for v in x.split()[2:]]
                slot, rec = decode(w, g, ns)
                hw[(w[0] >> 12) & 15][slot].append(rec)
        ok = True
        for l in range(L):
            ref = B.reference(job, cfg, a.ntraj, a.seed, firsts[l])
            for k in range(B.K):
                want = [(r.kind, r.k, r.t, tuple(r.x), tuple(r.stats), bool(r.absorbed)) for tr in ref for r in tr[k]]
                if hw[l][k] != want:
                    ok = False
                    d = next((i for i, (u, v) in enumerate(zip(hw[l][k], want)) if u != v), min(len(hw[l][k]), len(want)))
                    print(f"{name}: lane {l} slot {k}: {len(hw[l][k])} records, want {len(want)}; first difference at {d}: "
                          f"{hw[l][k][d] if d < len(hw[l][k]) else None} vs {want[d] if d < len(want) else None}")
                    break
        vst = reads[-L * a.ntraj:]
        ok_bar = all((v & 0xFFFF) == job.nbar and not (v >> 16) & 1 for v in vst)
        bad += not (ok and ok_bar)
        print(f"{name}: {'PASS' if ok and ok_bar else 'FAIL'} ({L} lanes x {a.ntraj} trajectories, records {ok}, "
              f"barriers {ok_bar}); xsim {time.time() - t0:.0f} s", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
