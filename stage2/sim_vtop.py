#!/usr/bin/env python3
"""Voxel-slot lanes through ssa_top's register bus, bit for bit (docs/voxel_lane.md §4).

Each lane is a voxel-slot lane (ssa_top VXMASK) running one case of stage2/sim_voxel.py. host.py writes
the bus program the ARM will run: identity and geometry, each lane's timeline model (load_timeline), its
diffusion unit (load_voxel: neighbours, leave and split maps, alias tables, job RNG states; voxel mode,
hop mask, barriers), its slots (counts and RNG states), the record DMA, run, drain the ring until every
lane is done, stop, then each lane's barrier status and every diffusion job's RNG state. tb_top replays
it in XSIM. Checked against stage1/ssa_model/voxel.py: every GRID and FINAL record of every slot (from
the DMA ring), every job's RNG state, and the barrier count.

    python stage2/sim_vtop.py [CASE ...] [--size M N] [--bp 2]      (default: corner bind1e3 line7)
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / "stage1"), str(HERE), str(ROOT / "stage0")]
import host  # noqa: E402
from gen_model import package  # noqa: E402
from sim import run, tool  # noqa: E402
from sim_diffuse import config_cmds  # noqa: E402
from sim_top import RTL, TB, cfg_pkg  # noqa: E402
from sim_voxel import CASES, IR_CASES, K, prepare  # noqa: E402

RING = (0x1000_0000, 20)                          # record ring in the testbench's model memory: 1 MiB


def entries(c: dict) -> list[tuple[int, int, int]]:
    """The diffusion unit's table entries (VX_CFG target, address, value) for a case."""
    dsp = sorted({i for sp in c["div_masks"] for i in sp})
    e = [(int(op), int(a, 16), int(d, 16)) for op, a, d in
         (l.split() for l in config_cmds(c["shape"], c["leave"], c["split"], c["thin"], dsp))]
    e += [(host.VX_NB, v, 0) for v in range(c["V"], K)]              # slots beyond the lattice: no neighbours
    for j, (s0, s1) in enumerate(c["jseeds"]):                       # the RNG memory, every job
        e.append((host.VX_RL, j, (s1 << 64) | s0))
    for w in range(len(c["tl"].D)):                                  # barrier kinds (3: the half-step rule)
        nh, div = c["kinds"].get(w, (None, False))
        e.append((host.VX_WK, w, (int(div) << 2) | (3 if nh is None else nh)))
    return e


def build_program(cases: list[dict], g: host.Geometry) -> tuple[host.Program, int]:
    """The bus program: lane l runs cases[l]. Returns it and its count of load operations."""
    used = (1 << len(cases)) - 1
    p = host.Program()
    p.w(host.A_RUN, 0)                                       # whatever ran before (on the board) is stopped
    p.r(host.A_ID)
    p.r(host.A_GEOM)
    p.r(host.A_GEOM2)
    p.poll(host.A_IDLE, used, used)
    for l, c in enumerate(cases):
        host.load_timeline(p, g, c["m"], c["tl"], c["cfg"], c["T"], 1 << l)
        host.load_voxel(p, entries(c), sum(1 << i for i in c["hs"]), c["nbar"], 1 << l,
                        [sum(1 << i for i in sp) for sp in c["div_masks"]])
        host.load_slot_states(p, g, l, c["x0"], c["streams"])
    nload = len(p.ops)
    host.dma_setup(p, *RING)
    p.w(host.A_RUN, used)
    p.mark()
    p.dma_drain(used, g.rec_words)
    p.mark()
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, used, used)
    p.w(host.A_DMA_CTL, 0)
    for l, c in enumerate(cases):
        host.read_voxel(p, l, len(c["jobs"]))
    return p, nload


def check(names: list[str], cases: list[dict], g: host.Geometry, L: int, vxmask: int, lines: list[str]) -> int:
    """Check a run's output (tb_top's line format; L, vxmask: the top's lanes and voxel lanes)."""
    marks = [int(x.split()[1]) for x in lines if x.startswith("M ")]
    reads = [int(x.split()[1], 16) for x in lines if x and not x.startswith(("M ", "REC "))]
    recs = [[int(w, 16) for w in x.split()[2:]] for x in lines if x.startswith("REC ")]   # "REC lane words"
    bad = 0
    want = [host.ID_VALUE, (L << 24) | (g.M << 16) | (g.N << 8) | g.K, (vxmask << 16) | (g.MC << 8) | g.CB]
    if reads[:3] != want:
        print(f"identity: want {[hex(v) for v in want]}, got {[hex(v) for v in reads[:3]]}")
        bad += 1
    reads = reads[3:]
    hw = [[[] for _ in range(K)] for _ in range(len(cases))]
    for w in recs:
        lane, slot, absorbed, kind, k = (w[0] >> 12) & 15, w[0] & 0x3F, (w[0] >> 8) & 1, (w[0] >> 9) & 3, w[0] >> 16
        xv = sum(v << (32 * i) for i, v in enumerate(w[1:1 + g.nxw]))
        x = tuple((xv >> (g.CB * i)) & ((1 << g.CB) - 1) for i in range(3))
        t = w[1 + g.nxw] | (w[2 + g.nxw] << 32)
        sv = sum(v << (32 * i) for i, v in enumerate(w[3 + g.nxw:9 + g.nxw]))
        st = (sv & (2**40 - 1), (sv >> 40) & (2**32 - 1), (sv >> 72) & (2**32 - 1), (sv >> 104) & 0xFFFF,
              (sv >> 120) & 0xFFFF, (sv >> 136) & (2**32 - 1))
        hw[lane][slot].append((kind, k, t, x, st, bool(absorbed)))
    pos = 0
    for l, (name, c) in enumerate(zip(names, cases)):
        sw = [[(r.kind, r.k, r.t, tuple(r.x), tuple(r.stats), bool(r.absorbed)) for r in rs] for rs in c["recs"]]
        ok_rec = hw[l] == sw
        vst, dcyc, draws = reads[pos:pos + 3]
        pos += 3
        njobs = len(c["jobs"])
        st = [sum(reads[pos + 4 * j + i] << (32 * i) for i in range(4)) for j in range(njobs)]
        pos += 4 * njobs
        ok_r = all(st[j] == ((g_.s1 << 64) | g_.s0) for j, g_ in enumerate(c["jobs"]))
        bar, err = vst & 0xFFFF, (vst >> 16) & 1
        ok = ok_rec and ok_r and bar == c["nbar"] and not err
        bad += not ok
        if not ok_rec:
            s = next(v for v in range(K) if hw[l][v] != sw[v])
            print(f"  lane {l} first mismatching slot {s}:\n    rtl {hw[l][s][:3]}\n    ref {sw[s][:3]}")
        ev = sum(rs[-1].stats[0] for rs in c["recs"])
        print(f"lane {l} {name:8s} V={c['V']:2d}: {'bit-exact' if ok else 'MISMATCH'} (records {ok_rec}, rng {ok_r}, "
              f"barriers {bar}/{c['nbar']}, err {err}); {sum(map(len, sw))} records, events {ev}, draws {draws}, "
              f"diffusion cycles {dcyc}")
    LAST.update(run_cycles=marks[1] - marks[0] if len(marks) >= 2 else None, bad=bad)
    return bad


LAST: dict = {}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", nargs="*", default=["corner", "bind1e3", "line7"], choices=list(CASES) + list(IR_CASES))
    ap.add_argument("--size", type=int, nargs=2, default=(4, 4), metavar=("M", "N"))
    ap.add_argument("--bp", type=int, default=2)
    a = ap.parse_args()
    L = len(a.case)
    g = host.Geometry(*a.size)
    cases = [prepare(n) for n in a.case]
    vxmask = (1 << L) - 1
    build = HERE / "build" / "vtop" / f"{'_'.join(a.case)}_{g.M}x{g.N}"
    build.mkdir(parents=True, exist_ok=True)
    p, nload = build_program(cases, g)
    (build / "lane_model_pkg.sv").write_text(package(cases[0]["m"], cases[0]["cfg"], cases[0]["T"], g.K, g.M, g.N))
    (build / "tb_top_cfg.sv").write_text(cfg_pkg(L, a.bp, vxmask))
    (build / "top_prog.txt").write_text(p.text())
    t0 = time.time()
    defs = [x for d in os.environ.get("SSA_XVLOG_DEFS", "").split() for x in ("-d", d)]   # e.g. VXDBG
    run([tool("xvlog"), "-sv", *defs, str(build / "lane_model_pkg.sv"), str(build / "tb_top_cfg.sv"), *map(str, RTL), str(TB)], build)
    run([tool("xelab"), "-debug", "off", "-O3", "tb_top", "-s", "tb_top_sim"], build)
    out = run([tool("xsim"), "tb_top_sim", "--runall"], build)
    if "RESULT" not in out:
        sys.stdout.write(out[-3000:])
        raise SystemExit("simulation did not finish")
    t_sim = time.time() - t0
    bad = check(a.case, cases, g, L, vxmask, (build / "top_reads.txt").read_text().split("\n"))
    print(f"{'PASS' if not bad else 'FAIL'}: {L} voxel lanes through the bus; {nload} load operations; "
          f"run {LAST['run_cycles']} cycles; xsim {t_sim:.0f} s")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
