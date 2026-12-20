#!/usr/bin/env python3
"""Voxel-slot lanes on the ZC706, checked bit for bit (docs/voxel_lane.md §4).

The bus program of stage2/sim_vtop.py (each lane: timeline model, diffusion unit, slots; record DMA; run;
drain; barrier status and every diffusion job's RNG state) is run by the ARM runner (stage3/arm/ssarun.c)
as stage3/run_board.py runs its programs, and checked with sim_vtop.check against
stage1/ssa_model/voxel.py: every GRID and FINAL record, every job's RNG state, the barrier count.

Usage:
    python stage3/run_vboard.py [CASE ...] [--image stage3/build/img_vx4x16x16] [--lanes 4] [--vxmask 0xF]
        [--program] [--size 16 16] [--json FILE]          (default cases: corner bind1e3 bind1e5 line7)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT / "stage2")]
import host  # noqa: E402
import run_board as RB  # noqa: E402
import sim_vtop  # noqa: E402
from sim_voxel import CASES, IR_CASES, prepare  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", nargs="*", default=["corner", "bind1e3", "bind1e5", "line7"], choices=list(CASES) + list(IR_CASES))
    ap.add_argument("--image", type=Path, default=HERE / "build" / "img_vx4x16x16")
    ap.add_argument("--lanes", type=int, default=4, help="lanes in the image")
    ap.add_argument("--vxmask", type=lambda v: int(v, 0), default=0xF, help="the image's voxel lanes")
    ap.add_argument("--size", type=int, nargs=2, default=(16, 16), metavar=("M", "N"))
    ap.add_argument("--program", action="store_true", help="load the bitstream first")
    ap.add_argument("--pl-reset", action="store_true", help="pulse FCLK_RESET0 before the run")
    ap.add_argument("--timeout", type=float, default=1800.0)
    ap.add_argument("--json", type=Path, default=None)
    a = ap.parse_args()
    need = (1 << len(a.case)) - 1
    if len(a.case) > a.lanes or a.vxmask & need != need:
        raise SystemExit("each case needs a voxel lane: lanes 0 .. len(cases) - 1 must be in --vxmask")
    g = host.Geometry(*a.size)
    cases = [prepare(n) for n in a.case]
    if any("job" in c and c["job"].extra_leave for c in cases):
        raise SystemExit("use net_vx_check.py for refined jobs so the live image revision can be verified")
    p, nload = sim_vtop.build_program(cases, g)
    if a.program:
        RB.program_fpga(a.image / "ssa_zc706.bit")
    ctl, words, wall, _ = RB.run_arm(a.image / "ssa_zc706_ps7_init.tcl", RB.encode(p), a.timeout, a.pl_reset)
    lines = RB.decode_all(words, g.rec_words)
    (RB.WORK / "vboard_reads.txt").write_text("\n".join(lines) + "\n")
    if ctl["status"] != RB.ST_DONE:
        print(f"the ARM runner did not finish: status {ctl['status']:#x}")
        return 1
    bad = sim_vtop.check(a.case, cases, g, a.lanes, a.vxmask, lines)
    cyc = sim_vtop.LAST["run_cycles"]
    run_s = cyc / RB.PL_HZ
    print(f"{'PASS' if not bad else 'FAIL'}: {len(cases)} voxel lanes on the board; {nload} load operations; "
          f"run {cyc} PL cycles = {run_s * 1e3:.3f} ms (RUN set .. every lane done and drained); PC wait {wall:.1f} s")
    if a.json:
        a.json.write_text(json.dumps(dict(cases=a.case, image=a.image.name, lanes=a.lanes, vxmask=a.vxmask, size=a.size,
                                          run_cycles=cyc, run_s=run_s, pass_=not bad, ctrl=ctl), indent=1, default=str))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
