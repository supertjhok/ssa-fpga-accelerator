#!/usr/bin/env python3
"""Bit-exact check of the multi-lane top (rtl/ssa_top.sv) through its register bus.

Each lane gets its own model (any mix, all within the size M x N), RNG seed and stream range.
host.py writes the bus program: identity and geometry reads, models (broadcast to lanes that share
one), slot loads, a command sent to a running lane (must be refused, ERR set, results unchanged),
run, poll DONE, stop, poll IDLE, read every slot. tb_top replays it in XSIM; every lane's slots are
compared with the C copy (stage1/c/lane_a.exe) field by field.

Usage:
    python stage2/sim_top.py --size 16 16 MODEL:T[:SEED[:FIRST]] [MODEL:T ...] [--lanes L] [--bp 2]
Lane l defaults to seed 1, first stream 64 * l.
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import host  # noqa: E402
from gen_model import package  # noqa: E402
from sim import MINGW, run, tool  # noqa: E402
from ssa_model.lane_a import CompiledModel, LaneConfig, export_text  # noqa: E402

RTL = [HERE / "rtl" / f for f in ("ssa_regs.sv", "ssa_common.sv", "lane_a.sv", "lane_slice.sv", "ssa_top.sv")]
TB = HERE / "tb" / "tb_top.sv"


def c_reference(m: CompiledModel, cfg: LaneConfig, T: float, seed: int, first: int, n: int) -> list[str]:
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(export_text(m, cfg, T))
        path = f.name
    try:
        env = dict(os.environ, PATH=MINGW + os.pathsep + os.environ.get("PATH", ""))
        out = subprocess.run([str(ROOT / "stage1" / "c" / "lane_a.exe"), path, str(seed), str(first), str(n), "traj", "1"],
                             capture_output=True, text=True, check=True, env=env).stdout
    finally:
        os.remove(path)
    return out.strip().splitlines()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("lane", nargs="+", help="MODEL:T[:SEED[:FIRST]] per lane")
    ap.add_argument("--size", nargs=2, type=int, required=True, metavar=("M", "N"))
    ap.add_argument("--lanes", type=int, default=None, help="lanes in the top (default: one per spec)")
    ap.add_argument("--bp", type=int, default=2)
    ap.add_argument("--build", type=Path, default=None)
    a = ap.parse_args()
    cfg = LaneConfig(count_bits=17)
    g = host.Geometry(*a.size)
    specs = []
    for l, s in enumerate(a.lane):
        toks = s.split(":")
        if len(toks[0]) == 1:                                    # a drive letter
            toks = [toks[0] + ":" + toks[1]] + toks[2:]
        model, nums = toks[0], toks[1:]
        T = float(nums[0])
        seed = int(nums[1]) if len(nums) > 1 else 1
        first = int(nums[2]) if len(nums) > 2 else 64 * l
        path = str(Path(model).resolve())
        specs.append(dict(path=path, T=T, seed=seed, first=first, m=CompiledModel.from_net_file(path)))
    L = a.lanes or len(specs)
    if L < len(specs) or L > 16:
        raise SystemExit("--lanes must hold every spec, at most 16")
    build = a.build or HERE / "build" / f"top_{L}x{g.M}x{g.N}"
    build.mkdir(parents=True, exist_ok=True)

    # package: the size (the model defaults in it are unused by the top)
    (build / "lane_model_pkg.sv").write_text(package(specs[0]["m"], cfg, specs[0]["T"], g.K, g.M, g.N))
    (build / "tb_top_cfg.sv").write_text(f"package tb_top_cfg;\n  localparam int L = {L};\n"
                                         f"  localparam int BP = {a.bp};\nendpackage\n")
    # program
    p = host.Program()
    p.r(host.A_ID)
    p.r(host.A_GEOM)
    p.poll(host.A_IDLE, (1 << L) - 1, (1 << L) - 1)
    groups: dict[tuple[str, float], int] = {}
    for l, s in enumerate(specs):
        groups[(s["path"], s["T"])] = groups.get((s["path"], s["T"]), 0) | (1 << l)
    for (path, T), mask in groups.items():                      # one broadcast per distinct model
        m = next(s["m"] for s in specs if (s["path"], s["T"]) == (path, T))
        host.load_model(p, g, m, cfg, T, mask)
    for l, s in enumerate(specs):
        host.load_slots(p, g, list(s["m"].x0), l, s["seed"], s["first"])
    used = (1 << len(specs)) - 1
    p.w(host.A_RUN, used)
    p.mark()
    # a command to running lanes: must be refused (ERR) and change nothing
    p.wait(0x40)
    p.w(host.A_SEL, used)
    p.w(host.A_STG_FT, 0)
    p.cmd(host.OP_SET_TIME)
    p.r(host.A_ERR)
    p.w(host.A_ERR, 1)
    p.r(host.A_ERR)
    p.poll(host.A_DONE, used, used)
    p.mark()
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, used, used)
    for l in range(len(specs)):
        for k in range(g.K):
            host.read_slot(p, g, l, k)
    (build / "top_prog.txt").write_text(p.text())

    t0 = time.time()
    run([tool("xvlog"), "-sv", str(build / "lane_model_pkg.sv"), str(build / "tb_top_cfg.sv"),
         *map(str, RTL), str(TB)], build)
    run([tool("xelab"), "-debug", "off", "-O3", "tb_top", "-s", "tb_top_sim"], build)
    out = run([tool("xsim"), "tb_top_sim", "--runall"], build)
    if "RESULT" not in out:
        sys.stdout.write(out[-3000:])
        raise SystemExit("simulation did not finish")
    lines = (build / "top_reads.txt").read_text().split("\n")
    marks = [int(x.split()[1]) for x in lines if x.startswith("M ")]
    reads = [(int(x.split()[0], 16), int(x.split()[1], 16)) for x in lines if x and not x.startswith("M ")]
    print(f"simulated in {time.time() - t0:.0f} s; run {marks[1] - marks[0]} cycles")

    bad = 0
    want_hdr = [(host.A_ID, host.ID_VALUE), (host.A_GEOM, (L << 24) | (g.M << 16) | (g.N << 8) | g.K),
                (host.A_ERR, 1), (host.A_ERR, 0)]
    for (wa, wd), (ga, gd) in zip(want_hdr, reads[:4]):
        if (wa, wd) != (ga, gd):
            print(f"register {wa:03x}: want {wd:08x}, got {gd:08x}")
            bad += 1
    per_slot = g.nxw + 2 + 6 + 1
    reads = reads[4:]
    ev_all = 0
    for l, s in enumerate(specs):
        want = c_reference(s["m"], cfg, s["T"], s["seed"], s["first"], g.K)
        got = [host.decode_slot(g, reads[(l * g.K + k) * per_slot:(l * g.K + k + 1) * per_slot], s["first"] + k,
                                len(s["m"].x0)) for k in range(g.K)]
        nbad = sum(w.split() != gg.split() for w, gg in zip(want, got))
        ev = sum(int(w.split()[1]) for w in want)
        ev_all += ev
        if nbad:
            k = next(i for i in range(g.K) if want[i].split() != got[i].split())
            print(f"  lane {l} slot {k}: C   {want[k]}\n  {'':>{len(str(l)) + 13}}RTL {got[k]}")
        print(f"lane {l}: {Path(s['path']).name} T={s['T']:g} seed {s['seed']} streams {s['first']}.."
              f"{s['first'] + g.K - 1}: {'PASS' if not nbad else 'FAIL'} {g.K - nbad}/{g.K} slots, {ev} events")
        bad += nbad
    print(f"{'PASS' if not bad else 'FAIL'}: {len(specs)} lanes, {ev_all} events, "
          f"{ev_all / (marks[1] - marks[0]):.2f} events/cycle")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
