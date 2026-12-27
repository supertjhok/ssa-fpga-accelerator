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

RTL = [HERE / "rtl" / f for f in ("ssa_regs.sv", "ssa_common.sv", "diffuse_pkg.sv", "lane_a.sv", "diffuse_unit.sv",
                                  "rate_table.sv", "voxel_lane.sv", "lane_slice.sv", "rec_dma.sv", "ssa_top.sv")]
TB = HERE / "tb" / "tb_top.sv"


def cfg_pkg(L: int, bp: int, vxmask: int = 0, tables: int = 0) -> str:
    """tb_top's configuration package: lanes, broadcast stages, voxel-slot lanes (a mask), rate tables per lane."""
    return (f"package tb_top_cfg;\n  localparam int L = {L};\n  localparam int BP = {bp};\n"
            f"  localparam logic [15:0] VXMASK = 16'h{vxmask:x};\n  localparam int NFT = {tables};\nendpackage\n")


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


LAST: dict = {}                                   # the last check's totals (events, cycles, bad)


def parse_specs(lanes: list[str]) -> list[dict]:
    """MODEL:T[:SEED[:FIRST]] per lane; lane l defaults to seed 1, first stream 64 * l."""
    specs = []
    for l, s in enumerate(lanes):
        toks = s.split(":")
        if len(toks[0]) == 1:                                    # a drive letter
            toks = [toks[0] + ":" + toks[1]] + toks[2:]
        model, nums = toks[0], toks[1:]
        T = float(nums[0])
        seed = int(nums[1]) if len(nums) > 1 else 1
        first = int(nums[2]) if len(nums) > 2 else 64 * l
        path = str(Path(model).resolve())
        specs.append(dict(path=path, T=T, seed=seed, first=first, m=CompiledModel.from_net_file(path)))
    return specs


def build_program(specs: list[dict], g: host.Geometry, cfg: LaneConfig, L: int, refill: int,
                  dma: tuple[int, int] | None = None, dma_mode: int = 0) -> host.Program:
    """Identity reads, models (broadcast per distinct model), slots, [refill], run, a refused command
    (ERR), drain or wait, stop, then read every slot (batch) or the refill counters."""
    p = host.Program()
    p.w(host.A_RUN, 0)                           # whatever ran before (on the board) is stopped
    p.r(host.A_ID)
    p.r(host.A_GEOM)
    p.poll(host.A_IDLE, (1 << L) - 1, (1 << L) - 1)
    groups: dict[tuple[str, float], int] = {}
    for l, s in enumerate(specs):
        groups[(s["path"], s["T"])] = groups.get((s["path"], s["T"]), 0) | (1 << l)
    for (path, T), mask in groups.items():
        m = next(s["m"] for s in specs if (s["path"], s["T"]) == (path, T))
        host.load_model(p, g, m, cfg, T, mask)
    for l, s in enumerate(specs):
        host.load_slots(p, g, list(s["m"].x0), l, s["seed"], s["first"])
        if refill:
            host.set_refill(p, g, list(s["m"].x0), l, refill)
    used = (1 << len(specs)) - 1
    if dma:
        host.dma_setup(p, *dma)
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
    if refill and dma:
        p.dma_drain(used, g.rec_words, dma_mode)
    elif refill:
        p.drain(used, g.rec_words)
    else:
        p.poll(host.A_DONE, used, used)
    p.mark()
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, used, used)
    if dma:
        p.w(host.A_DMA_CTL, 0)
    if refill:
        for l in range(len(specs)):
            p.w(host.A_RDSEL, l << 8)
            p.r(host.A_RF_LEFT)
    else:
        for l in range(len(specs)):
            for k in range(g.K):
                host.read_slot(p, g, l, k)
    return p


def check(specs: list[dict], g: host.Geometry, cfg: LaneConfig, L: int, refill: int, lines: list[str]) -> int:
    """Check a run's output (tb_top's format: "addr data", "M cycle", "REC lane words..."; from the
    board also "HASH lane sum count0..count63", the hash drain's summary)."""
    marks = [int(x.split()[1]) for x in lines if x.startswith("M ")]
    reads = [(int(x.split()[0], 16), int(x.split()[1], 16)) for x in lines
             if x and not x.startswith(("M ", "REC ", "HASH "))]
    recs = [x.split() for x in lines if x.startswith("REC ")]
    hashes = {int(t[1]): (int(t[2]), [int(c) for c in t[3:]]) for t in (x.split() for x in lines if x.startswith("HASH "))}
    bad = 0
    want_hdr = [(host.A_ID, host.ID_VALUE), (host.A_GEOM, (L << 24) | (g.M << 16) | (g.N << 8) | g.K),
                (host.A_ERR, 1), (host.A_ERR, 0)]
    for (wa, wd), (ga, gd) in zip(want_hdr, reads[:4]):
        if (wa, wd) != (ga, gd):
            print(f"register {wa:03x}: want {wd:08x}, got {gd:08x}")
            bad += 1
    reads = reads[4:]
    if refill:
        return check_refill(refill, g, cfg, specs, recs, reads, marks, bad, hashes)
    per_slot = g.nxw + 2 + 6 + 1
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
    cyc = marks[1] - marks[0]
    print(f"{'PASS' if not bad else 'FAIL'}: {len(specs)} lanes, {ev_all} events in {cyc} cycles, "
          f"{ev_all / cyc:.2f} events/cycle")
    LAST.update(events=ev_all, cycles=cyc, bad=bad)
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("lane", nargs="+", help="MODEL:T[:SEED[:FIRST]] per lane")
    ap.add_argument("--size", nargs=2, type=int, required=True, metavar=("M", "N"))
    ap.add_argument("--lanes", type=int, default=None, help="lanes in the top (default: one per spec)")
    ap.add_argument("--bp", type=int, default=2)
    ap.add_argument("--refill", type=int, default=0, metavar="N",
                    help="refill mode: each lane runs N trajectories after its 64 loaded ones; records are "
                         "drained during the run and compared slot by slot with the C copy's seq mode")
    ap.add_argument("--dma", type=int, default=0, metavar="LOG2",
                    help="refill records go through the record DMA into a 2^LOG2-byte ring (model memory)")
    ap.add_argument("--build", type=Path, default=None)
    ap.add_argument("--vxmask", type=lambda v: int(v, 0), default=0,
                    help="build these lanes as voxel-slot lanes (run here in their plain lane_a mode)")
    a = ap.parse_args()
    cfg = LaneConfig(count_bits=17)
    g = host.Geometry(*a.size)
    specs = parse_specs(a.lane)
    L = a.lanes or len(specs)
    if L < len(specs) or L > 16:
        raise SystemExit("--lanes must hold every spec, at most 16")
    build = (a.build or HERE / "build" / f"top_{L}x{g.M}x{g.N}").resolve()
    build.mkdir(parents=True, exist_ok=True)
    (build / "lane_model_pkg.sv").write_text(package(specs[0]["m"], cfg, specs[0]["T"], g.K, g.M, g.N))
    (build / "tb_top_cfg.sv").write_text(cfg_pkg(L, a.bp, a.vxmask))
    dma = (0x1000_0000, a.dma) if a.dma else None
    (build / "top_prog.txt").write_text(build_program(specs, g, cfg, L, a.refill, dma).text())
    t0 = time.time()
    run([tool("xvlog"), "-sv", str(build / "lane_model_pkg.sv"), str(build / "tb_top_cfg.sv"),
         *map(str, RTL), str(TB)], build)
    run([tool("xelab"), "-debug", "off", "-O3", "tb_top", "-s", "tb_top_sim"], build)
    out = run([tool("xsim"), "tb_top_sim", "--runall"], build)
    if "RESULT" not in out:
        sys.stdout.write(out[-3000:])
        raise SystemExit("simulation did not finish")
    print(f"simulated in {time.time() - t0:.0f} s")
    return check(specs, g, cfg, L, a.refill, (build / "top_reads.txt").read_text().split("\n"))


def c_sequence(m: CompiledModel, cfg: LaneConfig, T: float, seed: int, first: int, counts: list[int]) -> list[str]:
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "model.txt").write_text(export_text(m, cfg, T))
        (Path(d) / "counts.txt").write_text(" ".join(map(str, counts)))
        env = dict(os.environ, PATH=MINGW + os.pathsep + os.environ.get("PATH", ""))
        out = subprocess.run([str(ROOT / "stage1" / "c" / "lane_a.exe"), str(Path(d) / "model.txt"), str(seed),
                              str(first), str(len(counts)), "seq", str(Path(d) / "counts.txt")],
                             capture_output=True, text=True, check=True, env=env).stdout
    return out.strip().splitlines()


def check_refill(refill, g, cfg, specs, recs, reads, marks, bad, hashes=None) -> int:
    """Each lane: 64 + N records; per slot, its records in order equal the C copy running that
    slot's stream for as many trajectories back to back; the refill counter ends at 0. With hashes
    (the board's hash drain: per lane the sum of record hashes and the records per slot), the C
    copy's records for those counts must give the same sum."""
    ev_all = 0
    for l, s in enumerate(specs):
        if hashes:
            hsum, counts = hashes[l]
            want = c_sequence(s["m"], cfg, s["T"], s["seed"], s["first"], counts)
            wsum = sum(host.rec_hash(host.encode_record(g, w, s["first"], l)) for w in want) % (1 << 64)
            nbad = int(wsum != hsum)
            if nbad:
                print(f"  lane {l}: record hash sum {hsum:016x}, the C copy's {wsum:016x}")
            got = want if not nbad else []
        else:
            per = {}
            for r in recs:
                if int(r[1]) == l:
                    slot, line = host.decode_record(g, [int(w, 16) for w in r[2:]], s["first"], len(s["m"].x0))
                    per.setdefault(slot, []).append(line)
            counts = [len(per.get(k, [])) for k in range(g.K)]
            got = [line for k in range(g.K) for line in per.get(k, [])]
            want = c_sequence(s["m"], cfg, s["T"], s["seed"], s["first"], counts)
            nbad = sum(w.split() != gg.split() for w, gg in zip(want, got)) + abs(len(want) - len(got))
        if sum(counts) != g.K + refill:
            print(f"  lane {l}: {sum(counts)} records, want {g.K + refill}")
            nbad += 1
        if min(counts) < 1:
            print(f"  lane {l}: a slot produced no record")
            nbad += 1
        if reads[l][1] != 0:
            print(f"  lane {l}: refill counter ended at {reads[l][1]}")
            nbad += 1
        if nbad and want and got:
            i = next((i for i in range(min(len(want), len(got))) if want[i].split() != got[i].split()), None)
            if i is not None:
                print(f"  lane {l} record {i}: C   {want[i]}\n  {'':>{len(str(l)) + 15}}RTL {got[i]}")
        ev = sum(int(w.split()[1]) for w in want)
        ev_all += ev
        print(f"lane {l}: {Path(s['path']).name} T={s['T']:g}: {'PASS' if not nbad else 'FAIL'} {sum(counts)} records "
              f"{'(hash) ' if hashes else ''}"
              f"(per slot {min(counts)}..{max(counts)}), {ev} events, {sum(int(w.split()[7]) for w in want)} absorbed")
        bad += nbad
    cyc = marks[1] - marks[0]
    print(f"{'PASS' if not bad else 'FAIL'}: {len(specs)} lanes, {ev_all} events in {cyc} cycles, "
          f"{ev_all / cyc:.2f} events/cycle ({ev_all / cyc / len(specs):.3f} per lane)")
    LAST.update(events=ev_all, cycles=cyc, bad=bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
