#!/usr/bin/env python3
"""Bit-exact check of timeline mode (docs/board_tier1.md) through ssa_top's register bus.

Each lane gets a timeline case (stage1/tests/test_tl_bitexact.py: grid, windows, division, dose)
or a model IR compiled by ssafpga/lane_w5.py, its own seed and stream range, and refill. tb_top's
op E drains the record DMA and answers every PAUSE record with RESUME, loading the counts the C
copy's ARM actions give for that slot's next pause (top_resume.txt). Every record of every slot
(kind, index, time, statistics, absorbed flag, counts) must equal the C copy's `recs` output for
that slot's stream and number of trajectories.

Usage:
    python stage2/sim_tl.py --size 16 16 case:division case:dose ... [--refill 32] [--lanes L]
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "stage1"))
sys.path.insert(0, str(ROOT / "stage1" / "tests"))
import host  # noqa: E402
from gen_model import package  # noqa: E402
from sim import MINGW, run, tool  # noqa: E402
from sim_top import RTL, TB, cfg_pkg  # noqa: E402
from ssa_model.lane_a import LaneConfig, export_text_tl  # noqa: E402

DMA = (0x1000_0000, 16)


def lane_case(spec: str, l: int, M: int = 16) -> dict:
    kind, name = spec.split(":", 1)
    if kind != "case":
        raise SystemExit(f"unknown lane spec {spec}")
    from test_tl_bitexact import CASES, RATE_CASES, W5B_CASES
    case = (CASES | W5B_CASES | RATE_CASES)[name]
    m, T, tl = case(M) if name == "edge" else case()
    return dict(name=name, m=m, T=T, tl=tl, seed=1 + l, first=64 * l)


def c_recs(s: dict, cfg: LaneConfig, counts: list[int], resumes: bool, threads: int = 1) -> list[str]:
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "model.txt").write_text(export_text_tl(s["m"], cfg, s["tl"], s["T"]))
        (Path(d) / "counts.txt").write_text(" ".join(map(str, counts)))
        env = dict(os.environ, PATH=MINGW + os.pathsep + os.environ.get("PATH", ""))
        if resumes:
            env["SSA_RESUMES"] = "1"
        out = subprocess.run([os.environ.get("SSA_LANE_EXE") or str(ROOT / "stage1" / "c" / "lane_a.exe"), str(Path(d) / "model.txt"), str(s["seed"]),
                              str(s["first"]), str(len(counts)), "recs", str(Path(d) / "counts.txt"), str(threads)],
                             capture_output=True, text=True, check=True, env=env).stdout
    return out.strip().splitlines()


def resume_table(specs, g: host.Geometry, cfg: LaneConfig, refill: int) -> str:
    """Per lane and slot, the counts after each pause's actions, in order, for as many trajectories
    as the slot could run (1 + refill)."""
    out = []
    for l, s in enumerate(specs):
        for line in c_recs(s, cfg, [1 + refill] * g.K, True):
            v = line.split()
            if v[1] != "3":
                continue
            slot = int(v[0]) - s["first"]
            counts = [int(c) for c in v[11:]]
            x = host.pack(counts + [0] * (g.N - len(counts)), g.CB)
            out.append(f"{l} {slot} " + " ".join(f"{w:x}" for w in host.words(x, g.nxw)))
    return "\n".join(out) + "\n"


def build_program(specs, g: host.Geometry, cfg: LaneConfig, L: int, refill: int) -> host.Program:
    p = host.Program()
    p.w(host.A_RUN, 0)
    p.r(host.A_ID)
    p.r(host.A_GEOM)
    p.poll(host.A_IDLE, (1 << L) - 1, (1 << L) - 1)
    for l, s in enumerate(specs):
        host.load_timeline(p, g, s["m"], s["tl"], cfg, s["T"], 1 << l)
        host.load_slots(p, g, list(s["m"].x0), l, s["seed"], s["first"])
        host.set_refill(p, g, list(s["m"].x0), l, refill)
        p.cmd(host.OP_SET_MODE, host.MODE_REFILL | host.MODE_TL)
    used = (1 << len(specs)) - 1
    host.dma_setup(p, *DMA)
    p.w(host.A_RUN, used)
    p.mark()
    p.tl_drain(used, g.rec_words)
    p.mark()
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, used, used)
    p.w(host.A_DMA_CTL, 0)
    p.r(host.A_ERR)
    for l in range(len(specs)):
        p.w(host.A_RDSEL, l << 8)
        p.r(host.A_RF_LEFT)
    return p


def check(specs, g: host.Geometry, cfg: LaneConfig, L: int, refill: int, lines: list[str]) -> int:
    marks = [int(x.split()[1]) for x in lines if x.startswith("M ")]
    reads = [(int(x.split()[0], 16), int(x.split()[1], 16)) for x in lines
             if x and not x.startswith(("M ", "REC ", "PAUSES "))]
    recs = [x.split() for x in lines if x.startswith("REC ")]
    bad = 0
    want_hdr = [(host.A_ID, host.ID_VALUE), (host.A_GEOM, (L << 24) | (g.M << 16) | (g.N << 8) | g.K), (host.A_ERR, 0)]
    for (wa, wd), (ga, gd) in zip(want_hdr, reads[:3]):
        if (wa, wd) != (ga, gd):
            print(f"register {wa:03x}: want {wd:08x}, got {gd:08x}")
            bad += 1
    rf = reads[3:]
    ev_all = 0
    for l, s in enumerate(specs):
        per: dict[int, list[str]] = {}
        nfin = [0] * g.K
        for r in recs:
            if int(r[1]) != l:
                continue
            slot, kind, line = host.decode_tl_record(g, [int(w, 16) for w in r[2:]], s["first"], len(s["m"].x0))
            per.setdefault(slot, []).append(line)
            nfin[slot] += kind == host.REC_FINAL
        got = [line for k in range(g.K) for line in per.get(k, [])]
        want = c_recs(s, cfg, nfin, False)
        nbad = sum(a.split() != b.split() for a, b in zip(want, got)) + abs(len(want) - len(got))
        if sum(nfin) != g.K + refill:
            print(f"  lane {l}: {sum(nfin)} final records, want {g.K + refill}")
            nbad += 1
        if rf[l][1] != 0:
            print(f"  lane {l}: refill counter ended at {rf[l][1]}")
            nbad += 1
        if nbad:
            i = next((i for i in range(min(len(want), len(got))) if want[i].split() != got[i].split()), None)
            if i is not None:
                print(f"  lane {l} record {i}: C   {want[i]}\n  {'':>{len(str(l)) + 15}}RTL {got[i]}")
        kinds = [int(w.split()[1]) for w in want]
        ev = sum(int(w.split()[4]) for w in want if w.split()[1] == "0")
        ev_all += ev
        print(f"lane {l}: {s['name']}: {'PASS' if not nbad else 'FAIL'} {len(got)} records (final {kinds.count(0)}, "
              f"grid {kinds.count(1)}, pause {kinds.count(2)}), {ev} events")
        bad += nbad
    cyc = marks[1] - marks[0]
    print(f"{'PASS' if not bad else 'FAIL'}: {len(specs)} lanes, {ev_all} events in {cyc} cycles")
    if refill == 0 and not any(s["tl"].ramp or any(s["tl"].pause) or s["tl"].trigger for s in specs):
        # one trajectory per slot: its attempts are its events and its stops (window ends, grid times, T)
        att = []
        for s in specs:
            rows = [v.split() for v in c_recs(s, cfg, [1] * g.K, False)]
            T = max(int(v[3]) for v in rows)
            ends, t = 0, 0
            for d in s["tl"].D:
                t += d
                ends += t <= T
            att += [int(v[4]) + s["tl"].GN + 1 + ends for v in rows if v[1] == "0"]
        print(f"CYCLES busiest slot {max(att)} attempts, x 64 = {64 * max(att)}, measured {cyc}, "
              f"difference {cyc - 64 * max(att)}")
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("lane", nargs="+")
    ap.add_argument("--size", nargs=2, type=int, required=True, metavar=("M", "N"))
    ap.add_argument("--lanes", type=int, default=None)
    ap.add_argument("--bp", type=int, default=2)
    ap.add_argument("--refill", type=int, default=32)
    ap.add_argument("--build", type=Path, default=None)
    ap.add_argument("--seed", type=int, default=1, help="seed of lane 0 (lane l: seed + l)")
    ap.add_argument("--tables", type=int, default=0, help="rate tables per lane (cases repressor, laws, totals)")
    a = ap.parse_args()
    cfg = LaneConfig(count_bits=17)
    g = host.Geometry(*a.size)
    specs = [lane_case(s, l, g.M) for l, s in enumerate(a.lane)]
    for l, s in enumerate(specs):
        s["seed"] = a.seed + l
    L = a.lanes or len(specs)
    build = (a.build or HERE / "build" / f"tl_{L}x{g.M}x{g.N}").resolve()
    build.mkdir(parents=True, exist_ok=True)
    (build / "lane_model_pkg.sv").write_text(package(specs[0]["m"], cfg, specs[0]["T"], g.K, g.M, g.N))
    (build / "tb_top_cfg.sv").write_text(cfg_pkg(L, a.bp, tables=a.tables))
    (build / "top_prog.txt").write_text(build_program(specs, g, cfg, L, a.refill).text())
    (build / "top_resume.txt").write_text(resume_table(specs, g, cfg, a.refill))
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


if __name__ == "__main__":
    sys.exit(main())
