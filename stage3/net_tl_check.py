"""Check timeline mode on the board (docs/board_tier1.md) over the 10G path, case by case.

    python stage3/net_tl_check.py --image stage3/build/img_9x16x16_net [--program] \
        [--cases grid windows division dose] [--copy-lanes 2] [--refill 200]

Each case (stage1/tests/test_tl_bitexact.py) runs as two jobs, every lane on the case's model
(lane l: streams 64 l ..), the ARM answering pauses with the window's actions (ssajob.c op 10):
- copy (mode 0), on the first --copy-lanes lanes, one trajectory per slot: every record (grid,
  pause, final: kind, index, time, statistics, counts) must equal the C copy's `recs` output for
  its slot, so the RTL, the RESUME path and the ARM's actions (include/ssa_w5.h built for the A9)
  are bit-exact;
- moments (mode 2), on every lane with refill: the moments per grid time and species must equal
  those of the C copy's records for the per-slot trajectory counts the board reports, to rounding
  (relative 1e-9), and the job's event count must equal theirs.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage2"))
sys.path.insert(0, str(ROOT / "stage1"))
sys.path.insert(0, str(ROOT / "stage1" / "tests"))
sys.path.insert(0, str(ROOT))
import host  # noqa: E402
import sim_tl  # noqa: E402
from ssa_model.lane_a import LaneConfig, action_blob  # noqa: E402
from test_tl_bitexact import CASES  # noqa: E402

from ssafpga import net  # noqa: E402
from ssafpga.moments import Moments  # noqa: E402

RING = 0x10000000


def parse_out(words: list[int]):
    reads, recs, counts, pauses, i = [], [], {}, {}, 0
    while i < len(words):
        tag = words[i]
        if tag == 0x52:
            reads.append((words[i + 1], words[i + 2]))
            i += 3
        elif tag == 0x51:
            recs.append((words[i + 1], words[i + 2:i + 2 + NW]))
            i += 2 + NW
        elif tag in (0x43, 0x50):
            (counts if tag == 0x43 else pauses)[words[i + 1]] = words[i + 2:i + 66]
            i += 66
        else:
            raise ValueError(f"bad output tag {tag:#x} at word {i}")
    return reads, recs, counts, pauses


NW = 0


def program(name: str, g: host.Geometry, cfg: LaneConfig, L: int, used: int, refill: int, mode: int):
    m, T, tl = CASES[name]()
    p = host.Program()
    p.w(host.A_RUN, 0)
    p.r(host.A_ID)
    p.poll(host.A_IDLE, (1 << L) - 1, (1 << L) - 1)
    lanes = (1 << used) - 1
    host.load_timeline(p, g, m, tl, cfg, T, lanes)
    for l in range(used):
        host.load_slots(p, g, list(m.x0), l, 1, 64 * l)
        host.set_refill(p, g, list(m.x0), l, refill)
    p.w(host.A_SEL, lanes)
    p.cmd(host.OP_SET_MODE, host.MODE_REFILL | host.MODE_TL)
    host.dma_setup(p, RING, 20)
    p.w(host.A_RUN, lanes)
    aoff, blob = action_blob(tl)
    p.arm_tl_drain(lanes, g.rec_words, mode, tl.GN, tl.dseed, [64 * l for l in range(used)], aoff, blob)
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, lanes, lanes)
    p.w(host.A_DMA_CTL, 0)
    p.r(host.A_ERR)
    for l in range(used):
        p.w(host.A_RDSEL, l << 8)
        p.r(host.A_RF_LEFT)
    specs = [dict(name=name, m=m, T=T, tl=tl, seed=1, first=64 * l) for l in range(used)]
    return p, specs


def check_copy(name, g, cfg, L, link, used) -> list[str]:
    p, specs = program(name, g, cfg, L, used, 0, 0)
    r = net.run_job(link, net.encode(p.ops), nsp=len(specs[0]["m"].x0), cb=g.CB, batches=1)
    if r.status != net.ST_DONE:
        return [f"copy job error {r.err}"]
    reads, recs, _, pauses = parse_out(r.out)
    bad = []
    if reads[0] != (host.A_ID, host.ID_VALUE):
        bad.append(f"ID {reads[0][1]:#x}")
    if reads[1][1] != 0:
        bad.append(f"ERR {reads[1][1]:#x}")
    nrec = npause = 0
    for l, s in enumerate(specs):
        per: dict[int, list[str]] = {}
        nfin = [0] * g.K
        for lane, w in recs:
            if lane != l:
                continue
            slot, kind, line = host.decode_tl_record(g, w, s["first"], len(s["m"].x0))
            per.setdefault(slot, []).append(line)
            nfin[slot] += kind == host.REC_FINAL
        got = [line for k in range(g.K) for line in per.get(k, [])]
        want = sim_tl.c_recs(s, cfg, nfin, False)
        nb = sum(a.split() != b.split() for a, b in zip(want, got)) + abs(len(want) - len(got))
        if nfin != [1] * g.K:
            bad.append(f"lane {l}: final records per slot {sorted(set(nfin))}, want 1")
        if nb:
            i = next((i for i in range(min(len(want), len(got))) if want[i].split() != got[i].split()), None)
            bad.append(f"lane {l}: {nb} records differ" + (f"; first: C {want[i]} / board {got[i]}" if i is not None else ""))
        nrec += len(got)
        npause += sum(pauses.get(l, [0]))
    print(f"  copy: {used} lanes, {nrec} records ({npause} pauses answered), "
          f"{'bit-exact' if not bad else 'DIFFERENT'}; ARM job {r.job_s:.3f} s")
    return bad


def check_moments(name, g, cfg, L, link, refill, batches) -> list[str]:
    p, specs = program(name, g, cfg, L, L, refill, 2)
    m, tl = specs[0]["m"], specs[0]["tl"]
    nsp = len(m.x0)
    nval = (tl.GN + 1) * nsp
    r = net.run_job(link, net.encode(p.ops), nsp=nsp, cb=g.CB, batches=batches, nval=nval)
    if r.status != net.ST_DONE:
        return [f"moments job error {r.err}"]
    reads, _, counts, pauses = parse_out(r.out)
    bad = []
    if any(d != 0 for _, d in reads[2:]):
        bad.append(f"refill counters not 0: {[d for _, d in reads[2:]]}")
    samples = [[] for _ in range(tl.GN + 1)]           # per grid point (GN: T), every trajectory's counts
    ev = 0
    for l, s in enumerate(specs):
        c = list(counts.get(l, []))
        if sum(c) != g.K + refill:
            bad.append(f"lane {l}: {sum(c)} trajectories, want {g.K + refill}")
            continue
        for line in sim_tl.c_recs(s, cfg, c, False):
            v = line.split()
            kind = int(v[1])
            if kind == host.REC_PAUSE:
                continue
            samples[tl.GN if kind == host.REC_FINAL else int(v[2])].append([int(x) for x in v[11:11 + nsp]])
            if kind == host.REC_FINAL:
                ev += int(v[4])
    worst = dict(n=0.0, mean=0.0, M2=0.0, M3=0.0, M4=0.0)
    used_pts = 0
    for k, rows in enumerate(samples):
        bb = [Moments(float(b[k * nsp, 0]), *(b[k * nsp:(k + 1) * nsp, q].copy() for q in range(1, 5)))
              for b in r.mom if b[k * nsp, 0] > 0]
        if not rows:
            if bb:
                bad.append(f"grid point {k}: the board has records, the C copy none")
            continue
        used_pts += 1
        ref = Moments.from_samples(np.array(rows, dtype=float))
        got = Moments.merge_all(bb)
        worst["n"] = max(worst["n"], abs(got.n - ref.n))
        sd = np.sqrt(ref.M2 / ref.n)
        scale = dict(mean=np.maximum.reduce([np.abs(ref.mean), sd, np.ones_like(sd)]), M2=np.maximum(ref.M2, 1.0),
                     M3=np.maximum.reduce([np.abs(ref.M3), 1e-3 * ref.n * sd ** 3, np.ones_like(sd)]),
                     M4=np.maximum(ref.M4, 1.0))
        for q in ("mean", "M2", "M3", "M4"):
            worst[q] = max(worst[q], float(np.max(np.abs(getattr(got, q) - getattr(ref, q)) / scale[q])))
    if worst["n"]:
        bad.append(f"trajectory counts differ at some grid point (by {worst['n']:.0f})")
    if max(worst[q] for q in ("mean", "M2", "M3", "M4")) > 1e-9:
        bad.append(f"moments differ from the C copy: {worst}")
    if r.events != ev:
        bad.append(f"events {r.events} vs the C copy's {ev}")
    npause = sum(sum(v) for v in pauses.values())
    print(f"  moments: {L} lanes, {len(samples[-1])} trajectories x {used_pts} times x {nsp} species, {npause} pauses, "
          f"{r.records} records, {r.events} events; worst relative difference "
          + ", ".join(f"{k} {v:.1e}" for k, v in worst.items() if k != "n")
          + f"; ARM drain {r.drain_s:.3f} s ({r.records / max(r.drain_s, 1e-9):.3g} records/s), PC wall {r.wall_s:.3f} s")
    return bad


def main() -> int:
    global NW
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--image", type=Path, required=True)
    ap.add_argument("--program", action="store_true")
    ap.add_argument("--cases", nargs="+", default=list(CASES))
    ap.add_argument("--copy-lanes", type=int, default=2)
    ap.add_argument("--refill", type=int, default=200)
    ap.add_argument("--batches", type=int, default=16)
    a = ap.parse_args()
    link = net.Link()
    if a.program or not net.serving(link):
        info = net.bring_up(a.image, link, program=True)
        print(f"brought up in {info['bring_up_s']:.1f} s")
    info = link.info()
    print("board:", {k: (hex(v) if k == "image_id" else v) for k, v in info.items()})
    L, M = info["lanes"], info["M"]
    g = host.Geometry(M, 16)
    NW = g.rec_words
    cfg = LaneConfig(count_bits=g.CB)
    fails = 0
    for name in a.cases:
        print(f"{name}:")
        bad = check_copy(name, g, cfg, L, link, min(a.copy_lanes, L))
        bad += check_moments(name, g, cfg, L, link, a.refill, a.batches)
        for b in bad:
            print("  FAIL", b)
        fails += bool(bad)
        print("  PASS" if not bad else "  FAIL")
    print(f"{len(a.cases) - fails}/{len(a.cases)} cases pass")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
