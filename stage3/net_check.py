"""Check the 10G path end to end: jobs over UDP to the ARM job server, moments reduced on the board.

    python stage3/net_check.py --image stage3/build/img_10x16x16_net [--program] \
        --size 16 16 --lanes 10 --refill 2000 MODEL:T[:SEED] ...

Brings the board up over JTAG if it is not already serving (or with --program), then runs the job
(the bus program of stage2/sim_top.py with the moment drain, op S) and checks it:
- the merged moments of every species equal those of the C copy's records (stage1/c/lane_a.c),
  regenerated for the per-slot record counts the board reports (refill order depends on timing,
  the set of records does not), to rounding (relative 1e-9);
- the identity and geometry reads, the refused command, and the refill counters, as run_board.py.
Prints the job's timings: PC wall time, ARM job time, the drain, UDP requests and retries.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage2"))
sys.path.insert(0, str(ROOT))
import host  # noqa: E402
import sim_top  # noqa: E402
from ssa_model.lane_a import LaneConfig  # noqa: E402

from ssafpga import net  # noqa: E402
from ssafpga.moments import Moments  # noqa: E402

RING = 0x10000000


def parse_out(words: list[int]) -> tuple[list[tuple[int, int]], list[int], dict[int, list[int]]]:
    reads, marks, counts, i = [], [], {}, 0
    while i < len(words):
        tag = words[i]
        if tag == 0x52:
            reads.append((words[i + 1], words[i + 2]))
            i += 3
        elif tag == 0x4D:
            marks.append(words[i + 1] | words[i + 2] << 32)
            i += 3
        elif tag == 0x43:
            counts[words[i + 1]] = words[i + 2:i + 66]
            i += 66
        else:
            raise ValueError(f"bad output tag {tag:#x} at word {i}")
    return reads, marks, counts


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("lane", nargs="+", help="MODEL:T[:SEED[:FIRST]] per lane")
    ap.add_argument("--size", nargs=2, type=int, required=True, metavar=("M", "N"))
    ap.add_argument("--lanes", type=int, default=10)
    ap.add_argument("--refill", type=int, default=1000)
    ap.add_argument("--image", type=Path, required=True)
    ap.add_argument("--program", action="store_true", help="load the image and start the job server first")
    ap.add_argument("--batches", type=int, default=32)
    ap.add_argument("--repeat", type=int, default=1, help="run the job this many times (timing)")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    if a.refill < 1:
        raise SystemExit("--refill >= 1: the moment drain takes the records from the refill DMA")
    g = host.Geometry(*a.size)
    cfg = LaneConfig(count_bits=g.CB)
    specs = sim_top.parse_specs(a.lane)
    nsp = max(len(s["m"].x0) for s in specs)
    if len({len(s["m"].x0) for s in specs}) != 1:
        print("note: lanes with different species counts; moments over the first", nsp)
    link = net.Link()
    if a.program or not net.serving(link):
        info = net.bring_up(a.image, link, program=True)
        print(f"brought up in {info['bring_up_s']:.1f} s (image + JTAG start {info['start_s']:.1f} s)")
    info = link.info()
    print("board:", {k: (hex(v) if k == "image_id" else v) for k, v in info.items()})
    if info["lanes"] != a.lanes or info["M"] != g.M:
        raise SystemExit(f"the board's image has {info['lanes']} lanes of M={info['M']}")
    prog = sim_top.build_program(specs, g, cfg, a.lanes, a.refill, (RING, 20), 2)
    words = net.encode(prog.ops)
    print(f"program: {len(words)} words ({4 * len(words) / 1024:.1f} KiB)")
    results = []
    rc = 0
    for rep in range(a.repeat):
        r = net.run_job(link, words, nsp=nsp, cb=g.CB, batches=a.batches)
        print(f"job {rep}: status {r.status:#x}, {r.records} records ({r.flagged} flagged), {r.events} events; "
              f"PC wall {r.wall_s:.3f} s, ARM job {r.job_s:.3f} s, drain {r.drain_s:.3f} s "
              f"({r.events / max(r.drain_s, 1e-9):.3g} events/s); UDP {r.udp}")
        results.append(dict(records=r.records, events=r.events, wall_s=r.wall_s, job_s=r.job_s,
                            drain_s=r.drain_s, udp=r.udp, status=r.status))
        if r.status != net.ST_DONE:
            print("FAIL: job error", r.err)
            return 1
        if rep:
            continue
        reads, marks, counts = parse_out(r.out)
        # identity, geometry, the refused command, the refill counters (sim_top.build_program's reads)
        want = [(host.A_ID, host.ID_VALUE), (host.A_GEOM, (a.lanes << 24) | (g.M << 16) | (g.N << 8) | g.K)]
        bad = [f"{x:03x}: {d:#x}, want {v:#x}" for (x, d), (y, v) in zip(reads[:2], want) if (x, d) != (y, v)]
        if reads[2][1] == 0 or reads[3][1] != 0:
            bad.append(f"ERR reads {reads[2]} {reads[3]} (want set, then cleared)")
        if any(d != 0 for _, d in reads[4:]):
            bad.append(f"refill counters not 0: {[d for _, d in reads[4:]]}")
        # moments: the C copy's records for the board's per-slot counts
        X = []
        for l, s in enumerate(specs):
            c = counts.get(l)
            if c is None or sum(c) != g.K + a.refill:
                bad.append(f"lane {l}: {sum(c) if c else 0} records, want {g.K + a.refill}")
                continue
            for line in sim_top.c_sequence(s["m"], cfg, s["T"], s["seed"], s["first"], list(c)):
                v = line.split()
                row = [int(x) for x in v[9:9 + nsp]]
                X.append(row + [0] * (nsp - len(row)))   # a lane's unused species count 0 on the board
        ref = Moments.from_samples(np.array(X, dtype=float))
        got = Moments.merge_all([Moments(float(b[0, 0]), *(b[:, k].copy() for k in range(1, 5)))
                                 for b in r.mom if b[0, 0] > 0])
        sd = np.sqrt(ref.M2 / ref.n)
        scale = dict(mean=np.maximum.reduce([np.abs(ref.mean), sd, np.ones_like(sd)]),
                     M2=np.maximum(ref.M2, 1.0),
                     M3=np.maximum.reduce([np.abs(ref.M3), 1e-3 * ref.n * sd ** 3, np.ones_like(sd)]),
                     M4=np.maximum(ref.M4, 1.0))
        worst = {k: float(np.max(np.abs(getattr(got, k) - getattr(ref, k)) / scale[k]))
                 for k in ("mean", "M2", "M3", "M4")}
        if got.n != ref.n:
            bad.append(f"n {got.n} vs {ref.n}")
        if max(worst.values()) > 1e-9:
            bad.append(f"moments differ from the C copy: {worst}")
        print(f"moments vs the C copy ({int(ref.n)} records, {nsp} species): worst relative difference "
              + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
        print("mean[:4]", np.round(got.mean[:4], 4), " var[:4]", np.round(got.var[:4], 3))
        for b in bad:
            print("  FAIL", b)
        rc = 1 if bad else 0
        print("PASS" if not bad else "FAIL")
    if a.json:
        a.json.write_text(json.dumps(dict(info=info, jobs=results, passed=rc == 0), indent=1))
    return rc


if __name__ == "__main__":
    sys.exit(main())
