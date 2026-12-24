#!/usr/bin/env python3
"""Timing of the 10G board path: what the network and the ARM add to the lanes' own time.

    python study/board_timing_check.py replies      # UDP reply times: idle, during a long job, PC busy
    python study/board_timing_check.py drain        # the ARM's time per record against the values per record

Needs a direct-method image already running (img_9x16x16_net); never loads one. Results are kept in
study/results/board_timing.json.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import threading
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT)]
from ssafpga import Model, engines as E, net  # noqa: E402

OUT = ROOT / "study" / "results" / "board_timing.json"
VILAR = ROOT / "stage0" / "models" / "vilar_oscillator.net"
IMAGE = 0x55A10910


def keep(name: str, value) -> None:
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    d[name] = dict(value, measured=time.strftime("%Y-%m-%d"))
    OUT.write_text(json.dumps(d, indent=1) + "\n")


def board(p) -> E.Board:
    b = E.Board()
    if b.image_id(p) != IMAGE or not b.probe(p):
        raise SystemExit(f"needs image {IMAGE:08X} running (this script never loads one)")
    return b


def replies(a) -> None:
    p = E.Problem(Model.load(VILAR), 5.0)
    b, link, rows = board(p), net.Link(), {}

    def sample(tag, n, size, busy=None):
        lat, resent = [], 0
        while len(lat) < n and not (busy and not busy.is_alive()):
            q, t = link.retries, time.perf_counter()
            link.read(0, size)
            d = time.perf_counter() - t
            if link.retries == q:
                lat.append(d)
            resent += link.retries - q
        us = np.array(lat) * 1e6
        rows[tag] = dict(requests=len(us), resent=resent, median_us=float(np.median(us)),
                         p99_us=float(np.quantile(us, .99)), max_us=float(us.max()))
        print(f"{tag}: " + ", ".join(f"{k} {v:.0f}" for k, v in rows[tag].items()), flush=True)
    sample("idle", a.n, 1448)
    for tag, job in (("during a long job", lambda: b.run(p, 100_000, 5)),
                     ("PC threads all busy", lambda: E.LaneC().run(p, 24_000, 3, threads=20))):
        th = threading.Thread(target=job)
        th.start()
        time.sleep(.3)
        sample(tag, 10 * a.n, 1448, th)
        th.join()
    keep("replies", rows)


def drain(a) -> None:
    """Networks with about 3 events per trajectory: the lanes always wait for the ARM."""
    rows = []
    with tempfile.TemporaryDirectory() as d:
        for grid in (1, 4):
            for N in (1, 2, 3, 4, 6, 9, 12, 16):
                f = Path(d) / f"n{N}.net"
                f.write_text(f"begin parameters\n 1 k {3 / N}\nend parameters\nbegin species\n"
                             + "".join(f" {i + 1} S{i + 1}() {10 * i}\n" for i in range(N))
                             + "end species\nbegin reactions\n"
                             + "".join(f" {i + 1} 0 {i + 1} k\n" for i in range(N)) + "end reactions\n")
                p = E.Problem(Model.load(f), 1.0, times=[(i + 1) / grid for i in range(grid)])
                b = board(p)
                us = min(c.info["drain_s"] / (c.n * grid) for c in (b.run(p, 108_000, s) for s in range(3))) * 1e6
                rows.append(dict(values=N, grid=grid, us_per_record=us, model_us=1e6 * b.record_s(N, grid > 1)))
                print(f"{N:3d} values, {grid} time(s): {us:.4f} us per record, record_s says {rows[-1]['model_us']:.4f}")
    worst = max(abs(r["us_per_record"] / r["model_us"] - 1) for r in rows)
    print(f"worst difference {100 * worst:.1f} %")
    keep("drain", dict(rows=rows, worst_rel=worst))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(required=True)
    q = sub.add_parser("replies")
    q.set_defaults(fn=replies)
    q.add_argument("-n", type=int, default=100_000, help="idle requests")
    sub.add_parser("drain").set_defaults(fn=drain)
    a = ap.parse_args()
    a.fn(a)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
