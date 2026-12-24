#!/usr/bin/env python3
"""Timing of the 10G board path: what the network and the ARM add to the lanes' own time.

    python study/board_timing_check.py replies      # UDP reply times: idle, during a long job, PC busy
    python study/board_timing_check.py drain        # the ARM's time per record against the values per record
    python study/board_timing_check.py formula      # the lanes' time against 64 clocks per event, by record load
    python study/board_timing_check.py promise      # 1,000 supervised jobs with a promised finishing time

Needs a direct-method image already running (img_9x16x16_net); never loads one. Results are kept in
study/results/board_timing.json.
"""
from __future__ import annotations

import argparse
import heapq
import json
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT)]
from ssafpga import Model, engines as E, net  # noqa: E402

OUT = ROOT / "study" / "results" / "board_timing.json"
VILAR = ROOT / "stage0" / "models" / "vilar_oscillator.net"
IMAGE = 0x55A10910
OTHERS = [("third_party/RSSALib/test-models/dsmts-001-sbml-l3v1.xml", 50.0),
          ("third_party/converted/tests/telegraph.net", 50.0), ("third_party/converted/tests/dimerisation.net", 5.0)]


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


def lane_times(job) -> tuple[float, float]:
    """(seconds until the last slot stops, until the last record is folded), from an event queue: every slot
    runs trajectories of its own stream (lane_a.exe seq), the slot that finishes first takes the lane's next
    one, and one server folds the records of all lanes in the order they arrive."""
    path, T, seed, lanes, per = job
    p = E.Problem(Model.load(path), T)
    from ssa_model.lane_a import export_text
    from ssafpga import config
    cm, cfg = p.model.compiled(17)
    deep = 3 * (per // 64 + 1) + 12                            # more than any slot will take
    with tempfile.TemporaryDirectory() as d:
        m, c = Path(d) / "m.txt", Path(d) / "c.txt"
        m.write_text(export_text(cm, cfg, p.T))
        c.write_text(" ".join([str(deep)] * (64 * lanes)))
        out = subprocess.run([str(config.lane_exe()), str(m), str(seed), "0", str(64 * lanes), "seq", str(c), "4"],
                             capture_output=True, env=config.tool_env(), check=True).stdout
    ev = np.array([int(x.split(None, 2)[1]) for x in out.splitlines()]).reshape(lanes, 64, deep)
    ends = []
    for lane in ev:
        q, used = [(64 * (int(lane[i, 0]) + 1) + i, i) for i in range(64)], [1] * 64
        heapq.heapify(q)
        for _ in range(per - 64):
            t, i = heapq.heappop(q)
            ends.append(t)
            assert used[i] < deep, "a slot took more trajectories than were prepared"
            heapq.heappush(q, (t + 64 * (int(lane[i, used[i]]) + 1), i))
            used[i] += 1
        ends += [t for t, _ in q]
    ends = np.sort(np.array(ends)) / 200e6
    left = np.arange(len(ends), 0, -1)                         # records still to fold when each one arrives
    return float(ends[-1]), float((ends + left * E.Board.record_s(len(p.values))).max())


def formula(a) -> None:
    """Birth networks of N species with a chosen mean number of events, plus the oscillator."""
    cases, rows = [], []
    with tempfile.TemporaryDirectory() as d:
        for N in (1, 4, 16):
            full = 9 * 200e6 * E.Board.record_s(N)             # events per trajectory at which record rate = drain rate
            for load in (0.3, 0.6, 0.8, 1.0, 2.0):
                f = Path(d) / f"n{N}_{load}.net"
                f.write_text(f"begin parameters\n 1 k {full / load / N}\nend parameters\nbegin species\n"
                             + "".join(f" {i + 1} S{i + 1}() 0\n" for i in range(N))
                             + "end species\nbegin reactions\n"
                             + "".join(f" {i + 1} 0 {i + 1} k\n" for i in range(N)) + "end reactions\n")
                cases += [(f"{N} species", f, 1.0, per) for per in (65, 1000)]
        cases += [("oscillator", VILAR, T, per) for T in (1.0, 5.0) for per in (65, 260)]
        cases += [(Path(m).stem, ROOT / m, T, per) for m, T in OTHERS for per in (65, 1000)]
        jobs = []
        for name, f, T, per in cases:
            p = E.Problem(Model.load(f), T)
            b = board(p)
            for seed in range(300, 300 + a.seeds):
                c = b.run(p, 9 * per, seed)
                jobs.append((name, (f, T, seed, 9, per), per, seed, c.info["drain_s"], c.work / c.n, b.drain_rate(p)))
        with ProcessPoolExecutor(8) as ex:
            want = np.array(list(ex.map(lane_times, [j[1] for j in jobs])))
    print("| Network | Trajectories/lane | Events each | Record rate / drain rate | Board ms | Beyond the lanes, us | Beyond lanes and record queue, us |")
    print("|---" * 7 + "|")
    for k in range(0, len(jobs), a.seeds):
        name, _, per, _, _, ev, dr = jobs[k]
        t, w = np.array([j[4] for j in jobs[k:k + a.seeds]]), want[k:k + a.seeds]
        lanes, queue = 1e6 * (t - w[:, 0]), 1e6 * (t - w[:, 1])
        r = dict(network=name, per_lane=per, events=ev, load=float(np.mean(9 * per / w[:, 0]) / dr), ms=1e3 * float(t.mean()),
                 beyond_lanes_us=[float(lanes.min()), float(lanes.max())],
                 beyond_queue_us=[float(queue.min()), float(queue.max())])
        rows.append(r)
        print(f"| {name} | {per} | {ev:.0f} | {r['load']:.3f} | {r['ms']:.3f} | {lanes.min():.2f}..{lanes.max():.2f} | "
              f"{queue.min():.2f}..{queue.max():.2f} |")
    for lim in (0.75, 1.0, 99):
        q = [r["beyond_queue_us"][1] for r in rows if r["load"] <= lim]
        print(f"load up to {lim:g}: at most {max(q):.2f} us beyond lanes and queue ({len(q)} cases)")
    keep("formula", dict(rows=rows))


def promise(a) -> None:
    """The oscillator at T = 5, the smallest refill job, a new seed every time, through a supervisor Session with
    its own log. The first jobs only build the history of the PC's share."""
    from ssafpga import promise as P, supervise as S
    net.bring_up = None                                        # any attempt to load an image fails loudly
    E.foreign_board_tools = lambda: []                         # takes 0.7 s, and nothing here loads an image
    m = Model.load(VILAR)
    board(E.Problem(m, 5.0))
    warm = P.runs_needed(1 - (1 - P.ENGINE_MISS) * (1 - a.p)) + 1      # the Session's first run does not count
    rows, t0 = [], time.perf_counter()
    with tempfile.TemporaryDirectory() as d:
        S.LOG = Path(d) / "runs.jsonl"
        prefs = S.Preferences(n=585, devices=("board",), deadline_s=a.deadline, deadline_p=a.p, metering="off")
        with S.Session(m, 5.0, prefs) as s:
            for k in range(warm + a.jobs):
                q = s.run(1_000_000 + k)
                assert [c["engine"] for c in q.chunks] == ["board"] and q.n == 585
                if k >= warm:
                    rows.append(q.promise)
                elif k in (0, warm - 1):
                    print(q.plan.promise.describe(), flush=True)
            print(q.plan.promise.describe(), "\n" + "\n".join(q.report().splitlines()[:4]))
        times = next(iter(P._CALCULATED.values()))[0]
        tele = S.run(Model.load(ROOT / OTHERS[1][0]), 50.0, prefs, plan_only=True, verbose=False)
        print("telegraph:", next(x for x in [tele.plan, *tele.alternatives] if x.label() == "board").why)
    eng = np.array([r["engine_actual_s"] for r in rows])
    wall = np.array([r["actual_s"] for r in rows])
    given = [r for r in rows if r["time_s"] is not None]
    out = dict(jobs=len(rows), p=a.p, seconds=time.perf_counter() - t0, whole_promised=len(given),
               whole_missed=sum(not r["kept"] for r in given), basis={b: sum(r["basis"] == b for r in rows) for b in ("calculated", "observed", None)},
               whole_ms=[1e3 * float(np.quantile(wall, q)) for q in (.5, .99, 1)],
               promised_whole_ms=[1e3 * min(r["time_s"] for r in given), 1e3 * max(r["time_s"] for r in given)],
               engine_ms=[1e3 * float(np.quantile(eng, q)) for q in (.5, .99, 1)],
               engine_missed={}, engine_promised_ms={})
    for p in (.9, .99, .999):
        q = float(np.quantile(times, p)) + P.GUARD_S
        out["engine_missed"][str(p)], out["engine_promised_ms"][str(p)] = int((eng > q).sum()), 1e3 * q
    print(json.dumps(out, indent=1))
    out["basis"] = {str(k): v for k, v in out["basis"].items()}
    keep("promise", out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(required=True)
    q = sub.add_parser("replies")
    q.set_defaults(fn=replies)
    q.add_argument("-n", type=int, default=100_000, help="idle requests")
    sub.add_parser("drain").set_defaults(fn=drain)
    q = sub.add_parser("formula")
    q.set_defaults(fn=formula)
    q.add_argument("--seeds", type=int, default=3)
    q = sub.add_parser("promise")
    q.set_defaults(fn=promise)
    q.add_argument("--jobs", type=int, default=1000)
    q.add_argument("--p", type=float, default=0.99)
    q.add_argument("--deadline", type=float, default=1.0)
    a = ap.parse_args()
    a.fn(a)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
