"""The same requests on the CPU, the GPU and the FPGA: speed, energy, plans, repeatability and promises.

    python study/device_comparison.py direct|array|ddr [--only PART ...]     # one FPGA image family per call
    python study/device_comparison.py list | show

Each family uses the images its engine picks, and loads one if another is running, so check first that nobody
else is using the board. Run on an otherwise quiet PC. Finished cells are kept in
study/results/device_comparison/ (one JSON line per window or job) and skipped on the next call.

Parts
  speed    Identical requests on every engine. Rounds of one window per engine in random order; a window repeats whole
           jobs with new seeds for at least 4 s. Idle power is read before and after every window.
  plans    The supervisor with an empty log and rates frozen after one analysis: its choice at weights 0, 0.5 and 1 and
           every single engine, predicted and measured. A window repeats the request for at least 3 s.
  repeat   The same job (same seed) many times, in blocks of 25 in random order.
  first    The first request of a new process with an empty model cache, the image already running.
  promise  Finishing-time promises: a 16-species network, and a deadline that only a CPU plan can promise.
  check    EGFR at T = 1: 99,000 RSSA trajectories against 99,840 of the array.

Meters: GPP-3323 CH1 (the board's whole 12 V input), RAPL (CPU package), NVML (graphics card). All are kept for every
window, so a board or GPU row also has what the PC used. Model set-up, compilation and image loads are outside the
windows; image loads are kept in loads.jsonl.
"""
from __future__ import annotations

import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
import time
from copy import deepcopy
from pathlib import Path
from statistics import median

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "stage0"), str(ROOT / "stage3"), str(ROOT / "compiler"), str(ROOT / "study")]
from board_energy import CAT, division  # noqa: E402
from energy import Nvml, Rapl  # noqa: E402

from ssafpga import Model, ddr, net, supervise as S, w7  # noqa: E402
from ssafpga import engines as E, promise as P  # noqa: E402
from ssafpga.gpp import GPP3323  # noqa: E402

OUT = ROOT / "study" / "results" / "device_comparison"
THREADS = 20
CPU = (E.RssaCpu, E.JumpCpu)
LONG_S = 60.0                                      # a GPU job or a plan that takes longer gets two windows


class Paged(E.BoardB):
    """Design B on the DRAM-backed image, also for a network that would fit the array."""

    def eligible(self, p):
        if self.paged and self.problem is p:
            return None
        self.width, self.private, self.variant = 1, False, w7.ddr_candidates(p.network.x0, profile=p.ddr_profile)[0]
        self.problem = None
        self.compile(p)
        return None


def cat(name):
    return lambda: Model.load(CAT / f"{name}.net")


def oscillator():
    return Model.load(ROOT / "stage0/models/vilar_oscillator.net")


# family -> name -> (model, T, trajectories per request, engines, rounds)
SPEED = {
    "direct": {"oscillator": (oscillator, 50.0, 100_000, (*CPU, E.DmGpu, E.Board), 5),
               "Multistate": (cat("multistate"), 50.0, 100_000, (*CPU, E.DmGpu, E.Board), 5)},
    "array": {"Multisite": (cat("multisite2"), 1.0, 16_384, (*CPU, E.DmGpu, E.BoardB), 5),
              "EGFR": (cat("egfr_net"), 10.0, 1280, (*CPU, E.DmGpu, E.BoardB), 5)},
    "ddr": {"EGFR, DRAM-backed": (cat("egfr_net"), 10.0, 1280, (Paged,), 3),
            "BCR, 256": (cat("BCR"), 0.1, 256, (*CPU, E.BoardB), 5),
            "BCR, 1024": (cat("BCR"), 0.1, 1024, (*CPU, E.BoardB), 5),
            "FceRI": (cat("fceri_gamma2"), 10.0, 1024, (*CPU, E.BoardB), 5)},
}
PLANS = {
    "direct": {"dividing cell": (division, 8.0, 100_000)},
    "array": {"Multisite": (cat("multisite2"), 1.0, 1280), "EGFR": (cat("egfr_net"), 10.0, 1280)},
    "ddr": {"BCR, 256": (cat("BCR"), 0.1, 256), "BCR, 1024": (cat("BCR"), 0.1, 1024)},
}
# The planner again after its corrections (--group). A: the requests above, which the corrections came from.
# B: requests that no correction used, fixed before any of them ran. Files plans_corrected*.jsonl.
CORRECTED = {
    "A": PLANS,
    "B": {"direct": {"Multistate, T = 20": (cat("multistate"), 20.0, 60_000), "Multistate, 10000": (cat("multistate"), 50.0, 10_000),
                     "oscillator, T = 20": (oscillator, 20.0, 50_000)},
          "array": {"Multisite, T = 3": (cat("multisite2"), 3.0, 4096), "EGFR, T = 3": (cat("egfr_net"), 3.0, 640)},
          "ddr": {"BCR, T = 0.3": (cat("BCR"), 0.3, 512), "FceRI, 256": (cat("fceri_gamma2"), 10.0, 256),
                  "FceRI, T = 5": (cat("fceri_gamma2"), 5.0, 512)}},
    # C: for the price of DRAM-backed networks corrected in 036458d. End times at which FceRI was never run, fixed
    # before any run or plan. Files plans_groupC*.jsonl.
    "C": {"ddr": {"FceRI, T = 3": (cat("fceri_gamma2"), 3.0, 1024), "FceRI, T = 30": (cat("fceri_gamma2"), 30.0, 256)}},
}
# family -> name -> (model, T, n, {engine: jobs})
REPEAT = {
    "array": {"EGFR": (cat("egfr_net"), 1.0, 320, dict(board_b=1000, jump_cpu=1000)),
              "Multisite": (cat("multisite2"), 1.0, 1280, dict(board_b=1000, jump_cpu=1000, dm_gpu=100))},
    "ddr": {"BCR": (cat("BCR"), 0.1, 256, dict(board_b=100))},
}
FIRST = {"array": {"EGFR": ("egfr_net", 10.0, 1280)}, "ddr": {"BCR": ("BCR", 0.1, 256)}}


# ---- files -------------------------------------------------------------------------------------------

def rows(name):
    f = OUT / f"{name}.jsonl"
    return [json.loads(x) for x in f.read_text(encoding="utf-8").splitlines()] if f.exists() else []


def put(file, **row):
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / f"{file}.jsonl").open("a", encoding="utf-8") as f:
        f.write(json.dumps(dict(at=time.strftime("%Y-%m-%dT%H:%M:%S"), revision=REV, **row), default=float) + "\n")


REV = subprocess.run(["git", "-C", str(ROOT), "describe", "--always", "--dirty", "--exclude", "*"], capture_output=True,
                     text=True).stdout.strip()


# ---- board -------------------------------------------------------------------------------------------

_bring_up = net.bring_up


def logged_bring_up(image, link=None, program=True, wait_s=30.0):
    for _ in range(90):                            # the JTAG server of our own last load may linger
        if not E.foreign_board_tools():
            break
        time.sleep(2.0)
    else:
        raise RuntimeError("JTAG tools are running: the board may be in use")
    t0 = time.perf_counter()
    info = _bring_up(image, link, program=program, wait_s=wait_s)
    put("loads", image=Path(image).name, programmed=program, seconds=time.perf_counter() - t0, start_s=info["start_s"])
    print(f"  loaded {Path(image).name} in {time.perf_counter() - t0:.0f} s", flush=True)
    return info


def live():
    x = P.live_board()
    return None if x is None else dict(image_id=f"{x[0]:08X}", server=x[1])


def settle():
    """Until our own last image load's JTAG server is gone: engines refuse the board while one runs."""
    for _ in range(90):
        if not E.foreign_board_tools():
            return
        time.sleep(2.0)
    raise RuntimeError("JTAG tools are running: the board may be in use")


class Waves:
    """The board's own time of every launch of Design B, with the wall time around it."""

    def __init__(self):
        self.seen, a, g = [], w7.run_array, ddr.run_groups

        def array(*x, **k):
            t = time.perf_counter()
            r = a(*x, **k)
            self.seen.append(dict(groups=r[0]["groups"], run_s=r[0]["run_s"], wall_s=time.perf_counter() - t))
            return r

        def groups(*x, **k):
            t = time.perf_counter()
            r = g(*x, **k)
            self.seen.append(dict(groups=len(r), run_s=[q[0]["run_s"] for q in r], wall_s=time.perf_counter() - t))
            return r
        w7.run_array, ddr.run_groups = array, groups

    def take(self):
        out, self.seen = self.seen, []
        return out


# ---- meters ------------------------------------------------------------------------------------------

class Bench:
    def __init__(self):
        self.meters = dict(cpu=Rapl(), gpu=Nvml())
        self.supply = GPP3323()

    def __enter__(self):
        self.supply.__enter__()
        return self

    def __exit__(self, *x):
        self.supply.__exit__(*x)

    def _now(self):
        return time.perf_counter(), {k: m.joules() for k, m in self.meters.items()}

    def rest(self, seconds=3.0):
        time.sleep(1.0)
        t0, a = self._now()
        time.sleep(seconds)
        t1, b = self._now()
        return dict({k: (b[k] - a[k]) / (t1 - t0) for k in a}, board=self.supply.measure(t0, t1, 0)["board_W"])

    def window(self, job, least_s):
        """Whole jobs for at least least_s. job() returns what to keep of it."""
        t0, a = self._now()
        kept = []
        while True:
            kept.append(job())
            if time.perf_counter() - t0 >= least_s:
                break
        t1, b = self._now()
        s = self.supply.measure(t0, t1, 0)
        return kept, dict(seconds=t1 - t0, cpu_J=b["cpu"] - a["cpu"], gpu_J=b["gpu"] - a["gpu"], board_J=s["board_gross_J"],
                          board_samples=s["board_samples"], board_coarse=s["board_coarse"])


def net_J(row, dev, peers=None):
    """Energy above idle. The graphics card stays at about 16 W for seconds after a job, against 3.4 W at rest, so its idle
    is the lowest reading among all windows of the request (peers)."""
    idle = (row["before"][dev] + row["after"][dev]) / 2
    if dev == "gpu":
        idle = min(r[k]["gpu"] for r in (peers or [row]) for k in ("before", "after"))
    return row[f"{dev}_J"] - row["seconds"] * idle


# ---- parts -------------------------------------------------------------------------------------------

def speed(family, only):
    todo = {k: v for k, v in SPEED[family].items() if not only or k in only}
    done = {(r["name"], r["engine"], r["round"]) for r in rows("speed")}
    with Bench() as bench:
        for name, (make, T, n, classes, rounds) in todo.items():
            left = [(c, k) for k in range(rounds) for c in classes if (name, c.name, k) not in done]
            if not left:
                continue
            classes = [c for c in classes if any(x is c for x, _ in left)]
            p = E.Problem(make(), T)
            print(f"== speed: {name}, T = {T:g}, {n} trajectories, {p.M} reactions", flush=True)
            engines, mom = {}, {}
            for c in classes:
                e = c()
                why = e.capable(p) or e.eligible(p)
                if why and e.device == "board":
                    settle()
                    why = e.capable(p) or e.eligible(p)
                if why:
                    print(f"  {e.name} refused: {why}", flush=True)
                    put("speed_refused", name=name, engine=e.name, why=why)
                    continue
                if e.device == "board":
                    settle()
                t0 = time.perf_counter()
                try:
                    e.prepare(p, THREADS)
                    if e.device != "gpu":          # every GPU job is a new process, and 64 trajectories take as long as 1,280
                        e.run(p, min(n, 64), 990, threads=THREADS)            # image, caches, tables, clocks
                except RuntimeError as err:
                    print(f"  {e.name} engine error: {err}", flush=True)
                    put("speed_refused", name=name, engine=e.name, why=f"engine error: {err}")
                    continue
                print(f"  {e.name} ready in {time.perf_counter() - t0:.1f} s", flush=True)
                engines[e.name] = e
            rng, last = random.Random(name), {}
            before = bench.rest()
            for k in range(rounds):
                order = [e for e in engines if (name, e, k) not in done]
                rng.shuffle(order)
                for x in order:
                    if k >= 2 and last.get(x, 0) > LONG_S and x == "dm_gpu":
                        continue
                    e, seed = engines[x], [10_000 * (k + 1)]

                    def job():
                        t0 = time.perf_counter()
                        c = e.run(p, n, seed[0], threads=THREADS)
                        s = time.perf_counter() - t0
                        assert not c.info.get("programmed")
                        seed[0] += 1
                        mom[x] = mom[x].merge(c.mom) if x in mom else c.mom
                        own = c.info.get("drain_s", c.info.get("run_s", c.info.get("sim_wall_s")))
                        return dict(s=s, n=c.n, work=c.work, own_s=own)
                    jobs, w = bench.window(job, 4.0)
                    after = bench.rest()
                    last[x] = max(j["s"] for j in jobs)
                    row = dict(name=name, engine=x, round=k, T=T, requested=n, n=sum(j["n"] for j in jobs), before=before, after=after,
                               jobs=jobs, board=live() if e.device == "board" else None,
                               aggregator=e.aggregator(p) if x == "jump_cpu" else None, **w)
                    put("speed", **row)
                    dev = e.device
                    J = row["board_J"] if dev == "board" else net_J(row, dev)
                    print(f"  round {k} {x:9s} {row['n'] / row['seconds']:10.4g} traj/s {1e3 * J / row['n']:9.4g} mJ/traj, {len(jobs)} jobs "
                          f"in {row['seconds']:.1f} s; idle CPU {after['cpu']:.1f} W", flush=True)
                    before = after
            for x, m in mom.items():
                put("moments", name=name, engine=x, n=float(m.n), mean=[float(f"{v:.8g}") for v in m.mean],
                    var=[float(f"{v:.8g}") for v in m.var])


def frozen(p):
    """The analysis of one request with an empty log, repeated unchanged for every later request."""
    real, kept = S.analyze, []

    def analyze(q, prefs, engines, fixed=False):
        assert q is p
        if not kept:
            kept.append(real(q, prefs, engines, fixed))
        prof, rates, _ = kept[0]
        return deepcopy(prof), deepcopy(rates), {}
    S.analyze = analyze
    return real, kept


def with_board_idle(every, w):
    """The plan of these predictions that is best at weight w when the DRAM-backed image's idle power counts too."""
    def score(q):
        J = q["energy_J"] + (S.BOARD_POWER["ddr"][1] * q["time_s"] if "board_b" in q["engines"] else 0.0)
        return (1 - w) * np.log(q["time_s"]) + w * np.log(J)
    return min(every, key=lambda x: score(every[x]))


def plans(family, only, waves, group=None):
    file, mark = ("plans_groupC" if group == "C" else "plans_corrected", dict(group=group)) if group else ("plans", {})
    todo = {k: v for k, v in (CORRECTED[group] if group else PLANS).get(family, {}).items() if not only or k in only}
    done = {(r["name"], r["plan"], r["round"]) for r in rows(file)}
    with tempfile.TemporaryDirectory() as d, Bench() as bench:
        S.LOG = Path(d) / "log.jsonl"
        for name, (make, T, n) in todo.items():
            if any(r["name"] == name and r.get("complete") for r in rows(file + "_setup")):
                continue
            p = E.Problem(make(), T)
            print(f"== plans: {name}, T = {T:g}, {n} trajectories", flush=True)
            board = E.Board() if family == "direct" else E.BoardB()
            why = board.eligible(p)
            if why:
                settle()
                why = board.eligible(p)
            assert not why, why
            settle()
            board.run(p, 64, 990)                  # loads the image; learns nothing
            E.JumpCpu().prepare(p, THREADS)
            S.LOG.unlink(missing_ok=True)
            settle()
            real, kept = frozen(p)

            def ask(w, seed=1, force=None, plan_only=False):
                S.LOG.unlink(missing_ok=True)
                return S._run(p, S.Preferences(n=n, weight=w, metering="off"), seed, plan_only, True, False, force, board)
            try:
                chosen, singles = {}, {}
                for w in (0.0, 0.5, 1.0):
                    r = ask(w, plan_only=True)
                    chosen[str(w)] = r.plan.label()
                    for q in [r.plan, *r.alternatives]:
                        singles[q.label()] = dict(time_s=q.time_s, energy_J=q.energy_j, engines=q.engines, shares=q.shares)
                prof, rates, _ = kept[0]
                gross = {} if group != "C" else dict(chosen_gross={str(w): with_board_idle(singles, w) for w in (0.0, 0.5, 1.0)})
                labels = list(dict.fromkeys([*chosen.values(), *gross.get("chosen_gross", {}).values(), *(k for k, q in singles.items() if len(q["engines"]) == 1)]))
                put(file + "_setup", **mark, name=name, T=T, n=n, board=live(), chosen=chosen, **gross, every_plan=singles, eligible=prof["eligible"],
                    excluded=prof["excluded"], rates={k: vars(r) for k, r in rates.items()})
                print("  chosen:", chosen, gross, "\n  runs:", labels, "\n  excluded:", prof["excluded"], flush=True)
                devices = {e.name: e.device for e in E.ALL}
                rng, last, before = random.Random(name), {}, bench.rest()
                for k in range(3):
                    rng.shuffle(labels)
                    for lab in labels:
                        if (name, lab, k) in done or (k >= 2 and last.get(lab, 0) > LONG_S) or (k and last.get(lab, 0) > 5 * LONG_S):
                            continue
                        seed = [20_000 * (k + 1)]
                        waves.take()

                        def job():
                            r = ask(0.5, seed[0], lab)
                            seed[0] += 1
                            assert r.plan.label() == lab
                            return dict(wall_s=r.wall_s, n=r.n, setup_s=r.profile["setup_s"], analysis_s=r.profile["analysis_s"],
                                        chunks=[{x: c[x] for x in ("engine", "n", "wall_s", "work", "t") if x in c} for c in r.chunks])
                        jobs, w = bench.window(job, 3.0)
                        after = bench.rest(2.0)
                        q = singles[lab]
                        used = sorted({devices[x] for x in q["engines"]})
                        row = dict(**mark, name=name, plan=lab, round=k, T=T, requested=n, devices=used, predicted_s=q["time_s"],
                                   predicted_J=q["energy_J"], before=before, after=after, jobs=jobs, waves=waves.take(), **w)
                        row["measured_s"] = median(j["wall_s"] for j in jobs)
                        row["measured_J"] = sum(net_J(row, x) for x in used) / len(jobs)
                        last[lab] = row["measured_s"]
                        put(file, **row)
                        print(f"  round {k} {lab:34s} time {q['time_s']:8.3g} -> {row['measured_s']:8.3g} s   energy {q['energy_J']:8.4g} -> "
                              f"{row['measured_J']:8.4g} J  ({len(jobs)} requests in {row['seconds']:.1f} s)", flush=True)
                        before = after
                put(file + "_setup", **mark, name=name, complete=True)
            finally:
                S.analyze = real


def repeat(family, only):
    from ssafpga.cuda_worker import PersistentGpu
    for name, (make, T, n, want) in REPEAT.get(family, {}).items():
        if only and name not in only:
            continue
        p = E.Problem(make(), T)
        count = {x: sum(r["name"] == name and r["engine"] == x and r["rep"] >= 0 for r in rows("repeat")) for x in want}
        blocks = [(x, r) for x, m in want.items() for r in range(count[x], m, 25)]
        if not blocks:
            continue
        random.Random(name).shuffle(blocks)
        engines = {x: dict(board_b=E.BoardB, jump_cpu=E.JumpCpu, dm_gpu=PersistentGpu)[x]() for x in want}
        print(f"== repeat: {name}, T = {T:g}, {n} trajectories, {len(blocks)} blocks", flush=True)
        for e in engines.values():
            why = e.capable(p) or e.eligible(p)
            if why:
                settle()
                why = e.capable(p) or e.eligible(p)
            assert not why, why
            settle()
            e.prepare(p, THREADS)
        t0 = time.perf_counter()
        for k, (x, r0) in enumerate(blocks):
            for r in [-1, *range(r0, min(r0 + 25, want[x]))]:
                t = time.perf_counter()
                c = engines[x].run(p, n, 1, threads=THREADS)
                s = time.perf_counter() - t
                assert not c.info.get("programmed")
                parts = sorted(c.parts, key=lambda q: tuple(q.mean))
                put("repeat", name=name, engine=x, rep=r, block=k, request_s=s, own_s=c.info.get("run_s", c.info.get("sim_wall_s")), n=c.n,
                    work=c.work, result=hash(tuple(float(v) for q in parts for v in (*q.mean, *q.M2))))
            if k % 10 == 9 or k + 1 == len(blocks):
                s = time.perf_counter() - t0
                print(f"  block {k + 1}/{len(blocks)}, {s:.0f} s, about {s / (k + 1) * (len(blocks) - k - 1):.0f} s left", flush=True)
        for x, e in engines.items():
            q = [r for r in rows("repeat") if r["name"] == name and r["engine"] == x and r["rep"] >= 0]
            for key in ("own_s", "request_s"):
                v = np.array([r[key] for r in q])
                print(f"  {x:9s} {key:9s} {len(v)} jobs, median {1e3 * np.median(v):.3f} ms, p99/median {np.quantile(v, .99) / np.median(v):.5f}, "
                      f"range {100 * np.ptp(v) / np.median(v):.4f} %, {len({r['result'] for r in q})} distinct results", flush=True)
        if "dm_gpu" in engines:
            engines["dm_gpu"].close()


FIRST_CODE = """
import json, sys, time
t0 = time.perf_counter()
sys.path[:0] = [sys.argv[1]]
from pathlib import Path
from ssafpga import Model, net, supervise as S, engines as E
t1 = time.perf_counter()
net.bring_up = None
S.LOG = Path(sys.argv[2]) / "log.jsonl"
m = Model.load(sys.argv[3])
out = []
for seed in (1, 2):
    t = time.perf_counter()
    r = S.run(m, float(sys.argv[4]), S.Preferences(n=int(sys.argv[5]), devices=("board",), metering="off"), seed=seed, verbose=False)
    c = r.chunks[0]
    out.append(dict(total_s=time.perf_counter() - t, analysis_s=r.profile["analysis_s"], setup_s=r.profile["setup_s"], wall_s=r.wall_s,
                    plan=r.plan.label(), n=r.n, cache=c["w7"].get("cache"), upload_s=c["w7"].get("upload_s")))
print("@@" + json.dumps(dict(import_s=t1 - t0, process_s=time.perf_counter() - t0, first=out[0], second=out[1])))
"""


def first(family, only):
    for name, (model, T, n) in FIRST.get(family, {}).items():
        if only and name not in only:
            continue
        p = E.Problem(cat(model)(), T)
        b = E.BoardB()
        if b.eligible(p):
            settle()
            assert not b.eligible(p)
        settle()
        b.prepare(p)
        settle()
        print(f"== first request: {name}, T = {T:g}, {n} trajectories", flush=True)
        for k in range(sum(r["name"] == name for r in rows("first")), 5):
            with tempfile.TemporaryDirectory() as d:
                t0 = time.perf_counter()
                r = subprocess.run([sys.executable, "-c", FIRST_CODE, str(ROOT), d, str(CAT / f"{model}.net"), str(T), str(n)],
                                   capture_output=True, text=True, env=dict(os.environ, SSA_MODEL_CACHE=str(Path(d) / "cache")))
                line = next((x for x in r.stdout.splitlines() if x.startswith("@@")), None)
                if line is None:
                    raise RuntimeError(r.stdout[-1500:] + r.stderr[-3000:])
                row = json.loads(line[2:])
            put("first", name=name, rep=k, T=T, n=n, board=live(), process_wall_s=time.perf_counter() - t0, **row)
            print(f"  {k}: first {row['first']['total_s']:.2f} s (analysis {row['first']['analysis_s']:.2f}, set-up {row['first']['setup_s']:.2f}, "
                  f"run {row['first']['wall_s']:.2f}), second {row['second']['total_s']:.2f} s", flush=True)


def no_loads():
    def refuse(*a, **k):
        raise RuntimeError("this test never loads an image")
    net.bring_up = refuse
    E.foreign_board_tools = lambda: []             # takes 0.7 s, and nothing here loads an image


def promise_births(jobs=1000, p99=0.99, per=1000, load=0.45, N=16):
    """N species, each made at a constant rate: event counts within about 1 % of each other, so whole rounds of slots finish
    together and their records queue at the ARM."""
    if any(r["test"] == "births" for r in rows("promise_summary")):
        return
    rate = 9 * 200e6 * E.Board.record_s(N) / load / N
    warm = P.runs_needed(1 - (1 - P.ENGINE_MISS) * (1 - p99)) + 1
    got, t0 = [], time.perf_counter()
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "births16.net"
        f.write_text(f"begin parameters\n 1 k {rate}\nend parameters\nbegin species\n" + "".join(f" {i + 1} S{i + 1}() 0\n" for i in range(N))
                     + "end species\nbegin reactions\n" + "".join(f" {i + 1} 0 {i + 1} k\n" for i in range(N)) + "end reactions\n")
        S.LOG = Path(d) / "runs.jsonl"
        prefs = S.Preferences(n=9 * per, devices=("board",), deadline_s=5.0, deadline_p=p99, metering="off")
        print(f"== promise: {N} births, {N * rate:.0f} events each, {9 * per} trajectories, {warm} runs of history", flush=True)
        with S.Session(Model.load(f), 1.0, prefs) as s:
            for k in range(warm + jobs):
                q = s.run(3_000_000 + k)
                assert [c["engine"] for c in q.chunks] == ["board"]
                if k >= warm:
                    put("promise", test="births", job=k - warm, work=sum(c["work"] for c in q.chunks), **q.promise)
                    got.append(q.promise)
                elif k in (0, warm - 1):
                    print("  " + q.plan.promise.describe(), flush=True)
        times = next(reversed(P._CALCULATED.values()))[0]
    given = [r for r in got if r["time_s"] is not None]
    eng = np.array([r["engine_actual_s"] for r in got])
    out = dict(test="births", species=N, events=N * rate, load=load, n=9 * per, p=p99, jobs=len(got), promised=len(given),
               missed=sum(not r["kept"] for r in given), basis={str(b): sum(r["basis"] == b for r in got) for b in ("calculated", "observed", None)},
               promised_ms=[1e3 * min(r["time_s"] for r in given), 1e3 * max(r["time_s"] for r in given)] if given else None,
               actual_ms=[1e3 * float(np.quantile([r["actual_s"] for r in got], q)) for q in (.5, .99, 1)],
               engine_ms=[1e3 * float(np.quantile(eng, q)) for q in (.5, .99, 1)],
               engine={str(q): dict(promised_ms=1e3 * float(np.quantile(times, q) + P.GUARD_S),
                                    missed=int((eng > np.quantile(times, q) + P.GUARD_S).sum())) for q in (.9, .99, .999)},
               reasons=sorted({r["reason"] for r in got}), seconds=time.perf_counter() - t0, board=live())
    put("promise_summary", **out)
    print(json.dumps(out, indent=1), flush=True)


def promise_cpu(jobs=500, p99=0.99, history=120, n=100_000):
    """The dividing cell with a deadline between what the fastest CPU plan and the next device can promise."""
    if any(r["test"] == "dividing cell" for r in rows("promise_summary")):
        return
    m, T, t0 = division(), 8.0, time.perf_counter()
    with tempfile.TemporaryDirectory() as d:
        S.LOG = Path(d) / "runs.jsonl"
        base = dict(n=n, metering="off")
        r = S.run(m, T, S.Preferences(**base), plan_only=True, verbose=False)
        singles = [q.label() for q in [r.plan, *r.alternatives] if len(q.engines) == 1 and not q.check]
        print(f"== promise: dividing cell, {n} trajectories, history of {history} runs each for {singles}", flush=True)
        seed, order = 4_000_000, [x for x in singles for _ in range(history)]
        random.Random(5).shuffle(order)
        for k, x in enumerate(order):
            q = S.run(m, T, S.Preferences(**base), seed=seed + k, verbose=False, force=x)
            put("promise_history", test="dividing cell", plan=x, wall_s=q.wall_s, seed=seed + k)
        seed += len(order)
        r = S.run(m, T, S.Preferences(**base, deadline_s=60.0, deadline_p=p99), plan_only=True, verbose=False)
        every = {q.label(): dict(time_s=q.promise.time_s, reason=q.promise.reason, engines=q.engines) for q in [r.plan, *r.alternatives]}
        can = sorted((q["time_s"], x) for x, q in every.items() if q["time_s"] is not None)
        devices = {e.name: e.device for e in E.ALL}
        print("  promises:", [(x, round(t, 4)) for t, x in can], flush=True)
        cpu = [t for t, x in can if {devices[e] for e in every[x]["engines"]} == {"cpu"}]
        other = [t for t, x in can if {devices[e] for e in every[x]["engines"]} != {"cpu"}]
        if not cpu or not other or min(cpu) >= min(other):
            put("promise_summary", test="dividing cell", failed="no deadline that only a CPU plan can promise", promises=every)
            print("  no deadline that only a CPU plan can promise", flush=True)
            return
        deadline, got = (min(cpu) * min(other)) ** 0.5, []
        for k in range(jobs):
            q = S.run(m, T, S.Preferences(**base, deadline_s=deadline, deadline_p=p99), seed=seed + k, verbose=False)
            row = dict(plan=q.plan.label(), feasible=q.plan.feasible, **q.promise)
            put("promise", test="dividing cell", job=k, **row)
            got.append(row)
    given = [r for r in got if r["time_s"] is not None and r["feasible"]]
    wall = [r["actual_s"] for r in got]
    out = dict(test="dividing cell", n=n, p=p99, deadline_s=deadline, promises=every, jobs=len(got), promised=len(given),
               missed_promise=sum(not r["kept"] for r in given), missed_deadline=sum(not r["met_deadline"] for r in got),
               missed_deadline_when_promised=sum(not r["met_deadline"] for r in given),
               plans={x: sum(r["plan"] == x for r in got) for x in {r["plan"] for r in got}},
               actual_s=[float(np.quantile(wall, q)) for q in (.5, .99, 1)], seconds=time.perf_counter() - t0, board=live())
    put("promise_summary", **out)
    print(json.dumps({k: v for k, v in out.items() if k != "promises"}, indent=1), flush=True)


def check():
    """The array against RSSA at T = 1, with both ensembles' variances kept."""
    p = E.Problem(cat("egfr_net")(), 1.0)
    b = E.BoardB()
    if b.eligible(p):
        settle()
        assert not b.eligible(p)
    settle()
    b.prepare(p)
    have = {(r["engine"], r["seed"]) for r in rows("check")}
    for e, n, seeds in ((E.RssaCpu(), 33_000, (424242, 7, 99)), (b, 16_640, range(51, 57))):
        for s in seeds:
            if (e.name, s) not in have:
                c = e.run(p, n, s, threads=THREADS)
                put("check", engine=e.name, seed=s, T=1.0, n=float(c.mom.n), events=c.work, mean=list(map(float, c.mom.mean)),
                    var=list(map(float, c.mom.var)), image=c.info.get("image_id"))
    show_check()


def pooled(name, engine, key="engine"):
    q = [r for r in rows(name) if r[key] == engine]
    n = sum(r["n"] for r in q)
    mean = sum(r["n"] * np.array(r["mean"]) for r in q) / n
    var = sum((r["n"] - 1) * np.array(r["var"]) + r["n"] * (np.array(r["mean"]) - mean) ** 2 for r in q) / (n - 1)
    return n, mean, var


def show_check():
    if not rows("check"):
        return
    (n0, m0, v0), (n1, m1, v1) = pooled("check", "rssa_cpu"), pooled("check", "board_b")
    ok = (v0 > 0.5) & (m0 > 1)
    z = (np.abs(m1 - m0) / np.sqrt(np.maximum(v0 / n0 + v1 / n1, 1e-300)))[ok]
    print(f"== check: EGFR, T = 1, array {n1:.0f} against RSSA {n0:.0f}: {ok.sum()} species, worst z {z.max():.2f}, rms {np.sqrt((z ** 2).mean()):.2f}, "
          f"largest variance difference {100 * np.max(np.abs(v1 / np.maximum(v0, 1e-300) - 1)[ok]):.1f} %")


# ---- tables ------------------------------------------------------------------------------------------

def show():
    q = rows("speed")
    for name in dict.fromkeys(r["name"] for r in q):
        print(f"== {name}: device, trajectories/s, mJ per trajectory (board gross, others above idle; range over windows), request s")
        for x in dict.fromkeys(r["engine"] for r in q if r["name"] == name):
            w = [r for r in q if r["name"] == name and r["engine"] == x]
            dev = {e.name: e.device for e in E.ALL}[x]
            peers = [r for r in q if r["name"] == name]
            J = [1e3 * (r["board_J"] if dev == "board" else net_J(r, dev, peers)) / r["n"] for r in w]
            G = [1e3 * r[f"{dev}_J"] / r["n"] for r in w]
            t = [j["s"] for r in w for j in r["jobs"]]
            print(f"  {x:9s} {median(r['n'] / r['seconds'] for r in w):10.4g}  {median(J):9.4g} ({min(J):.4g} to {max(J):.4g}), gross {median(G):.4g}"
                  f"   {median(t):.4g} s   {len(w)} windows")
    mom = rows("moments")
    for name in dict.fromkeys(r["name"] for r in mom):
        eng = list(dict.fromkeys(r["engine"] for r in mom if r["name"] == name))
        for x in eng[1:]:
            a, b = ([r for r in mom if r["name"] == name and r["engine"] == e][-1] for e in (eng[0], x))
            m0, v0, m1, v1 = (np.array(k) for k in (a["mean"], a["var"], b["mean"], b["var"]))
            ok = (v0 > .5) & (m0 > 1)
            if ok.any():
                z = (np.abs(m1 - m0) / np.sqrt(v0 / a["n"] + v1 / b["n"]))[ok]
                print(f"  {name}: {x} against {eng[0]}, worst z {z.max():.1f} of {ok.sum()} species")
    show_plans("plans")
    show_plans("plans_corrected")
    for r in rows("first"):
        print(f"first request, {r['name']}: {r['first']['total_s']:.2f} s, second {r['second']['total_s']:.2f} s")
    for r in rows("loads"):
        print(f"image load: {r['image']} {r['seconds']:.1f} s")
    show_check()


def show_plans(file):
    q = rows(file)
    for name in dict.fromkeys(r["name"] for r in q):
        s = [r for r in rows(file + "_setup") if r["name"] == name and "chosen" in r][-1]
        print(f"== {file}{', group ' + s['group'] if 'group' in s else ''}, {name}: chosen {s['chosen']}")
        for lab in dict.fromkeys(r["plan"] for r in q if r["name"] == name):
            w = [r for r in q if r["name"] == name and r["plan"] == lab]
            peers = [r for r in q if r["name"] == name]
            t = median(r["measured_s"] for r in w)
            j = median(sum(net_J(r, x, peers) for x in r["devices"]) / len(r["jobs"]) for r in w)
            print(f"  {lab:34s} time {w[0]['predicted_s']:8.3g} -> {t:8.3g} s ({t / w[0]['predicted_s']:.2f})   energy "
                  f"{w[0]['predicted_J']:8.4g} -> {j:8.4g} J ({j / w[0]['predicted_J']:.2f})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["direct", "array", "ddr", "show", "list"])
    ap.add_argument("--parts", nargs="+", choices=["speed", "plans", "repeat", "first", "promise", "check"])
    ap.add_argument("--group", choices=list(CORRECTED), help="with --parts plans: the corrected planner's requests")
    ap.add_argument("--only", nargs="+", help="names of requests")
    a = ap.parse_args()
    if a.group and a.parts != ["plans"]:
        ap.error("--group goes with --parts plans")
    if a.what == "show":
        return show()
    if a.what == "list":
        return print(json.dumps({k: {f: [(x, v[1], v[2]) for x, v in d.items()] for f, d in t.items()} for k, t in
                                 dict(speed=SPEED, plans=PLANS, repeat=REPEAT).items()}, indent=1))
    print("revision", REV, "board", live(), flush=True)
    net.bring_up = logged_bring_up
    waves, do = Waves(), lambda x: not a.parts or x in a.parts
    try:
        if do("speed"):
            speed(a.what, a.only)
        if do("plans"):
            plans(a.what, a.only, waves, a.group)
        if do("first"):
            first(a.what, a.only)
        if do("repeat"):
            repeat(a.what, a.only)
        if do("check") and a.what == "array":
            check()
        if do("promise") and a.what == "direct":
            settle()
            E.Board().run(E.Problem(oscillator(), 1.0), 64, 1)                # loads the nine-lane image if needed
            settle()
            no_loads()
            promise_births()
            promise_cpu()
    finally:
        E.JumpCpu.stop()
    print("board now", live())


if __name__ == "__main__":
    main()
