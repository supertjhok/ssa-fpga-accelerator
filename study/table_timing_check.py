"""Is the timing model behind calculated promises right for lanes with rate tables? (ssafpga/promise.py)

    python study/table_timing_check.py            # the board must already run a rate-table image; none is loaded
    python study/table_timing_check.py promise    # are promises for a nonlinear model kept? 1,000 new seeds
    python study/table_timing_check.py speed      # the model "enzymes" on the board, the GPU and the CPU

Refill jobs of nonlinear models over 10G: the ARM's own time against an event queue built from the C copy's
trajectories (every slot runs its own stream, the slot that finishes first takes the lane's next trajectory, one
server folds the records in the order they arrive). Writes study/results/table_timing.json, one entry per image."""
import heapq
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "study"), str(ROOT / "stage1"), str(ROOT / "stage2"), str(ROOT / "compiler")]
import ir as I  # noqa: E402

from ssafpga import engines as E  # noqa: E402
from ssafpga import net  # noqa: E402
from ssafpga.model import Model  # noqa: E402

OUT = ROOT / "study" / "results" / "table_timing.json"


def rpn(text):
    names = {"S": 0, "E": 1, "I": 2}
    return [["n", names[w]] if w in names else [w] if w in "+-*/^" else ["c", float(w)] for w in text.split()]


def problem(name: str, T: float) -> E.Problem:
    ma = I.MassAction
    if name == "repressilator":
        from rational_lane import repressilator
        return E.Problem(repressilator("total"), T)
    if name == "one enzyme":            # one table of one count
        rx = [I.Reaction("in", {0: 1}, ma(2000.0, {}), "c"), I.Reaction("mm", {0: -1, 1: 1}, I.Program("rational", rpn("5000 S * 300 S + /")), "c"),
              I.Reaction("out", {1: -1}, ma(4.0, {1: 1}), "c")]
        ir = I.ModelIR(name, ["S", "P"], [100, 0], rx, ["c", "c"], [I.Compartment("c", 1.0)])
    else:                               # weighted sums, a changing enzyme and two factors
        rx = [I.Reaction("in", {0: 1}, ma(1500.0, {}), "c"), I.Reaction("e-", {1: -1}, ma(0.5, {1: 1}), "c"), I.Reaction("i-", {2: -1}, ma(1.0, {2: 1}), "c"),
              I.Reaction("a", {0: -1, 2: 1}, I.Program("rational", rpn("6 E * S * 120 S + /")), "c"),
              I.Reaction("b", {0: -1}, I.Program("rational", rpn("2000 S * 60 1 I 30 / + * S + /")), "c"),
              I.Reaction("c", {1: 1}, I.Program("rational", rpn("S 300 S + / 1 1 I 90 / 2.5 ^ + / * 400 *")), "c")]
        ir = I.ModelIR(name, ["S", "E", "I"], [300, 20, 40], rx, ["c"] * 3, [I.Compartment("c", 1.0)])
    return E.Problem(Model(None, ROOT / f"{name}.net", ir), T)


def expected(job) -> tuple[float, float]:
    """(until the last slot stops, until the last record is folded) in seconds."""
    import sim_tl
    from ssafpga.lane_w5 import compile_tl
    from ssa_model.lane_a import LaneConfig
    name, T, seed, lanes, per = job
    p, cfg = problem(name, T), LaneConfig(count_bits=17)
    cm, tl, _ = compile_tl(p.ir, p.T, p.times, cfg=cfg, tables=E.rate_tables(p))
    deep = 3 * (per // 64 + 1) + 12
    rows = sim_tl.c_recs(dict(m=cm, tl=tl, T=T, seed=seed, first=0), cfg, [deep] * (64 * lanes), False, 4)
    ev = np.array([int(v[4]) for v in (r.split(None, 5) for r in rows) if v[1] == "0"]).reshape(lanes, 64, deep)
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
    return float(ends[-1]), float((ends + np.arange(len(ends), 0, -1) * E.Board.record_s(len(p.values), True)).max())


def promise(jobs=1000, level=0.99) -> None:
    """Through a supervisor Session with its own log, a new seed for every job. The first jobs only build the history
    of the PC's share. Run it with nothing else on the PC."""
    import tempfile
    import time

    from ssafpga import promise as P, supervise as S
    net.bring_up = None
    E.foreign_board_tools = lambda: []
    link = net.Link()
    image = link.info()["image_id"]
    link.close()
    new = image >> 16 == 0x55A5
    name, T, n = ("enzymes", 4.0, 1024) if new else ("repressilator", 60.0, 512)
    p = problem(name, T)
    if E.Board().image_id(p) != image:
        raise SystemExit("the image for this model is not the loaded one")
    warm = P.runs_needed(1 - (1 - P.ENGINE_MISS) * (1 - level)) + 1       # the Session's first run does not count
    rows, t0 = [], time.perf_counter()
    with tempfile.TemporaryDirectory() as d:
        S.LOG = Path(d) / "runs.jsonl"
        prefs = S.Preferences(n=n, devices=("board",), deadline_s=1.0, deadline_p=level, metering="off")
        with S.Session(p.model, T, prefs) as s:
            for k in range(warm + jobs):
                q = s.run(2_000_000 + k)
                assert [c["engine"] for c in q.chunks] == ["board"] and 0 <= q.n - n < 16     # equal lanes
                if k >= warm:
                    rows.append(q.promise)
            print(q.plan.promise.describe())
        times = next(iter(P._CALCULATED.values()))[0]
    eng, wall = (np.array([r[k] for r in rows]) for k in ("engine_actual_s", "actual_s"))
    given = [r for r in rows if r["time_s"] is not None]
    out = dict(model=name, T=T, trajectories=q.n, jobs=len(rows), level=level, seconds=time.perf_counter() - t0,
               whole_promised=len(given), whole_missed=sum(not r["kept"] for r in given),
               basis={str(b): sum(r["basis"] == b for r in rows) for b in {r["basis"] for r in rows}},
               whole_ms=[1e3 * float(np.quantile(wall, q)) for q in (.5, .99, 1)],
               promised_whole_ms=[1e3 * f(r["time_s"] for r in given) for f in (min, max)] if given else None,
               engine_ms=[1e3 * float(np.quantile(eng, q)) for q in (.5, .99, 1)], engine_missed={}, engine_promised_ms={})
    for q in (.9, .99, .999):
        t = float(np.quantile(times, q)) + P.GUARD_S
        out["engine_missed"][str(q)], out["engine_promised_ms"][str(q)] = int((eng > t).sum()), 1e3 * t
    print(json.dumps(out, indent=1))
    keep = json.loads(OUT.read_text()) if OUT.exists() else {}
    keep.setdefault(f"{image:08X}", {})["promise"] = out
    OUT.write_text(json.dumps(keep, indent=1) + "\n")


def speed(rounds=3) -> None:
    """Whole engine calls, one device at a time. Run it with nothing else on the PC."""
    import time
    net.bring_up = None
    p, out = problem("enzymes", 4.0), {}
    engines = ((E.Board(), 200_004), (E.DmGpu(), 100_000), (E.RssaCpu(), 50_000))
    for e, _ in engines:
        e.run(p, 2000, 1)
    for k in range(rounds):
        for e, n in engines:
            t0 = time.perf_counter()
            c = e.run(p, n, 50 + k)
            wall = time.perf_counter() - t0
            out.setdefault(e.name, []).append(dict(n=c.n, wall_s=wall, traj_per_s=c.n / wall, events_per_s=c.work / wall))
    keep = json.loads(OUT.read_text()) if OUT.exists() else {}
    keep["speed"] = dict(model="enzymes", T=4.0, rounds=out)
    OUT.write_text(json.dumps(keep, indent=1) + "\n")
    for name, rows in out.items():
        print(name, [round(r["traj_per_s"]) for r in rows], f"{np.mean([r['events_per_s'] for r in rows]):.3g} events/s")


def main(seeds=4) -> None:
    net.bring_up = None                                     # an attempt to load an image fails loudly
    E.foreign_board_tools = lambda: []
    link = net.Link()
    info = link.info()
    link.close()
    b, jobs = E.Board(), []
    cases = [("one enzyme", 0.5, 65), ("one enzyme", 0.5, 1000), ("one enzyme", 3.0, 260), ("repressilator", 5.0, 65), ("repressilator", 5.0, 400)]
    if info["image_id"] >> 16 == 0x55A5:
        cases = [("enzymes", 0.6, 65), ("enzymes", 0.6, 1000), ("enzymes", 4.0, 260)]
    for name, T, per in cases:
        p = problem(name, T)
        assert E.one_stop(p) and b.image_id(p) == info["image_id"], f"{name} does not run on the loaded image"
        L = b.lanes(p)
        for seed in range(700, 700 + seeds):
            c = b.run(p, L * per, seed)
            jobs.append((name, (name, T, seed, L, per), per, c.info["drain_s"], c.work / c.n, b.drain_rate(p)))
    with ProcessPoolExecutor(5) as ex:
        want = np.array(list(ex.map(expected, [j[1] for j in jobs])))
    rows = []
    for k in range(0, len(jobs), seeds):
        name, (_, T, _, L, per), _, _, ev, dr = jobs[k]
        t, w = np.array([j[3] for j in jobs[k:k + seeds]]), want[k:k + seeds]
        d = 1e6 * (t - w[:, 1])
        rows.append(dict(model=name, T=T, per_lane=per, events=ev, load=float(np.mean(L * per / w[:, 0]) / dr), ms=1e3 * float(t.mean()),
                         beyond_us=[float(d.min()), float(d.max())]))
        print({k: round(v, 3) if isinstance(v, float) else v for k, v in rows[-1].items()})
    out = json.loads(OUT.read_text()) if OUT.exists() else {}
    out.setdefault(f"{info['image_id']:08X}", {}).update(seeds=seeds, rows=rows)
    OUT.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    {"promise": promise, "speed": speed}.get(" ".join(sys.argv[1:]), main)()
