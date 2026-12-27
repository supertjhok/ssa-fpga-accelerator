"""Is the calculated time of timeline jobs right? Growth, division, dosing events, output grids (ssafpga/job_time.py).

    python study/timeline_timing_check.py            # the loaded image only; none is loaded. Writes results/timeline_timing.json
    python study/timeline_timing_check.py promise    # are calculated times kept? 1,000 jobs with new seeds per model

Every job runs on the board and through the calculation with the trajectories that the board's own streams give, so the two
should agree job by job, apart from the ARM's and the network's share."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "study"), str(ROOT / "stage1"), str(ROOT / "stage2"), str(ROOT / "compiler")]
import ir as I  # noqa: E402

from ssafpga import engines as E  # noqa: E402
from ssafpga import job_time as J  # noqa: E402
from ssafpga import net  # noqa: E402
from ssafpga.model import Model  # noqa: E402

OUT = ROOT / "study" / "results" / "timeline_timing.json"


def many(N, mean, T, rate=np.log(2) / 2, divide=True, grid=1, dose=False, sums=False) -> E.Problem:
    """N species, each fed and lost, about `mean` molecules at volume 1; the volume doubles every 2 time units."""
    rx = []
    for i in range(N):
        rx += [I.Reaction(f"in{i}", {i: 1}, I.MassAction(mean / 2, {}, {"V:c": 1.0}), "c"), I.Reaction(f"out{i}", {i: -1}, I.MassAction(0.15, {i: 1}), "c")]
    ev = [I.Event("dose", {"time": 0.7 * T}, [I.Assignment("species", "0", [["n", 0], ["c", 20.0], ["+"]])])] if dose else []
    c = I.Compartment("c", 1.0, I.VolumeLaw("exponential", rate), I.Division(2.0, 1.0) if divide else None) if rate else I.Compartment("c", 1.0)
    ir = I.ModelIR(f"many{N}", [f"S{i}" for i in range(N)], [int(mean)] * N, rx, ["c"] * N, [c], {}, ev)
    if sums:
        ir.observables = [I.Observable("sum", [["n", 0], ["n", 1], ["+"]]), I.Observable("half", [["n", 2], ["c", 0.5], ["*"]])]
    return E.Problem(Model(None, ROOT / f"many{N}.net", ir), T, times=[T * (k + 1) / grid for k in range(grid)])


def enzymes(name, T, grid=5) -> E.Problem:
    from table_timing_check import problem
    return E.Problem(problem(name, T).model, T, times=[T * (k + 1) / grid for k in range(grid)])


def cases(image) -> list:
    from board_energy import division
    from growing_board_check import busy
    from window_error_check import problem
    if image >> 16 == 0x55A5:
        laws = problem("laws dividing").model
        return [("three laws, dividing", E.Problem(laws, 3.0), 65), ("three laws, dividing", E.Problem(laws, 3.0), 1000),
                ("three laws, 3 times", E.Problem(laws, 3.0, times=(1.0, 2.0, 3.0)), 500), ("three laws, growing", E.Problem(problem("laws").model, 3.0), 1000),
                ("enzymes, 5 times", enzymes("enzymes", 4.0), 300)]
    if image >> 16 == 0x55A4:
        return [("repressilator, 5 times", enzymes("repressilator", 5.0), 65), ("repressilator, 5 times", enzymes("repressilator", 5.0), 400), ("one enzyme, 5 times", enzymes("one enzyme", 1.0), 1000),
                ("repressilator, 20 times", enzymes("repressilator", 5.0, 20), 200), ("repressilator, 60 times", enzymes("repressilator", 5.0, 60), 100)]
    if image == 0x55A10520:
        return [(f"{N} species of {mean}, dividing", many(N, mean, 4.5), per) for N, mean, per in ((15, 20, 65), (15, 20, 700), (12, 50, 700), (15, 1000, 130))] + \
            [("15 species, dividing, 4 times", many(15, 20, 4.5, grid=4), 300), ("13 species, growing", many(13, 40, 4.5, divide=False), 1000), ("15 species, dividing, 13 times", many(15, 20, 4.5, grid=13), 100)]
    d = division()
    out = [("dimerisation, dividing", E.Problem(d, 8.0), per) for per in (65, 300, 3000)]
    out += [("one short generation", E.Problem(d, 2.5), 3000), ("busy cell", E.Problem(busy(), 3.0), 65), ("busy cell", E.Problem(busy(), 3.0), 500)]
    for N, mean, per in ((1, 20, 65), (1, 20, 1000), (4, 20, 65), (4, 20, 1000), (4, 4000, 65), (4, 4000, 130), (1, 60000, 65), (2, 20, 65), (2, 20, 1000),
                         (3, 20, 1000), (6, 20, 65), (6, 20, 1000), (8, 20, 1000), (8, 400, 300), (2, 1000, 300), (1, 300, 1000), (1, 2000, 300)):
        out.append((f"{N} species of {mean}, dividing", many(N, mean, 4.5), per))
    out += [("4 species, growing", many(4, 20, 4.5, divide=False), 1000), ("8 species, growing, 3 times", many(8, 20, 4.5, grid=3, divide=False), 500),
            ("4 species, growing", many(4, 20, 4.5, divide=False), 6000), ("4 species, dividing, 5 times", many(4, 20, 4.5, grid=5), 500), ("2 species, dividing, 5 times", many(2, 20, 4.5, grid=5), 500),
            ("4 species, dividing, dose", many(4, 20, 4.5, dose=True), 500)]
    out += [(f"{N} species, fixed volume, dose", many(N, 20, 4.5, rate=0, dose=True), 500) for N in (1, 4, 8)]
    # not used for the fit of job_time.ARM
    out += [("new: 5 species of 700, 2 times", many(5, 700, 7.3, rate=0.5, grid=2), 200), ("new: 7 species of 60", many(7, 60, 3.1, rate=0.9), 700),
            ("new: 3 species of 10, 8 times", many(3, 10, 6.0, rate=0.25, grid=8), 400), ("new: 2 species of 9000", many(2, 9000, 5.0, rate=0.4), 100),
            ("new: 4 species, 2 observables", many(4, 30, 4.0, grid=2, sums=True), 600), ("new: 1 species of 5", many(1, 5, 9.0, rate=0.3), 2000)]
    out += [(f"{N} species, {G} times", many(N, 20, 4.5, rate=0, grid=G), 130) for N, G in ((1, 80), (2, 80), (4, 16), (4, 40), (6, 24), (8, 16), (8, 40))]
    out += [("4 species, dividing, 40 times", many(4, 20, 4.5, grid=40), 100), ("8 species, dividing, 20 times", many(8, 20, 4.5, grid=20), 100)]
    return out


def promise(jobs=1000, level=0.99) -> None:
    """Through a supervisor Session with its own log. The first jobs only build the history of the PC's share."""
    import tempfile
    import time

    from board_energy import division
    from growing_board_check import busy
    from window_error_check import problem
    from ssafpga import promise as P, supervise as S
    net.bring_up = None
    E.foreign_board_tools = lambda: []
    link = net.Link()
    image = link.info()["image_id"]
    link.close()
    todo = [("three laws, dividing", problem("laws dividing").model, 3.0, 1000), ("three laws, growing", problem("laws").model, 3.0, 5000)] if image >> 16 == 0x55A5 else \
        [("dimerisation, dividing", division(), 8.0, 2000), ("busy cell", busy(), 3.0, 585)]
    warm = P.runs_needed(1 - (1 - P.ENGINE_MISS) * (1 - level)) + 1
    for name, model, T, n in todo:
        rows, t0 = [], time.perf_counter()
        P._CALCULATED.clear()
        with tempfile.TemporaryDirectory() as d:
            S.LOG = Path(d) / "runs.jsonl"
            prefs = S.Preferences(accuracy=0.05, order=2, n=n, devices=("board",), deadline_s=1.0, deadline_p=level, metering="off", pilot_s=4.0)
            with S.Session(model, T, prefs) as s:
                assert E.Board().image_id(s._problem) == image
                for k in range(warm + jobs):
                    q = s.run(3_000_000 + k)
                    if k >= warm:
                        rows.append(q.promise)
                print(q.plan.promise.describe())
        eng, wall = (np.array([r[k] for r in rows]) for k in ("engine_actual_s", "actual_s"))
        given = [r for r in rows if r["time_s"] is not None and r["basis"] == "calculated"]
        times = next(iter(P._CALCULATED.values()))[0]
        out = dict(T=T, trajectories=q.n, jobs=len(rows), level=level, seconds=time.perf_counter() - t0, whole_given=len(given),
                   whole_missed=sum(not r["kept"] for r in given), whole_ms=[1e3 * float(np.quantile(wall, x)) for x in (.5, .99, 1)],
                   whole_given_ms=[1e3 * f(r["time_s"] for r in given) for f in (min, max)] if given else None,
                   engine_ms=[1e3 * float(np.quantile(eng, x)) for x in (0, .5, .99, 1)], engine_missed={}, engine_given_ms={})
        for x in (.9, .99, .999):
            t = J.quantile(times, x) + P.GUARD_S
            out["engine_missed"][str(x)], out["engine_given_ms"][str(x)] = int((eng > t).sum()), 1e3 * t
        print(name, json.dumps(out), flush=True)
        keep = json.loads(OUT.read_text()) if OUT.exists() else {}
        keep.setdefault(f"{image:08X}", {}).setdefault("promise", {})[name] = out
        OUT.write_text(json.dumps(keep, indent=1) + "\n")


def main(seeds=2) -> None:
    net.bring_up = None                                     # an attempt to load an image fails loudly
    E.foreign_board_tools = lambda: []
    link = net.Link()
    image = link.info()["image_id"]
    link.close()
    b, todo = E.Board(), []
    for name, p, per in cases(image):
        if (why := b.capable(p)) or b.image_id(p) != image:
            print("skipped:", name, why or f"runs on {b.image_id(p):08X}")
            continue
        L = b.lanes(p)
        for seed in range(500, 500 + seeds):
            c = b.run(p, L * per, seed)
            todo.append((name, p, per, L, seed, c.info["drain_s"], c.info["windows"], c.work / c.n))

    def exact(q):
        name, p, per, L, seed, *_ = q
        return J.turns(p, 64 * L, seed, per=3 * (per // 64 + 1) + 12, threads=4, dseed=seed)
    with ThreadPoolExecutor(4) as ex:
        ts = list(ex.map(exact, todo))
    def compare(k):
        name, p, per, L, *_, win, ev = todo[k]
        obs = [len(o.code) for o in p.ir.observables]
        got = np.array([q[5] for q in todo[k:k + seeds]])
        w = np.array([J.times(t, J.service(t, p.N, obs, kb=J.moments_kb(b, p)), L, per)[0] for t in ts[k:k + seeds]])
        d = got - w[:, 0]
        return dict(model=name, per_lane=per, events=ev, windows=win, pauses=float((ts[k].kind == 2).sum() / len(ts[k])),
                    load=float((w[:, 2] / w[:, 0]).mean()), ms=1e3 * float(got.mean()), beyond_us=[1e6 * float(d.min()), 1e6 * float(d.max())],
                    beyond_arm=float((d / w[:, 2]).max()))      # job_time.ARM_GUARD must cover this
    with ThreadPoolExecutor(4) as ex:
        rows = list(ex.map(compare, range(0, len(todo), seeds)))
    for r in rows:
        lo, hi = r["beyond_us"]
        print(f"{r['model']:32s} {r['per_lane']:5d}/lane {r['events']:9.1f} ev {r['windows']:4d} win {r['pauses']:4.1f} pauses  ARM busy {r['load']:.2f}  "
              f"{r['ms']:9.3f} ms  beyond {lo:8.1f} .. {hi:8.1f} us ({100 * r['beyond_arm']:.1f} % of the ARM's work)")
    print(f"largest: {100 * max(r['beyond_arm'] for r in rows if r['pauses'] or r['load'] > .5):.1f} %")
    out = json.loads(OUT.read_text()) if OUT.exists() else {}
    out.setdefault(f"{image:08X}", {}).update(seeds=seeds, rows=rows)
    OUT.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    promise() if sys.argv[1:] == ["promise"] else main()
