"""Energy at the board's 12 V input for the direct lanes, the five-lane array and the voxel lanes, next to the CPU
and the GPU on the same jobs.

    python study/board_energy.py direct|array|voxel [--only WORKLOAD ...]    -> study/results/board_energy.json
    python study/board_energy.py show

Each group uses one FPGA image. The engine picks it (as the supervisor's engines do) and loads it if another one is
running, so check first that nobody else is using the board. A window repeats whole jobs with new seeds for at
least --window seconds, from the PC's request to the result in Python. Model set-up, Julia's compilation and image
loads are outside. Three windows per engine, fewer once they add up to 12 s.

Every window reads all meters: GPP-3323 CH1 (the board's whole 12 V input), RAPL (CPU package) and NVML (graphics card).
The board is charged everything it draws. The CPU package and the graphics card are also given above their idle power,
the mean of 3 s before and after each engine's windows, since the PC does other things too. The PC's share of a board or GPU job is
not in that device's figure: it is the row's cpu_gross_J.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path
from statistics import median

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "stage0"), str(ROOT / "stage3"), str(ROOT / "compiler")]
from energy import Nvml, Rapl  # noqa: E402

from ssafpga import Model, net, supervise as S  # noqa: E402
from ssafpga import engines as E  # noqa: E402
from ssafpga.gpp import GPP3323  # noqa: E402
from ssafpga.moments import Moments  # noqa: E402

OUT = ROOT / "study" / "results" / "board_energy.json"
CAT = ROOT / "third_party" / "catalyst_models"


def division():
    """2 A <-> B in a cell that doubles every 2 time units and then divides, four generations (R2)."""
    import ir as I
    base = Model.load(ROOT / "third_party/converted/tests/dimerisation.net")
    return Model(None, ROOT / "dimerisation_dividing.net", I.with_growth(I.from_network(base.network), np.log(2) / 2, 2.0))


def lattice(n0):
    from net_vx_check import harness
    return Model(None, ROOT / f"bind{n0}.net", harness(n0))


CPU = (E.RssaCpu, E.JumpCpu)
# group -> workload -> (requirement, model, T, trajectories per job, engines)
WORK = {
    "direct": {
        "oscillator": ("R1", lambda: Model.load(ROOT / "stage0/models/vilar_oscillator.net"), 50.0, 10000,
                       (*CPU, E.DmGpu, E.Board)),
        # large jobs keep every GPU thread busy and hide its start-up
        "oscillator, large job": ("R1", lambda: Model.load(ROOT / "stage0/models/vilar_oscillator.net"), 50.0, 100000,
                                  (E.JumpCpu, E.DmGpu, E.Board)),
        "dividing cell": ("R2", division, 8.0, 100000, (*CPU, E.DmGpu, E.Board)),
        "Hill law, growing cell": ("R2 and R3", lambda: Model.load(ROOT / "study/w3_copasi_models/hill_growing_volume.xml"),
                                   10.0, 100000, (*CPU, E.DmGpu, E.Board)),
    },
    "array": {
        "Multisite": ("R1", lambda: Model.load(CAT / "multisite2.net"), 1.0, 1280, (*CPU, E.DmGpu, E.BoardB)),
        "EGFR": ("R1", lambda: Model.load(CAT / "egfr_net.net"), 10.0, 1280, (*CPU, E.BoardB)),
        # the GPU would need about 12 minutes for one job at T = 10
        "EGFR, T = 1": ("R1", lambda: Model.load(CAT / "egfr_net.net"), 1.0, 1280, (*CPU, E.DmGpu, E.BoardB)),
        "Multisite, large job": ("R1", lambda: Model.load(CAT / "multisite2.net"), 1.0, 40960, (E.JumpCpu, E.DmGpu, E.BoardB)),
        "EGFR, T = 1, large job": ("R1", lambda: Model.load(CAT / "egfr_net.net"), 1.0, 16640, (E.JumpCpu, E.DmGpu, E.BoardB)),
        # the GPU is fastest at 16,384 trajectories and loses speed above (stage0/results/baselines.md)
        "Multisite, GPU's best size": ("R1", lambda: Model.load(CAT / "multisite2.net"), 1.0, 16384, (E.DmGpu,)),
        "EGFR, T = 1, GPU's best size": ("R1", lambda: Model.load(CAT / "egfr_net.net"), 1.0, 16384, (E.DmGpu,)),
    },
    "voxel": {
        "lattice, 10^3 copies": ("R6", lambda: lattice(1000), 1.0, 8000, (E.SplitCpu, E.SplitGpu, E.BoardVx)),
        "lattice, 10^5 copies": ("R6", lambda: lattice(100000), 1.0, 4000, (E.SplitCpu, E.SplitGpu, E.BoardVx)),
        # the board's time grows in proportion to the trajectories, so its figures above hold for these too
        "lattice, 10^3 copies, large job": ("R6", lambda: lattice(1000), 1.0, 65536, (E.SplitGpu,)),
        "lattice, 10^5 copies, large job": ("R6", lambda: lattice(100000), 1.0, 32768, (E.SplitGpu,)),
    },
}


def refusal(e, p):
    return e.capable(p) or e.eligible(p)


def measure(e, p, n, meters, supply, a):
    """Windows of whole jobs on one engine, and the moments of everything it simulated."""
    if hasattr(e, "prepare"):
        e.prepare(p, 20)
    e.run(p, min(n, 64), 990, threads=20)                                 # caches, tables, clocks

    def rest():
        time.sleep(1.0)
        t0, e0 = time.perf_counter(), {k: m.joules() for k, m in meters.items()}
        time.sleep(a.idle)
        t1, e1 = time.perf_counter(), {k: m.joules() for k, m in meters.items()}
        return dict({k: (e1[k] - e0[k]) / (t1 - t0) for k in meters}, board=supply.measure(t0, t1, 0)["board_W"])
    before = rest()
    rows, mom, seed, info = [], [], 1000, {}
    while len(rows) < 3 and sum(r["seconds"] for r in rows) < 12:
        jobs = count = 0
        work = 0.0
        t0, e0 = time.perf_counter(), {k: m.joules() for k, m in meters.items()}
        while True:
            c = e.run(p, n, seed, threads=20)
            jobs, seed, work, count = jobs + 1, seed + 1, work + c.work, count + c.n
            mom.append(c.mom)
            if time.perf_counter() - t0 >= a.window:
                break
        t1, e1 = time.perf_counter(), {k: m.joules() for k, m in meters.items()}
        b = supply.measure(t0, t1, 0)
        assert not b["board_coarse"] and not c.info.get("programmed")
        info = {k: c.info[k] for k in ("image_id", "drain_s", "run_s", "sim_wall_s") if k in c.info}
        s = t1 - t0
        rows.append(dict(jobs=jobs, n=count, work=work, seconds=s, board_gross_J=b["board_gross_J"], board_samples=b["board_samples"],
                         **{f"{k}_gross_J": e1[k] - e0[k] for k in meters}))
    after = rest()
    idle = {k: (before[k] + after[k]) / 2 for k in before}
    for r in rows:
        r.update({f"{k}_net_J": r[f"{k}_gross_J"] - idle[k] * r["seconds"] for k in meters})
    idle.update(before=before, after=after)
    return idle, rows, Moments.merge_all(mom), info


def plans(p_model, T, n, exact):
    """What the supervisor picks for the job with the image now on the board, without history."""
    keep_log, out = S.LOG, {}
    with tempfile.TemporaryDirectory() as d:
        S.LOG = Path(d) / "log.jsonl"
        for w in (0.0, 0.5, 1.0):
            try:
                r = S.run(p_model, T, S.Preferences(n=n, weight=w, accuracy=0.0 if exact else 0.1, metering="off"), plan_only=True,
                          verbose=False)
                out[str(w)] = dict(plan=r.plan.label(), time_s=r.plan.time_s, energy_J=r.plan.energy_j)
            except Exception as x:  # noqa: BLE001  (a planner refusal is a result here)
                out[str(w)] = dict(error=str(x)[:300])
    S.LOG = keep_log
    return out


def group(a):
    data = json.loads(OUT.read_text()) if OUT.exists() else {}
    meters = dict(cpu=Rapl(), gpu=Nvml())
    for _ in range(90):                                       # the JTAG server of our own last image load may linger
        if not E.foreign_board_tools():
            break
        time.sleep(2.0)
    with GPP3323() as supply:
        for name, (req, make, T, n, engines) in WORK[a.group].items():
            if a.only and name not in a.only:
                continue
            m = make()
            p = E.Problem(m, T)
            rec = dict(group=a.group, requirement=req, T=T, n=n, reactions=p.M, species=p.N, engines={})
            if a.plans_only:
                rec, engines = data[name], ()
            print(f"== {name} ({req}), T = {T:g}, {n} trajectories, {p.M} reactions", flush=True)
            for cls in engines:
                e = cls()
                why = refusal(e, p)
                if why:
                    rec["engines"][e.name] = dict(refused=why)
                    print(f"  {e.name:10s} refused: {why}", flush=True)
                    continue
                idle, rows, mom, info = measure(e, p, n, meters, supply, a)
                dev = e.device
                kind = "gross" if dev == "board" else "net"
                per = [r[f"{dev}_{kind}_J"] / r["n"] for r in rows]
                q = dict(device=dev, exact=bool(e.exact), idle_W=idle, windows=rows, info=info,
                         trajectories_per_s=median(r["n"] / r["seconds"] for r in rows), mJ_per_trajectory=1e3 * median(per),
                         mJ_per_trajectory_gross=1e3 * median(r[f"{dev}_gross_J"] / r["n"] for r in rows),
                         busy_W=median(r[f"{dev}_gross_J"] / r["seconds"] for r in rows), work_per_trajectory=rows[0]["work"] / rows[0]["n"])
                if mom.n:
                    q["mean"], q["var"], q["simulated"] = list(map(float, mom.mean)), list(map(float, mom.var)), float(mom.n)
                rec["engines"][e.name] = q
                print(f"  {e.name:10s} {q['trajectories_per_s']:10.4g} traj/s  {q['mJ_per_trajectory']:9.4g} mJ/traj ({kind}; gross "
                      f"{q['mJ_per_trajectory_gross']:.4g})  {q['busy_W']:6.1f} W busy, {idle[dev]:5.1f} W idle, {len(rows)} windows of "
                      f"{rows[0]['seconds']:.1f} s", flush=True)
            if not a.no_plans:
                rec["plans"] = plans(m, T, n, req != "R6")
                print("  plans:", json.dumps(rec["plans"]), flush=True)
            data[name] = rec
            OUT.write_text(json.dumps(data, indent=1, default=float) + "\n", encoding="utf-8")


def show(a):
    for name, r in json.loads(OUT.read_text()).items():
        ev = next((q["work_per_trajectory"] for q in r["engines"].values() if q.get("exact")), None)
        ref = next(q for q in r["engines"].values() if "mean" in q)
        print(f"== {name} ({r['requirement']}), T = {r['T']:g}, {r['n']} trajectories, {r['reactions']} reactions"
              + (f", {ev:.4g} events each" if ev else ""))
        for k, q in r["engines"].items():
            if "refused" in q:
                print(f"  {k:10s} refused: {q['refused']}")
                continue
            m, v = np.array(q["mean"]), np.array(q["var"])
            m0, v0 = np.array(ref["mean"]), np.array(ref["var"])
            ok = (v0 > 0.5) & (m0 > 1)
            z = np.abs(m - m0)[ok] / np.sqrt(v[ok] / q["simulated"] + v0[ok] / ref["simulated"])
            spread = [w[f"{q['device']}_gross_J"] / w["n"] for w in q["windows"]]
            print(f"  {k:10s} {q['trajectories_per_s']:10.4g} traj/s {q['mJ_per_trajectory']:9.4g} mJ/traj"
                  + (f" {1e6 * q['mJ_per_trajectory'] / ev:8.4g} nJ/event {1e-6 * ev * q['trajectories_per_s']:7.4g} M events/s" if ev else "")
                  + f"  busy {q['busy_W']:.1f} W, idle {q['idle_W'][q['device']]:.1f} W, gross spread {100 * (max(spread) / min(spread) - 1):.1f} %"
                  + (f", worst z {z.max():.1f} of {ok.sum()}" if ok.any() and q is not ref else ""))
        for w, x in r.get("plans", {}).items():
            print(f"  weight {w}: {x.get('plan', x.get('error'))}" + (f", predicted {x['time_s']:.3g} s, {x['energy_J']:.4g} J" if "plan" in x else ""))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("group", choices=[*WORK, "show"])
    ap.add_argument("--only", nargs="+")
    ap.add_argument("--window", type=float, default=4.0)
    ap.add_argument("--idle", type=float, default=3.0)
    ap.add_argument("--no-plans", action="store_true")
    ap.add_argument("--plans-only", action="store_true", help="refresh the supervisor's choices, measure nothing")
    a = ap.parse_args()
    (show if a.group == "show" else group)(a)
    if E.Board.link is not None:
        print("board:", E.Board.link.info(), net.serving(E.Board.link))


if __name__ == "__main__":
    main()
