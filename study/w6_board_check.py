"""W6 exit test, the board's part (docs/work_plan.md W6; supervisor_scope.md S3): the voxel-slot lanes
(engines.BoardVx, image img_vx4x16x16_net) against split_cpu and split_gpu on study/w6_check.py's split
harness (A + B <-> C on 4^3 voxels, 10^3 and 10^5 copies, T = 1, k dt = 0.05, so 320 Strang steps on every
engine), at the same trajectory counts. Exact reference: rssa_cpu on the expanded network.

Per engine: accuracy as w6_check (|z| of the means over values with mean > 1 and variance > 0.5, the median
relative variance error), compute time per trajectory (the engines' own timers: the CPU's and GPU's
simulation wall time, the board's job time on the ARM, set-up excluded), and energy per trajectory:
- split_cpu: CPU package (RAPL), gross and net of the idle package;
- split_gpu: the GPU board (NVML), gross and net of its idle;
- board_vx: the PL rails (UCD90120A, logged by pwrmon1 on ARM core 1 during the job), gross and net of the
  idle PL. The PS rails (ARM, PS DDR) have no meter (whole-board needs the 12 V meter, paper E1).
Each figure is the device's own: no engine is charged for the PC around it.

    python study/w6_board_check.py [--levels 1e3 1e5] [--program]       -> study/w6_board_check.jsonl
"""
import argparse
import json
import sys
import time
from pathlib import Path

if __name__ != "__main__":
    raise SystemExit

ROOT = Path(__file__).resolve().parent.parent
for d in (ROOT, ROOT / "study", ROOT / "stage0", ROOT / "compiler", ROOT / "stage3"):
    sys.path.insert(0, str(d))
import numpy as np  # noqa: E402

import pwr  # noqa: E402
from net_power import PowerLog  # noqa: E402
from net_vx_check import harness  # noqa: E402
from ssafpga import Model, engines as E, net  # noqa: E402
from ssafpga.supervise import _Meter  # noqa: E402

OUT = ROOT / "study" / "w6_board_check.jsonl"
ap = argparse.ArgumentParser()
ap.add_argument("--levels", nargs="+", default=["1e3", "1e5"])
ap.add_argument("--program", action="store_true", help="load the voxel image first")
ap.add_argument("--idle", type=float, default=10.0, help="seconds of idle power before the board's runs")
ap.add_argument("--tag", default="", help="a label written into every row (e.g. the image's version)")
a = ap.parse_args()


def emit(row):
    if a.tag:
        row = dict(row, tag=a.tag)
    print(json.dumps(row), flush=True)
    with OUT.open("a") as f:
        f.write(json.dumps(row) + "\n")


def compare(ref, c, nref, n, mean_min=1.0):
    mr, vr, m, v = ref.mean, ref.var, c.mom.mean, c.mom.var
    ok = (mr > mean_min) & (vr > 0.5)
    z = np.abs(m - mr)[ok] / np.sqrt(vr[ok] / nref + np.maximum(v[ok], 0) / n)
    rv = np.abs(v[ok] / vr[ok] - 1)
    return dict(values=int(ok.sum()), z_max=round(float(z.max()), 2), z_rms=round(float(np.sqrt((z ** 2).mean())), 2),
                var_err_med=round(float(np.median(rv)), 4))


LEVELS = {"1e3": (1000, 8000, 16000), "1e5": (100000, 800, 8000)}
meter = _Meter(idle_s=3.0)
board = E.BoardVx()
log = None
if E.foreign_board_tools():
    raise SystemExit("JTAG tools already running: the board may be in use")
if a.program or not board.probe():
    net.bring_up(board.image, net.Link(), program=True)
    board.probe()
log = PowerLog(20000)
log.start()
pending = []
t_idle0 = time.time()
time.sleep(a.idle)                    # the PL idle (image loaded, lanes stopped), logged from here
for lev in a.levels:
    n0, nref, n = LEVELS[lev]
    m = Model(None, ROOT / f"bind{n0}.net", harness(n0))
    p = E.Problem(m, 1.0)
    case = f"split 4^3 {lev}"
    ref = E.RssaCpu().run(p, nref, 21, threads=20)
    emit(dict(case=case, engine="rssa_cpu", n=nref, ms_per_traj=round(1e3 * (ref.info.get("sim_wall_s") or ref.wall_s) / nref, 4)))
    for eng in (E.SplitCpu(), E.SplitGpu()):
        meter.start()
        c = eng.run(p, n, 24, threads=20)
        en = meter.stop()
        dev = eng.device
        cs = c.info.get("sim_wall_s") or c.info.get("wall_s") or c.wall_s
        emit(dict(case=case, engine=eng.name, n=n, compute_s=round(cs, 3), ms_per_traj=round(1e3 * cs / n, 4),
                  energy_device=f"{dev} ({'RAPL package' if dev == 'cpu' else 'NVML board'})",
                  mJ_per_traj_gross=round(1e3 * en[f"{dev}_gross_J"] / n, 4),
                  mJ_per_traj_net=round(1e3 * en[f"{dev}_net_J"] / n, 4), idle_W=round(en[f"{dev}_idle_W"] or 0, 2),
                  wall_s=round(c.wall_s, 3), **compare(ref.mom, c, nref, n)))
    board.run(p, 4, 7)                                  # the model's set-up (and a warm-up), not measured
    c = board.run(p, n, 24)
    pending.append(dict(case=case, engine="board_vx", n=c.n, compute_s=round(c.info["job_s"], 3),
                        ms_per_traj=round(1e3 * c.info["job_s"] / c.n, 4), wall_s=round(c.wall_s, 3),
                        per_lane=c.info["per_lane"], binomial_draws=c.info["binomial_draws"], events=c.info["events"],
                        **compare(ref.mom, c, nref, c.n), _start=c.info["start_ticks"], _job_s=c.info["job_s"]))
recs, modes, ctl = log.stop()
# power: idle = the log's first a.idle seconds (1 s margins); each board job by its global-timer ticks
t0 = recs[0][0] if recs else 0
idle = pwr.window(recs, modes, t0 + int(1.0 * net.GT_HZ), t0 + int((a.idle - 1.0) * net.GT_HZ))
print("idle PL:", idle.get("total_w"), "W over", idle.get("records"), "records")
for r in pending:
    s0, js = r.pop("_start"), r.pop("_job_s")
    run = pwr.window(recs, modes, s0, s0 + int(js * net.GT_HZ))
    W, Wi = run.get("total_w"), idle.get("total_w")
    r.update(energy_device="board (UCD PL rails)", pl_run_W=W, pl_idle_W=Wi, power_records=run.get("records"),
             mJ_per_traj_gross=round(1e3 * W * js / r["n"], 4) if W else None,
             mJ_per_traj_net=round(1e3 * (W - Wi) * js / r["n"], 4) if W and Wi else None)
    emit(r)
