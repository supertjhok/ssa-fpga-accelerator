"""Volume growth and division in hybrid.c: validation and cost. Writes results/growth_check.json.

1. Birth-death with zero-order production c0*V(t) and decay: the count is exactly Poisson, mean from the ODE
   (halved at each division), so mean and var/mean are checked against theory.
2. Dimerisation 2A <-> B with the bimolecular rate diluted by V(t), with and without division, against an
   independent reference (growth_ref.c: direct method, thinning bounded at the current volume), in exact mode
   and in hybrid mode (theta 500).
3. Cost of growth: candidates, windows and bound rebuilds per trajectory with and without growth.
"""
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_hybrid  # noqa: E402



class Text:
    """A model given as netstat model text, for run_hybrid.run."""
    def __init__(self, text, name):
        self.text, self.name, self.network = text, name, None


def hyb(text, T, n, theta=0, growth=0.0, divide=False, seed=7):
    orig = run_hybrid.export
    run_hybrid.export = lambda m: m.text
    try:
        return run_hybrid.run(Text(text, "inline"), T, n=n, theta=theta, fmin=50, npart=50, growth=growth, divide=divide, seed=seed)
    finally:
        run_hybrid.export = orig


g, T = math.log(2) / 10, 25.0                 # doubling time 10, 2.5 cycles
out = {"growth_rate": g, "T": T, "birth_death": [], "dimer": [], "cost": []}

c0, gam, n = 10.0, 0.5, 40000
bd = "2 1\n0\n10 0 1 0 1\n0.5 1 0 1 1 0 -1\n"


def mu(divide):
    m, t, tb, dt, tdiv = 0.0, 0.0, 0.0, 1e-4, 10.0
    while t < T - 1e-12:
        h = min(dt, T - t)
        m += h * (c0 * math.exp(g * (t + h / 2 - tb)) - gam * m)
        t += h
        if divide and t >= tdiv - 1e-12:
            m, tb, tdiv = m / 2, tdiv, tdiv + 10
    return m


for div in (False, True):
    d, m = hyb(bd, T, n, growth=g, divide=div), mu(div)
    r = dict(divide=div, mean=d["mean"][0], theory=m, z=(d["mean"][0] - m) / math.sqrt(m / n), var_over_mean=d["var"][0] / m,
             se=math.sqrt(2 / n), windows=d["windows_per_traj"], divisions=d["divisions_per_traj"])
    out["birth_death"].append(r)
    print("birth-death", json.dumps(r), flush=True)

ref_exe = HERE / "growth_ref.exe"
for A0, c, k, theta, nn in ((200, 0.02, 1.0, 0, 20000), (4000, 0.001, 1.0, 0, 4000), (4000, 0.001, 1.0, 500, 4000)):
    text = f"2 2\n{A0} 0\n{c} 1 0 2 2 0 -2 1 1\n{k} 1 1 1 2 0 2 1 -1\n"
    for div in (False, True):
        ma, va, mb, vb = map(float, subprocess.run([str(ref_exe), str(A0), str(c), str(k), str(g), str(T), str(nn), str(int(div))],
                                                   capture_output=True, text=True, check=True).stdout.split())
        d = hyb(text, T, nn, theta=theta, growth=g, divide=div)
        r = dict(A0=A0, theta=theta, divide=div, n=nn,
                 zA=(d["mean"][0] - ma) / math.sqrt((va + d["var"][0]) / nn), zB=(d["mean"][1] - mb) / math.sqrt((vb + d["var"][1]) / nn),
                 var_errA=d["var"][0] / va - 1, var_errB=d["var"][1] / vb - 1, var_err_se=math.sqrt(4 / nn),
                 slow_events=d["slow_events_per_traj"], steps=d["steps_per_traj"])
        out["dimer"].append(r)
        print("dimer", json.dumps(r), flush=True)

for name, Tm in (("BCR", 1.0), ("egfr_net", 10.0)):
    for gr in (0.0, math.log(2) / Tm):
        d = run_hybrid.run(name, Tm, n=100, theta=0, growth=gr, seed=5)
        r = dict(model=name, T=Tm, growth=gr, slow_events=d["slow_events_per_traj"], candidates=d["candidates_per_traj"],
                 acceptance=d["slow_events_per_traj"] / d["candidates_per_traj"], windows=d["windows_per_traj"],
                 bound_rebuilds=d["bound_rebuilds_per_traj"], exits=d["exits_per_traj"], wall_s=d["wall_s"])
        out["cost"].append(r)
        print("cost", json.dumps(r), flush=True)

json.dump(out, open(HERE / "results" / "growth_check.json", "w"), indent=1)
