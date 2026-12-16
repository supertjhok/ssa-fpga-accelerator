"""Tau-leaping against exact SSA ensembles on the benchmark networks (study/README.md, S2).
For each model: an exact reference (netstat, RSSA), then tauleap at several (eps, stab). Reports mean and
variance error in standard errors, and the work: steps per trajectory against exact events."""
import json, sys
import numpy as np
sys.path.insert(0, "study")
import run_netstat, run_tauleap
cases = [("multistate", 50, 4000), ("multisite2", 10, 2000), ("egfr_net", 10, 400), ("dimerisation_big", 10, 8000), ("isomerisation_big", 5, 4000)]
settings = [(0.03, 0), (0.03, 0.02), (0.1, 0.02), (0.03, 0.1), (0.1, 0.1)]
out = []
for name, T, n in cases:
    ref = run_netstat.run(name, T, E=n, wmin=0, nsamp=1, seed=11)
    mr, vr = np.array(ref["mean"]), np.array(ref["var"])
    ev = ref["events"] / ref["trajectories"]
    for eps, stab in settings:
        d = run_tauleap.run(name, T, eps, n=n, seed=23, stab=stab)
        m, v = np.array(d["mean"]), np.array(d["var"])
        ok = (mr > 10) & (vr > 1)
        se = np.sqrt((vr + v) / n)
        z = np.abs(m - mr)[ok] / se[ok]
        vse = vr * np.sqrt(4 / n)          # sd of the difference of two variance estimates (normal approx.)
        zv = (np.abs(v - vr)[ok] / vse[ok])
        rel_v = np.abs(v / vr - 1)[ok]
        r = dict(model=name, T=T, n=n, eps=eps, stab=stab, events_per_traj=ev, steps_per_traj=d["steps_per_traj"],
                 speedup_steps=ev / d["steps_per_traj"], leap_frac=d["leap_fraction_of_firings"], retries=d["retries"],
                 z_mean_max=float(z.max()), z_mean_rms=float(np.sqrt((z ** 2).mean())), z_var_max=float(zv.max()),
                 var_relerr_max=float(rel_v.max()), var_relerr_med=float(np.median(rel_v)), n_species=int(ok.sum()))
        out.append(r)
        print(f"{name:17s} eps={eps:<4} stab={stab:<4} events/traj={ev:9.4g} steps/traj={r['steps_per_traj']:9.4g} speedup={r['speedup_steps']:7.2f} "
              f"leapfrac={r['leap_frac']:.3f} z_mean max/rms={r['z_mean_max']:.1f}/{r['z_mean_rms']:.2f} var err med/max={r['var_relerr_med']:.3f}/{r['var_relerr_max']:.3f} z_var max={r['z_var_max']:.1f}", flush=True)
json.dump(out, open("study/results/tauleap_bench.json", "w"), indent=1)
