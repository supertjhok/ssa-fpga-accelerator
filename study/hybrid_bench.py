"""HRSSA-style hybrid (hybrid.c) against exact RSSA ensembles (netstat) on the benchmark networks.
Accuracy over species with exact mean > 10; work as exact (slow) events and continuous-step costs.
Writes results/hybrid_bench.json."""
import json, sys
import numpy as np
sys.path.insert(0, "study")
import run_netstat, run_hybrid
cases = [("BCR", 1, 1000), ("egfr_net", 10, 1000), ("multistate", 50, 4000)]
settings = [dict(theta=1000, mode="cle", stab=0.01), dict(theta=1000, mode="ode", stab=0.01), dict(theta=100, mode="cle", stab=0.01),
            dict(theta=100, mode="cle", stab=0.05, epsc=0.02)]   # the last: the coarse step that biased the means
out = []
for name, T, n in cases:
    ref = run_netstat.run(name, T, E=n, wmin=0, nsamp=1, seed=101)
    mr, vr = np.array(ref["mean"]), np.array(ref["var"])
    ev = ref["events"] / ref["trajectories"]
    print(f"### {name} T={T}: exact {ev:.4g} events/traj, wall {ref['wall_s']} s", flush=True)
    for s in settings:
        d = run_hybrid.run(name, T, n=n, fmin=100, npart=100, seed=202, **s)
        m, v = np.array(d["mean"]), np.array(d["var"])
        ok = (mr > 10) & (vr > 1)
        z = np.abs(m - mr)[ok] / np.sqrt((vr + np.maximum(v, 0))[ok] / n)
        rv = (v / vr - 1)[ok]
        lo = (mr > 1) & (vr > 0.5) & ~ok                                   # low-copy species (exact by construction?)
        zl = np.abs(m - mr)[lo] / np.sqrt((vr + np.maximum(v, 0))[lo] / n) if lo.any() else np.zeros(1)
        rec = dict(model=name, T=T, n=n, **s, exact_events=ev, slow_events=d["slow_events_per_traj"], event_reduction=ev / max(d["slow_events_per_traj"], 1),
                   steps=d["steps_per_traj"], fast_evals=d["fast_evals_per_traj"], gauss=d["gauss_per_traj"], avg_fast=d["avg_fast_reactions"],
                   exits=d["exits_per_traj"], z_max=float(z.max()), z_rms=float(np.sqrt((z ** 2).mean())), frac_z_gt3=float((z > 3).mean()),
                   var_err_med=float(np.median(np.abs(rv))), var_err_p90=float(np.percentile(np.abs(rv), 90)), var_bias_mean=float(rv.mean()),
                   n_species=int(ok.sum()), lowcopy_species=int(lo.sum()), lowcopy_z_max=float(zl.max()), lowcopy_frac_z_gt3=float((zl > 3).mean()),
                   partitions=d["partitions_per_traj"], bound_rebuilds=d["bound_rebuilds_per_traj"], wall_hybrid=d["wall_s"], wall_exact=ref["wall_s"])
        out.append(rec)
        print(f"{name:10s} theta={s['theta']:<5} {s['mode']} stab={s['stab']:<5} epsc={s.get('epsc', 0.005):<5} slow/traj={rec['slow_events']:9.4g} (x{rec['event_reduction']:6.1f} fewer) "
              f"steps={rec['steps']:8.4g} fast evals={rec['fast_evals']:9.4g} nfast={rec['avg_fast']:7.1f} exits={rec['exits']:8.4g} | z max/rms={rec['z_max']:.1f}/{rec['z_rms']:.2f} "
              f"frac|z|>3={rec['frac_z_gt3']:.3f} var err med/p90={rec['var_err_med']:.3f}/{rec['var_err_p90']:.3f} bias={rec['var_bias_mean']:+.3f} ({rec['n_species']} sp) "
              f"low-copy z max {rec['lowcopy_z_max']:.1f} (>3: {rec['lowcopy_frac_z_gt3']:.3f} of {rec['lowcopy_species']}) wall {rec['wall_hybrid']}s vs {rec['wall_exact']}s", flush=True)
json.dump(out, open("study/results/hybrid_bench.json", "w"), indent=1)
