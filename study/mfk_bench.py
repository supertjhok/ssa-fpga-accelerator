"""MFK against SSA ensembles on the benchmark networks: means, variances, events, count range, cost."""
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, "study")
import run_netstat
from mfk import MFK
from run_netstat import Model, resolve
run_netstat.EXE = Path("study/netstat_new.exe").resolve()
cases = [("multistate", 50, 2000, ["full", "lna", "diag"], "LSODA"),
         ("vilar_oscillator", 1000, 400, ["full", "lna"], "LSODA"),
         ("multisite2", 10, 1000, ["full", "lna", "diag"], "LSODA"),
         ("egfr_net", 10, 200, ["diag", "full"], None)]
out = {}
for name, T, E, modes, meth in cases:
    ssa = run_netstat.run(name, T, E=E, nsamp=20, threads=12)
    mu_s, var_s = np.array(ssa["mean"]), np.array(ssa["var"])
    n = ssa["trajectories"]
    ev_s = ssa["events"] / n
    m = MFK(Model.load(resolve(name)))
    out[name] = {"ssa": {k: ssa[k] for k in ("events", "trajectories", "max_count", "wall_s")}}
    for mode in modes:
        method = meth or ("LSODA" if mode == "diag" else "RK45")
        t0 = time.perf_counter()
        r = m.solve(T, mode, method=method, rtol=1e-5, atol=1e-6)
        sol = r.pop("traj")
        N = m.N
        # count range: max over the solver's time points of mean + 4 sd
        sd = np.sqrt(np.maximum(sol.y[N:] if mode == "diag" else np.stack([np.diag(sol.y[N:, k].reshape(N, N)) for k in range(sol.y.shape[1])], 1), 0))
        top = float(np.max(sol.y[:N] + 4 * sd))
        mu, var = np.array(r["mean"]), np.array(r["var"])
        big = mu_s > 10   # compare species with non-trivial counts
        se = np.sqrt(np.maximum(var_s, 1e-12) / n)
        relm = np.abs(mu - mu_s)[big] / mu_s[big]
        relv = (np.abs(var - var_s) / np.maximum(var_s, 1e-12))[big & (var_s > 1)]
        rec = dict(mode=mode, method=method, ok=r["success"], nfev=r["nfev"], unknowns=r["unknowns"], wall_s=round(r["wall_s"], 2),
                   events=r["events"], events_ratio=r["events"] / ev_s, mean_relerr_med=float(np.median(relm)), mean_relerr_max=float(np.max(relm)),
                   mean_z_max=float(np.max(np.abs(mu - mu_s) / se)), var_relerr_med=float(np.median(relv)) if len(relv) else None,
                   var_relerr_max=float(np.max(relv)) if len(relv) else None, count_top_pred=top, count_max_ssa=ssa["max_count"], n_compared=int(big.sum()))
        out[name][mode] = rec
        print(name, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)
Path("study/results/mfk_bench.json").write_text(json.dumps(out, indent=1))
