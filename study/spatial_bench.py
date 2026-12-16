"""Spatial study measurements (study/spatial.md). Writes results/spatial_bench.json.

A. Multi-compartment: nucleus/cytoplasm gene expression (two_stage split over 2 compartments, mRNA export),
   exact RSSA (netstat) against MFK (exact for this linear network).
B. Lattice scaling: reversible binding A + B <-> C in a 1 um cube, D = 1 um^2/s (C: 0.5), on 1, 2^3, 4^3, 8^3
   voxels, at two copy levels (1e3 and 1e5 of A and B). Exact RSSA: events, diffusion share, RSSA acceptance
   and bound updates, count width, flux-pair net share; and the network size against a Design A lane.
C. Methods on the 4^3 lattice at both copy levels: exact RSSA, hybrid (CLE for abundant voxel-species),
   tau-leap, operator splitting (k dt = 0.05): cost and accuracy against the exact ensemble.
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, "study"); sys.path.insert(0, "stage0")
os.environ["NETSTAT_FIRES"] = "1"
import bngnet  # noqa: E402
import run_hybrid  # noqa: E402
import run_netstat  # noqa: E402
import run_tauleap  # noqa: E402
from mfk import MFK  # noqa: E402
from spatial import Spatial, compartmentalize, is_diffusion, run_os  # noqa: E402

out = {}


def rx(re, pr, c, name=""):
    return bngnet.Reaction(reactants=re, products=pr, c=c, k_bng=c, rate_expr=repr(c), name=name)


def binding(n0, c_on):
    return bngnet.Network(name=f"bind{n0}", species=["A", "B", "C"], x0=[n0, n0, 0],
                          reactions=[rx({0: 1, 1: 1}, {2: 1}, c_on, "on"), rx({2: 1}, {0: 1, 1: 1}, 1.0, "off")], params={})


def net_stats(net):
    M, N = len(net.reactions), len(net.species)
    return dict(M=M, N=N, hops=sum(is_diffusion(r) for r in net.reactions), fits_design_a=bool(M <= 32 and N <= 16))


def exact(net, T, E, seed=11, nwin=0):
    t0 = time.time()
    d = run_netstat.run(Spatial(net), T, E=E, wmin=0, nsamp=1, seed=seed, nwin=nwin)
    f = np.array(d["fires"], dtype=float)
    hop = np.array([is_diffusion(r) for r in net.reactions])
    d["diffusion_share"] = float(f[hop].sum() / max(f.sum(), 1))
    d["events_per_traj"] = d["events"] / d["trajectories"]
    d["wall_total"] = time.time() - t0
    return d


# ---- A. multi-compartment -------------------------------------------------------------------------------------
base = run_netstat.Model.load(run_netstat.resolve("two_stage")).network      # 0: ->M 10, 1: M-> 1, 2: M->M+P 4, 3: P-> 0.2
nc = compartmentalize(base, (2,), hop={}, init={"M()": [0, 0], "P()": [0, 0]}, where={0: [0], 1: [1], 2: [1], 3: [1]},
                      scale_volume=False, moves=[("M()", 0, 1, 2.0)], name="two_stage_nuc_cyt")
T = 50
d = exact(nc, T, E=20000)
e = MFK(Spatial(nc)).solve(T, "full")
mu, var, me, ve = map(np.array, (d["mean"], d["var"], e["mean"], e["var"]))
ok = ve > 0
out["multicompartment"] = dict(**net_stats(nc), species=nc.species, T=T, n=20000, exact_mean=mu.tolist(), exact_var=var.tolist(),
                               mfk_mean=me.tolist(), mfk_var=ve.tolist(), z=((mu - me)[ok] / np.sqrt(ve[ok] / 20000)).tolist(),
                               var_ratio=(var[ok] / ve[ok]).tolist(), events_per_traj=d["events_per_traj"],
                               transport_share=d["diffusion_share"], mfk_wall_s=e["wall_s"])
print("A", json.dumps({k: v for k, v in out["multicompartment"].items() if k not in ("species",)}), flush=True)

# ---- B. lattice scaling ---------------------------------------------------------------------------------------
levels = {"1e3": (1000, 1e-3), "1e5": (100000, 1e-5)}     # c_on scaled so the equilibrium bound fraction is the same
D = {"A": 1.0, "B": 1.0, "C": 0.5}
rows = []
for lev, (n0, c_on) in levels.items():
    for n in (1, 2, 4, 8):
        shape = (n, n, n) if n > 1 else (1,)
        hop = {s: D[s] * n * n for s in D} if n > 1 else {}       # k = D / h^2, h = 1/n um
        net = compartmentalize(binding(n0, c_on), shape, hop)
        T = 1.0
        est = (n0 * 1.6) * 6 * n * n * T + 1                         # rough hops per trajectory
        E = int(max(4, min(200, 3e8 / est)))
        d = exact(net, T, E, nwin=100)
        r = dict(level=lev, voxels=n ** 3, **net_stats(net), T=T, E=E, events_per_traj=d["events_per_traj"],
                 diffusion_share=d["diffusion_share"], acceptance=d["acceptance"], bound_updates_per_event=d["bound_updates_per_event"],
                 exits_per_event=d["exits_per_event"], count_bits=d["count_bits"], net_event_share=d.get("net_event_share"),
                 pair_event_share=d.get("pair_event_share"), wall_s=d["wall_s"], events_per_s=d["events"] / max(d["wall_s"], 1e-9))
        rows.append(r)
        print("B", json.dumps(r), flush=True)
out["lattice"] = rows

# ---- C. methods on the 4^3 lattice --------------------------------------------------------------------------
# Wall times are for the n trajectories of each row on 20 threads; compare per trajectory (wall_per_traj_ms).
meth = []


def add(r):
    r["wall_per_traj_ms"] = 1e3 * r["wall_s"] / r["n"] if r.get("wall_s") is not None else None
    meth.append(r)
    print("C", json.dumps(r), flush=True)


for lev, (n0, c_on), E, nh in (("1e3", levels["1e3"], 2000, 2000), ("1e5", levels["1e5"], 400, 50)):
    n = 4
    shape = (n, n, n)
    hop = {s: D[s] * n * n for s in D}
    b = binding(n0, c_on)
    net = compartmentalize(b, shape, hop)
    T = 1.0
    ref = exact(net, T, E, seed=21)
    mr, vr = np.array(ref["mean"]), np.array(ref["var"])
    ok = (mr > 1) & (vr > 0.5)

    def acc(m, v, k):
        m, v = np.array(m), np.array(v)
        z = np.abs(m - mr)[ok] / np.sqrt(vr[ok] / E + np.maximum(v, 0)[ok] / k)
        rv = (v / vr - 1)[ok]
        return dict(z_max=float(z.max()), z_rms=float(np.sqrt((z ** 2).mean())), var_err_med=float(np.median(np.abs(rv))),
                    var_bias=float(rv.mean()))

    add(dict(level=lev, method="exact RSSA", events=ref["events_per_traj"], wall_s=ref["wall_s"], n=E,
             bound_updates_per_event=ref["bound_updates_per_event"], acceptance=ref["acceptance"]))
    th = 30 if lev == "1e3" else 100
    h = run_hybrid.run(Spatial(net), T, n=nh, theta=th, fmin=100, npart=50, mode="cle", seed=22)
    add(dict(level=lev, method=f"hybrid CLE theta={th}", events=h["slow_events_per_traj"], steps=h["steps_per_traj"],
             fast_evals=h["fast_evals_per_traj"], avg_fast=h["avg_fast_reactions"], wall_s=h["wall_s"], n=nh,
             **acc(h["mean"], h["var"], nh)))
    if lev == "1e5":   # recorded from the first run, stopped by hand: not re-run
        meth.append(dict(level=lev, method="hybrid CLE theta=1000", note="stopped after 14 min for 400 trajectories: ~970 A per "
                         "voxel sits at theta, so the fast set flickers and each of ~1.2e7 candidates per trajectory forces a step"))
    t = run_tauleap.run(Spatial(net), T, 0.03, n=E, seed=23)
    add(dict(level=lev, method="tau-leap eps=0.03", steps=t["steps_per_traj"], firings=t["firings"] / E,
             leap_fraction=t.get("leap_fraction_of_firings"), wall_s=t["wall_s"], n=E, **acc(t["mean"], t["var"], E)))
    for kdt in (0.2, 0.05, 0.01):
        dt = kdt / (D["A"] * n * n)
        o = run_os(b, shape, hop, T, dt, n=E, seed=24)
        add(dict(level=lev, method=f"op-split k*dt={kdt}", reaction_events=o["reaction_events_per_traj"], hops=o["hops_per_traj"],
                 draws=o["binomial_draws_per_traj"], normal_approx=o["normal_approx_draws"], wall_s=o["wall_s"], n=E,
                 **acc(o["mean"], o["var"], E)))
out["methods_4x4x4"] = meth

# ---- D. operator splitting with a point source: 8 voxels in a line, birth in voxel 0, against MFK (exact here) --
bdn = run_netstat.Model.load(run_netstat.resolve("birth_death")).network
birth = [j for j, r in enumerate(bdn.reactions) if not r.reactants][0]
sh, hp = (8,), {bdn.species[0]: 1.0}
e = MFK(Spatial(compartmentalize(bdn, sh, hp, init="first", where={birth: [0]}))).solve(200, "full")
idx = [v * len(bdn.species) for v in range(8)]
me, ve = np.array(e["mean"])[idx], np.array(e["var"])[idx]
rows = []
for kdt in (1.0, 0.5, 0.2, 0.05, 0.01):
    o = run_os(bdn, sh, hp, 200, kdt, n=20000, init="first", where={birth: [0]}, seed=5)
    mu, var = np.array(o["mean"])[idx], np.array(o["var"])[idx]
    r = dict(k_dt=kdt, z=((mu - me) / np.sqrt(ve / 20000)).round(2).tolist(), var_ratio=(var / ve).round(3).tolist(),
             reaction_events=o["reaction_events_per_traj"], hops=o["hops_per_traj"], draws=o["binomial_draws_per_traj"])
    rows.append(r)
    print("D", json.dumps(r), flush=True)
out["opsplit_source"] = rows
json.dump(out, open("study/results/spatial_bench.json", "w"), indent=1)
