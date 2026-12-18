"""W6 check (docs/work_plan.md): the approximate methods off the CPU, on the study's own harnesses, at the
same accuracy. Writes study/w6_check.jsonl (one row per case and engine).

  split   spatial_bench.py part C: A + B <-> C on 4^3 voxels at 1e3 and 1e5 copies, k dt = 0.05, as an IR
          lattice (compiler/lattice.py). Exact reference: rssa_cpu on the same expanded IR. split_cpu
          (study/hybrid.c MODE 3) against split_gpu (ssa_ir.cu, voxel-parallel); spatial_os.c for the record.
  feat    every IR feature inside the voxels: gene expression on 2^3 voxels with growth and division, a Hill
          law in V, a dose event and an observable, on an output grid; and the same with a state event
          (the GPU's per-trajectory split path). Exact reference: rssa_cpu.
  tau     tauleap_bench.py's models at eps 0.03: tauleap on the IR (hybrid.c MODE 2) against tauleap_gpu
          (the same algorithm in CUDA); exact reference rssa_cpu.

Accuracy as in the benches: |z| of the means against the exact ensemble over values with mean > 1 (tau: > 10)
and variance > 0.5, and the median relative variance error. Speed: compute wall time per trajectory (the
engines' own timers; process start excluded) and the chunk's wall time.

Usage: python study/w6_check.py [split|feat|tau ...]
"""
import json
import sys
import time
from pathlib import Path

if __name__ != "__main__":
    raise SystemExit

ROOT = Path(__file__).resolve().parent.parent
for d in (ROOT, ROOT / "study", ROOT / "stage0", ROOT / "compiler"):
    sys.path.insert(0, str(d))
import numpy as np  # noqa: E402

import bngnet  # noqa: E402
import ir as I  # noqa: E402
import lattice  # noqa: E402
import run_netstat  # noqa: E402
from spatial import Spatial  # noqa: E402
from ssafpga import Model, engines as E  # noqa: E402

OUT = ROOT / "study" / "w6_check.jsonl"
want = set(sys.argv[1:]) or {"split", "feat", "tau"}


def emit(row):
    print(json.dumps(row), flush=True)
    with OUT.open("a") as f:
        f.write(json.dumps(row) + "\n")


def compute_s(c):
    return c.info.get("sim_wall_s") or c.info.get("wall_s") or c.wall_s


def compare(ref, c, nref, n, mean_min=1.0):
    mr, vr, m, v = ref.mean, ref.var, c.mom.mean, c.mom.var
    ok = (mr > mean_min) & (vr > 0.5)
    z = np.abs(m - mr)[ok] / np.sqrt(vr[ok] / nref + np.maximum(v[ok], 0) / n)
    rv = np.abs(v[ok] / vr[ok] - 1)
    return dict(values=int(ok.sum()), z_max=round(float(z.max()), 2), z_rms=round(float(np.sqrt((z ** 2).mean())), 2),
                var_err_med=round(float(np.median(rv)), 4))


def run(case, eng, p, n, seed, ref=None, nref=None, mean_min=1.0, **extra):
    if hasattr(eng, "prepare"):
        eng.prepare(p, 20)
    c = eng.run(p, n, seed, threads=20)
    row = dict(case=case, engine=eng.name, n=n, compute_s=round(compute_s(c), 3), wall_s=round(c.wall_s, 3),
               ms_per_traj=round(1e3 * compute_s(c) / n, 4), **extra)
    for k in ("hops_per_traj", "binomial_draws_per_traj", "leaps", "voxel_parallel", "slow_events_per_traj"):
        if k in c.info:
            row[k] = c.info[k]
    if ref is not None:
        row.update(compare(ref, c, nref, n, mean_min))
    emit(row)
    return c, row


def rx(re, pr, c, name):
    return bngnet.Reaction(reactants=re, products=pr, c=c, k_bng=c, rate_expr=repr(c), name=name)


# ---- split: the spatial_bench lattice --------------------------------------------------------------------
if "split" in want:
    for lev, n0, c_on, nref, n in (("1e3", 1000, 1e-3, 8000, 16000), ("1e5", 100000, 1e-5, 800, 8000)):
        net = bngnet.Network(name=f"bind{n0}", species=["A", "B", "C"], x0=[n0, n0, 0],
                             reactions=[rx({0: 1, 1: 1}, {2: 1}, c_on, "on"), rx({2: 1}, {0: 1, 1: 1}, 1.0, "off")], params={})
        m = Model(None, ROOT / f"bind{n0}.net", lattice.on_lattice(I.from_network(net), (4, 4, 4), {"A": 16.0, "B": 16.0, "C": 8.0}))
        p = E.Problem(m, 1.0)
        case = f"split 4^3 {lev}"
        ref, _ = run(case, E.RssaCpu(), p, nref, 21)
        refm = ref.mom
        for eng, k in ((E.SplitCpu(), n), (E.SplitGpu(), n)):
            run(case, eng, p, k, 24, refm, nref, k_dt=0.05)
        old = E.Problem(Spatial(net), 1.0, E.Lattice(net, (4, 4, 4), {"A": 16.0, "B": 16.0, "C": 8.0}))
        run(case + " (spatial_os.c)", E.SplitCpu(), old, n, 25, refm, nref, k_dt=0.05)

# ---- feat: IR features inside the voxels -----------------------------------------------------------------
if "feat" in want:
    code = [["c", 20.0], ["n", 0], ["*"], ["c", 1.0], ["n", 2], ["c", 30.0], ["V", "cell"], ["*"], ["/"], ["n", 2],
            ["c", 30.0], ["V", "cell"], ["*"], ["/"], ["*"], ["+"], ["/"]]

    def gene(state_event=False):
        rxs = [I.Reaction("tx", {1: 1}, I.Program("rational", code), "cell"),
               I.Reaction("tl", {2: 1}, I.MassAction(5.0, {1: 1}), "cell"),
               I.Reaction("dm", {1: -1}, I.MassAction(1.0, {1: 1}), "cell"),
               I.Reaction("dp", {2: -1}, I.MassAction(0.05, {2: 1}), "cell")]
        comp = I.Compartment("cell", 1.0, I.VolumeLaw("exponential", 0.05), I.Division(2.0, 1.0, keep=[0]))
        ev = [I.Event("dose", {"time": 10.0}, [I.Assignment("species", "2", [["n", 2], ["c", 20.0], ["+"]])])]
        if state_event:     # when the total protein first exceeds 150: degrade all mRNA (in every voxel)
            ev.append(I.Event("clear", {"state": [["n", 2], ["c", 150.0], [">"]]},
                              [I.Assignment("species", "1", [["c", 0.0]])]))
        m = I.ModelIR("gene", ["G", "M", "P"], [2, 0, 0], rxs, ["cell"] * 3, [comp], {}, ev,
                      [I.Observable("Ptot", [["n", 2]])])
        return lattice.on_lattice(m, (2, 2, 2), {"M": 2.0, "P": 1.0}, init={"G": [1, 0, 0, 0, 0, 0, 0, 1]})

    for tag, se in (("growth+division+Hill+dose+observable", False), ("... + state event", True)):
        m = Model(None, ROOT / "gene.net", gene(se))
        p = E.Problem(m, 20.0, times=tuple(2.0 * i for i in range(1, 11)))
        case = f"feat 2^3 {tag}"
        ref, _ = run(case, E.RssaCpu(), p, 16000, 31)
        for eng in (E.SplitCpu(), E.SplitGpu()):
            run(case, eng, p, 16000, 34, ref.mom, 16000, k_dt=0.05)

# ---- tau: tauleap_bench's models ------------------------------------------------------------------------
if "tau" in want:
    for name, T, nref, n_cpu, n_gpu in (("dimerisation_big", 10, 8000, 8000, 32768),
                                        ("isomerisation_big", 5, 4000, 8000, 32768),
                                        ("multistate", 50, 4000, 4000, 16384),
                                        ("multisite2", 10, 2000, 2000, 8192),
                                        ("egfr_net", 10, 400, 800, 4096)):
        m = Model.load(run_netstat.resolve(name))
        p = E.Problem(m, float(T), times=(T / 2, float(T)))      # a grid: both engines on the IR path (hybrid.c MODE 2)
        case = f"tau {name}"
        ref, _ = run(case, E.RssaCpu(), p, nref, 41)
        for eng, k in ((E.TauLeapCpu(), n_cpu), (E.TauLeapGpu(), n_gpu)):
            run(case, eng, p, k, 44, ref.mom, nref, mean_min=10.0, eps=0.03)
