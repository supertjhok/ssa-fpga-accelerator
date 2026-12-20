"""W6, R2 on the board (docs/voxel_lane.md §5): accuracy of the voxel-slot lane on growing lattices.

The lane's integer specification (stage1/ssa_model/voxel.py, bit-exact with the RTL and the board) runs
ensembles of jobs compiled by ssafpga/lane_vx.py: diffusion barriers at equal steps of
tau = integral of (V / V0)^(-2/D), reactions in volume windows. Exact reference: rssa_cpu on the same
expanded IR, whose hop reactions scale as (V / V0)^(-2/D) and bimolecular ones as 1 / V.

Control: the same jobs with the growth left out of the diffusion (barriers equal in t, hop rates as at V0),
to show that the check sees a wrong hop scaling at these ensemble sizes.

Accuracy as study/w6_check.py: |z| of the means over voxel-species with mean > 1 and variance > 0.5, at T;
median relative variance error. Writes study/w6_growth_check.jsonl.

Division (div1e3, div2d): every voxel's counts partitioned binomially at the division, one daughter followed
(the lane's thin pass); the constant-volume twin neither grows nor divides.

Usage: python study/w6_growth_check.py [case ...]      (cases: exp1e3 exp1e5 lin2d div1e3 div2d)
"""
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
for d in (ROOT, ROOT / "study", ROOT / "stage0", ROOT / "compiler", ROOT / "stage1", ROOT / "stage2"):
    if str(d) not in sys.path:
        sys.path.insert(0, str(d))

OUT = ROOT / "study" / "w6_growth_check.jsonl"


def cases():
    """name -> (IR maker taking `grow`, T, spec trajectories, reference trajectories). grow False: the same
    lattice at constant volume, for the splitting's own error."""
    import ir as I
    from sim_voxel import _bind_ir

    def law(kind, rate, grow):
        return I.VolumeLaw(kind, rate) if grow else I.VolumeLaw()

    def dv(spec, grow):
        return spec if grow else None
    return {
        # 4^3, 10^3 copies, V doubles in T = 1 (exponential): the binding slows with 1/V, hops with V^(-2/3)
        "exp1e3": (lambda g: _bind_ir(1024, 1e-3, (4, 4, 4), (16.0, 16.0, 8.0), law("exponential", 0.7, g)), 1.0, 4000, 8000),
        # the same at 10^5 copies (the normal path)
        "exp1e5": (lambda g: _bind_ir(100000, 1e-5, (4, 4, 4), (16.0, 16.0, 8.0), law("exponential", 0.7, g)), 1.0, 1000, 2000),
        # 8 x 8 (D = 2), linear growth V x 3 in T = 0.5, everything starts in voxel 0: the spread is set by
        # the hop rates, which fall as 1/V
        "lin2d": (lambda g: _bind_ir(6400, 4e-3, (8, 8), (8.0, 0.0, 4.0), law("linear", 4.0, g), init="first"), 0.5, 4000, 8000),
        # exp1e3 with division at V = 1.5 (t = 0.579, V -> 0.75): A and B partitioned, C kept (replicated)
        "div1e3": (lambda g: _bind_ir(1024, 1e-3, (4, 4, 4), (16.0, 16.0, 8.0), law("exponential", 0.7, g),
                                      div=dv((1.5, 0.75, [2]), g)), 1.0, 4000, 8000),
        # lin2d dividing twice (V 1 -> 2 at t = 0.25, reset 1; again at 0.5; T = 0.6), every species partitioned
        "div2d": (lambda g: _bind_ir(6400, 4e-3, (8, 8), (8.0, 0.0, 4.0), law("linear", 4.0, g), init="first",
                                     div=dv((2.0, 1.0, []), g)), 0.6, 4000, 8000),
    }


_JOB = None


def compare(ref, c, nref, n, mean_min=1.0):
    """As study/w6_check.py (which runs on import)."""
    import numpy as np
    mr, vr, m, v = ref.mean, ref.var, c.mom.mean, c.mom.var
    ok = (mr > mean_min) & (vr > 0.5)
    z = np.abs(m - mr)[ok] / np.sqrt(vr[ok] / nref + np.maximum(v[ok], 0) / n)
    rv = np.abs(v[ok] / vr[ok] - 1)
    return dict(values=int(ok.sum()), z_max=round(float(z.max()), 2), z_rms=round(float(np.sqrt((z ** 2).mean())), 2),
                var_err_med=round(float(np.median(rv)), 4))


def _init(name, control, grow, levels=0, kdt=0.05):
    global _JOB
    import ssafpga.lane_vx as LV
    if control:                                       # growth left out of the diffusion: tau = t
        LV._g_tau = lambda c, D: ((lambda t: t), (lambda u: u))
    mk, T, _, _ = cases()[name]
    _JOB = (LV.compile_vx(mk(grow), T, k_dt=kdt, levels=levels), T)


def _traj(seed):
    import random
    from ssa_model import diffuse as DF
    from ssa_model import voxel as VX
    from ssa_model.lane_a import LaneConfig
    j, T = _JOB
    rnd = random.Random(seed)
    V, ns = len(j.nbr), len(j.species)
    streams = [(rnd.getrandbits(64) | 1, rnd.getrandbits(64)) for _ in range(V)]
    dr = [[DF.Rng(rnd.getrandbits(64) | 1, rnd.getrandbits(64)) for _ in range(ns)] for _ in range(V)]
    hs = [i for i in range(ns) if j.hop[i]]           # the unit's RNG memory: job v H + r = dr[v][hs[r]]
    H, Hm = len(hs), max([len(hs)] + [len(sp) for sp in j.div_masks])
    jobs = [dr[q // H][hs[q % H]] if q < V * H else DF.Rng(rnd.getrandbits(64) | 1, rnd.getrandbits(64))
            for q in range(V * Hm)]
    recs = VX.simulate(j.cm, LaneConfig(count_bits=17), j.tl, T, [list(x) for x in j.x0], streams, j.nbar, j.nbr,
                       j.hop, j.leave, j.split, dr, kinds=j.kinds, div_masks=j.div_masks, jobs=jobs, thin_t=j.thin,
                       banks=j.banks, extra_leave=j.extra_leave)
    return [c for rs in recs for c in rs[-1].x]          # FINAL counts, voxel-major (the expanded IR's order)


def spec_ensemble(name, n, seed, control=False, grow=True, *, levels=0, kdt=0.05, workers=20, batches=False):
    from ssafpga.moments import Moments
    t0 = time.time()
    with mp.Pool(workers, initializer=_init, initargs=(name, control, grow, levels, kdt)) as pool:
        X = pool.map(_traj, [seed * 1_000_003 + i for i in range(n)], chunksize=max(1, n // 200))
    if batches:
        import numpy as np
        return [Moments.from_samples(x) for x in np.array_split(X, min(n, 32))], time.time() - t0
    return Moments.from_samples(X), time.time() - t0


class _C:                                             # compare() takes a chunk-like object
    def __init__(self, mom):
        self.mom = mom


def main():
    from ssafpga import Model, engines as E
    want = sys.argv[1:] or list(cases())
    for name in want:
        mk, T, n, nref = cases()[name]
        for grow in (True, False):
            m = Model(None, ROOT / f"{name}.net", mk(grow))
            p = E.Problem(m, T)
            t0 = time.time()
            eng = E.RssaCpu()
            if hasattr(eng, "prepare"):
                eng.prepare(p, 20)
            ref = eng.run(p, nref, 51, threads=20).mom
            t_ref = time.time() - t0
            runs = [("lane spec", False)] + ([("control: growth left out of the diffusion", True)] if grow else [])
            rows = []
            for tag, control in runs:
                mom, t_s = spec_ensemble(name, n, 61 + control, control, grow)
                rows.append(dict(run=tag, s=round(t_s, 1), **compare(ref, _C(mom), nref, n)))
            sc = E.SplitCpu()
            if hasattr(sc, "prepare"):
                sc.prepare(p, 20)
            t0 = time.time()
            ch = sc.run(p, n, 71, threads=20)
            rows.append(dict(run="split_cpu (k dt 0.05)", s=round(time.time() - t0, 1), **compare(ref, ch, nref, n)))
            for r in rows:
                row = dict(case=name, volume="growing" if grow else "constant", n=n, nref=nref, T=T,
                           ref_s=round(t_ref, 1), **r)
                print(json.dumps(row), flush=True)
                with OUT.open("a") as f:
                    f.write(json.dumps(row) + "\n")


if __name__ == "__main__":
    main()
