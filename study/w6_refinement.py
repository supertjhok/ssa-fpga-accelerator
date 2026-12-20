"""Compare the voxel lane's integer specification with independent RSSA samples.

    python study/w6_refinement.py --n 512 --nref 2048 --workers 12

Predeclared endpoints are the three terminal counts in the initially loaded
corner of lin2d. Each row uses its own approximate sample and the same reference.
Intervals are simultaneous within a row. This diagnostic cannot certify a
schedule selected by comparing rows. Use fresh seeds for confirmation.
"""
import argparse
import json
import time

from w6_growth_check import ROOT, cases, spec_ensemble


def main():
    from ssafpga import Model, engines as E, supervise as S
    from ssafpga.lane_vx import compile_vx
    from ssafpga.moments import Moments, standardized_bias

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=512)
    parser.add_argument("--nref", type=int, default=2048)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--seed", type=int, default=830)
    parser.add_argument("--levels", type=int, nargs="+", default=[0, 6])
    parser.add_argument("--kdt", type=float, default=.05)
    args = parser.parse_args()
    if min(args.n, args.nref) < 32 or args.workers < 1:
        parser.error("use at least 32 samples per ensemble and one worker")
    make, T, _, _ = cases()["lin2d"]
    p = E.Problem(Model(None, ROOT / "lin2d.net", make(True)), T)
    pref = S.Preferences(order=2, accuracy=.2, outputs=("A@0", "B@0", "C@0"))
    names, idx = S._outputs(p, pref)
    eng = E.RssaCpu()
    eng.prepare(p, args.workers)
    start = time.perf_counter()
    ref = [q.select(idx) for q in eng.run(p, args.nref, args.seed, threads=args.workers).parts]
    ref_s = time.perf_counter() - start
    for i, level in enumerate(args.levels):
        job = compile_vx(p.ir, T, levels=level, k_dt=args.kdt)
        seed = args.seed + 1 + i
        parts, elapsed = spec_ensemble("lin2d", args.n, seed, levels=level, kdt=args.kdt,
                                       workers=args.workers, batches=True)
        ap = [q.select(idx) for q in parts]
        check = S._bias_check(ap, ref, pref, "voxel_spec", p.times)
        gap = standardized_bias(Moments.merge_all(ap), Moments.merge_all(ref))
        print(json.dumps(dict(levels=level, kdt=args.kdt, barriers=job.nbar, outputs=names, seed=seed,
                              reference_seed=args.seed, reference_s=ref_s, spec_s=elapsed,
                              gap={s: gap[s].tolist() for s in pref.stats}, check=check), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
