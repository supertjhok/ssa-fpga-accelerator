"""Compare the voxel lane's integer specification or live board with independent RSSA samples.

    python study/w6_refinement.py --n 512 --nref 2048 --workers 12
    python study/w6_refinement.py --board --n 8192 --nref 16384 --seed 1901 --levels 6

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
    parser.add_argument("--board", action="store_true", help="use a running four-lane banked 10G image")
    args = parser.parse_args()
    if min(args.n, args.nref) < 32 or args.workers < 1:
        parser.error("use at least 32 samples per ensemble and one worker")
    if args.board and args.n % 4:
        parser.error("the four-lane board needs a multiple of four trajectories")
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
        source = "voxel_spec"
        timing = dict(barriers=job.nbar)
        if args.board:
            from ssafpga import net
            board = E.BoardVx(kdt=args.kdt, levels=level)
            if not board.probe(p) or E.Board.link.info()["image_id"] != board.image_id:
                raise RuntimeError("start the banked 10G image first")
            if E.Board.link.words(net.A_STATE, 2)[1] == net.ST_RUNNING:
                raise RuntimeError("the job server is busy")
            start = time.perf_counter()
            board.prepare(p)
            setup_s = time.perf_counter() - start
            chunk = board.run(p, args.n, seed)
            parts = chunk.parts
            if chunk.info["flagged"] or sum(q.n for q in parts) != args.n:
                raise RuntimeError("flagged or incomplete board ensemble")
            source = board.name
            timing = dict(image_id=hex(board.image_id), setup_s=setup_s, **chunk.info)
        else:
            parts, elapsed = spec_ensemble("lin2d", args.n, seed, levels=level, kdt=args.kdt,
                                           workers=args.workers, batches=True)
            timing["spec_s"] = elapsed
        ap = [q.select(idx) for q in parts]
        check = S._bias_check(ap, ref, pref, source, p.times)
        gap = standardized_bias(Moments.merge_all(ap), Moments.merge_all(ref))
        print(json.dumps(dict(levels=level, kdt=args.kdt, outputs=names, seed=seed,
                              reference_seed=args.seed, reference_s=ref_s, **timing,
                              gap={s: gap[s].tolist() for s in pref.stats}, check=check), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
