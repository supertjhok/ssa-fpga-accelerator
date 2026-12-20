"""Check ensembles on the voxel-slot lanes (ssajob.c op 11, ssafpga/board_vx.py) over the 10G path.

    python stage3/net_vx_check.py --image stage3/build/img_vx4x16x16_net [--program] \
        [--cases bind1e3 divide growlin] [--ntraj 3] [--ntraj-mom 24]

Per case, every voxel lane on the case's lattice (lane l: trajectories l n .. l n + n - 1):
- copy (mode 0), --ntraj trajectories per lane: every GRID and FINAL record of every slot of every
  trajectory (kind, index, time, statistics, counts) must equal stage1/ssa_model/voxel.py's with the
  same streams (seeded at a lane's first trajectory, the slots' and the jobs' carried on after), and every
  trajectory must show its barriers and no error;
- moments (mode 2), --ntraj-mom per lane: check the same lane and slot completion counts, zero flags,
  the exact event total and finite moments within 1e-9 of the reference after scaling by max(1, |reference|).
Use --json PATH to save the image, server version, seed and per-case results.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
for _p in (ROOT, ROOT / "stage0", ROOT / "compiler", ROOT / "stage2", ROOT / "stage1"):
    sys.path.insert(0, str(_p))
import host  # noqa: E402
from ssa_model.lane_a import LaneConfig  # noqa: E402

from ssafpga import board_vx as B, net  # noqa: E402
from ssafpga.lane_vx import compile_vx  # noqa: E402

SEED = 0x5EED_0001


def harness(n0: int):
    """study/w6_check.py's split harness: A + B <-> C on 4^3 voxels."""
    import bngnet
    import ir as I
    import lattice

    def rx(re, pr, c, name):
        return bngnet.Reaction(reactants=re, products=pr, c=c, k_bng=c, rate_expr=repr(c), name=name)
    nw = bngnet.Network(name=f"bind{n0}", species=["A", "B", "C"], x0=[n0, n0, 0],
                        reactions=[rx({0: 1, 1: 1}, {2: 1}, 1.0 / n0, "on"), rx({2: 1}, {0: 1, 1: 1}, 1.0, "off")],
                        params={})
    return lattice.on_lattice(I.from_network(nw), (4, 4, 4), {"A": 16.0, "B": 16.0, "C": 8.0})


def case(name: str):
    """(job, cfg) of a case: the harness (bind1e3, bind1e5) or stage2/sim_voxel.py's IR cases."""
    cfg = LaneConfig(count_bits=17)
    if name.startswith("bind"):
        return compile_vx(harness(int(float(name[4:]))), 1.0, None, k_dt=0.05, cfg=cfg), cfg
    from sim_voxel import IR_CASES
    mk, T, kdt, times, *dp = IR_CASES[name]
    return compile_vx(mk(), T, times, k_dt=kdt, cfg=cfg, div_pass=dp[0] if dp else 4,
                      levels=dp[1] if len(dp) > 1 else 0), cfg


def _ref(args):
    name, ntraj, seed, first = args
    job, cfg = case(name)
    return [[[(r.kind, r.k, r.t, tuple(r.x), tuple(r.stats), bool(r.absorbed)) for r in rs] for rs in tr]
            for tr in B.reference(job, cfg, ntraj, seed, first)]


def parse(words: list[int], nw: int):
    recs, lanes, counts, i = [], {}, {}, 0
    while i < len(words):
        tag = words[i]
        if tag == 0x51:
            recs.append((words[i + 1], words[i + 2:i + 2 + nw]))
            i += 2 + nw
        elif tag == 0x56:
            lanes[words[i + 1]] = words[i + 2:i + 8]
            i += 8
        elif tag == 0x43:
            counts[words[i + 1]] = words[i + 2:i + 66]
            i += 66
        else:
            raise ValueError(f"bad output tag {tag:#x} at word {i}")
    return recs, lanes, counts


def complete(lanes, counts, L, n):
    """Check barrier/error status and the FINAL count on every slot of every lane."""
    return (set(lanes) == set(counts) == set(range(L))
            and all(lanes[l][:2] == [n, 0] and counts[l] == [n] * B.K for l in range(L)))


def decode(w, g: host.Geometry, ns: int):
    slot, absorbed, kind, k = w[0] & 0x3F, (w[0] >> 8) & 1, (w[0] >> 9) & 3, w[0] >> 16
    xv = sum(v << (32 * i) for i, v in enumerate(w[1:1 + g.nxw]))
    x = tuple((xv >> (g.CB * i)) & ((1 << g.CB) - 1) for i in range(ns))
    t = w[1 + g.nxw] | (w[2 + g.nxw] << 32)
    sv = sum(v << (32 * i) for i, v in enumerate(w[3 + g.nxw:9 + g.nxw]))
    st = (sv & (2**40 - 1), (sv >> 40) & (2**32 - 1), (sv >> 72) & (2**32 - 1), (sv >> 104) & 0xFFFF,
          (sv >> 120) & 0xFFFF, (sv >> 136) & (2**32 - 1))
    return slot, (kind, k, t, x, st, bool(absorbed))


def setup(link, job, g, cfg, L, used):
    t0 = time.perf_counter()
    for piece in B.pieces(net.encode, B.setup_program(job, g, cfg, L, used).ops, net.PROG_MAX_W):
        r = net.run_job(link, piece, timeout=600.0)
        if r.status != net.ST_DONE:
            raise SystemExit(f"setup job failed: error {r.err}")
    return time.perf_counter() - t0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--image", type=Path)
    ap.add_argument("--program", action="store_true", help="load the image and start the job server first")
    ap.add_argument("--cases", nargs="+", default=["bind1e3", "divide", "growlin"])
    ap.add_argument("--lanes", type=int, default=4)
    ap.add_argument("--ntraj", type=int, default=3)
    ap.add_argument("--ntraj-mom", type=int, default=24)
    ap.add_argument("--batches", type=int, default=16)
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    if a.image is None:
        refined = any(name.startswith("refine") for name in a.cases)
        a.image = HERE / "build" / ("img_vx4x16x16_refined_net" if refined else "img_vx4x16x16_net")
    L, g = a.lanes, host.Geometry(16, 16)
    link = net.Link()
    if a.program:
        print("bring-up:", net.bring_up(a.image, link, program=True))
    info = link.info()
    ver = link.words(0x18, 1)[0]
    print("image", hex(info["image_id"]), "lanes", info["lanes"], "job server version", ver)
    if ver < 4:
        raise SystemExit("the job server predates voxel ensembles with kept slot streams (version 4): rebuild it "
                         "(stage3/arm/mk_ssarun.py)")
    used = (1 << L) - 1
    bad, rows = 0, []
    pool = ProcessPoolExecutor(L)
    for name in a.cases:
        job, cfg = case(name)
        if job.extra_leave and info["image_id"] != 0x55A20410:
            raise SystemExit("refinement requires the banked 55A20410 image")
        ns, NV = len(job.species), len(job.nbr)
        ts = setup(link, job, g, cfg, L, used)
        # ---- copy -----------------------------------------------------------------------------------
        # the job's output area holds about 58 Ki words: fewer trajectories when there are grid records
        n = max(1, min(a.ntraj, 58000 // (L * B.K * (job.tl.GN + 1) * (2 + g.rec_words))))
        firsts = [l * n for l in range(L)]
        refs = list(pool.map(_ref, [(name, n, SEED, f) for f in firsts]))
        r = net.run_job(link, net.encode(B.ensemble_program(job, g, L, n, SEED, firsts, 0).ops), timeout=1800.0)
        if r.status != net.ST_DONE:
            print(f"{name}: copy job failed, error {r.err}")
            bad += 1
            continue
        recs, lanes, counts = parse(r.out, g.rec_words)
        hw = [[[] for _ in range(B.K)] for _ in range(L)]
        for lane, w in recs:
            slot, rec = decode(w, g, ns)
            hw[lane][slot].append(rec)
        ok_rec = True
        for l, ref in enumerate(refs):
            for k in range(B.K):
                want = [rec for tr in ref for rec in tr[k]]
                if hw[l][k] != want:
                    ok_rec = False
                    print(f"{name}: lane {l} slot {k}: {len(hw[l][k])} records, want {len(want)}; first difference "
                          f"{next(((i, a_, b_) for i, (a_, b_) in enumerate(zip(hw[l][k], want)) if a_ != b_), None)}")
                    break
        ok_bar = complete(lanes, counts, L, n)
        # ---- moments --------------------------------------------------------------------------------
        m = a.ntraj_mom
        firsts = [l * m for l in range(L)]
        refs = list(pool.map(_ref, [(name, m, SEED, f) for f in firsts]))
        G = job.tl.GN + 1
        nval = G * NV * ns
        nb = max(1, min(a.batches, ((0x40000 - 0x10000) // 4) // (10 * nval)))     # what the moment area holds
        r2 = net.run_job(link, net.encode(B.ensemble_program(job, g, L, m, SEED, firsts, 2).ops), nsp=ns,
                         cb=g.CB, batches=nb, nval=nval, timeout=1800.0)
        if r2.status != net.ST_DONE:
            print(f"{name}: moment job failed, error {r2.err}")
            bad += 1
            continue
        _, mom_lanes, mom_counts = parse(r2.out, g.rec_words)
        ok_mom_bar = complete(mom_lanes, mom_counts, L, m)
        X = [[] for _ in range(nb)]
        for l, ref in enumerate(refs):
            for i, tr in enumerate(ref):
                v = np.zeros((G, NV, ns))
                for k in range(NV):
                    for kind, kk, _t, x, _st, _ab in tr[k]:
                        v[job.tl.GN if kind == 0 else kk, k] = x
                X[(firsts[l] + i) % nb].append(v.ravel())
        err = 0.0
        for b in range(nb):
            if not X[b]:
                continue
            s = np.array(X[b])
            mu = s.mean(0)
            d = s - mu
            want = np.stack([np.full(nval, len(s)), mu, (d ** 2).sum(0), (d ** 3).sum(0), (d ** 4).sum(0)], 1)
            got = r2.mom[b]
            scale = np.maximum(np.abs(want), 1.0)
            err = max(err, float((np.abs(got - want) / scale).max()))
        # events: the reference's FINAL records of every slot (the board tallies all 64)
        ev_all = sum(rec[4][0] for ref in refs for tr in ref for rs in tr for rec in rs if rec[0] == 0)
        ok_mom = (err < 1e-9 and bool(np.isfinite(r2.mom).all()) and r2.events == ev_all
                  and ok_mom_bar and r2.flagged == 0 and r2.records == L * m * B.K * G)
        ok = ok_rec and ok_bar and ok_mom
        bad += not ok
        dc = sum(lanes[l][2] | lanes[l][3] << 32 for l in range(L))
        row = dict(case=name, ok=ok, records=ok_rec, barriers=ok_bar, moments_rel_err=err, events=r2.events,
                   levels=len(job.extra_leave), copy_records=len(recs), moment_records=r2.records,
                   moment_barriers=ok_mom_bar, flagged=r2.flagged, batches=nb,
                   events_ref=ev_all, ntraj=n, ntraj_mom=m, lanes=L, nbar=job.nbar, voxels=NV, species=ns,
                   setup_s=round(ts, 2), copy_job_s=round(r.job_s, 4), mom_job_s=round(r2.job_s, 4),
                   mom_drain_s=round(r2.drain_s, 4), ms_per_traj_lane=round(1e3 * r2.job_s / m, 3),
                   ms_per_traj=round(1e3 * r2.job_s / (m * L), 3), dcycles_per_traj=round(dc / (n * L)))
        rows.append(row)
        print(f"{name}: {'PASS' if ok else 'FAIL'} records {ok_rec} barriers {ok_bar} moments {err:.1e} "
              f"events {r2.events}/{ev_all}; setup {ts:.1f} s; {m} x {L} trajectories in {r2.job_s:.3f} s "
              f"({row['ms_per_traj']} ms per trajectory)", flush=True)
    pool.shutdown()
    if a.json:
        a.json.write_text(json.dumps(dict(image=a.image.name, image_id=hex(info["image_id"]),
                                          server_version=ver, seed=SEED, rows=rows), indent=1) + "\n")
    print("PASS" if not bad else f"FAIL ({bad})")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
