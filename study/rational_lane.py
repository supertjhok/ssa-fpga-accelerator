#!/usr/bin/env python3
"""Nonlinear rate laws on a direct lane: the repressilator through rate tables (docs/rational_lane.md).

    python study/rational_lane.py stats [N]        the lane's C copy against rssa_cpu (exact, the law itself)
    python study/rational_lane.py errors           table against the law at every count, and over the counts visited
    python study/rational_lane.py pilot [N]        attempts of N trajectories on the C copy (seed 900002, no other use)
    python study/rational_lane.py promoter [N]     is the Hill propensity's noise right? against explicit operator binding
    python study/rational_lane.py enzyme           noise of the Michaelis-Menten law against the enzyme's own steps (no sampling)
    python study/rational_lane.py load [IMAGE]     put the saved image (or a build of that name) on the board (JTAG; shared board)
    python study/rational_lane.py exact            board records against the C copy, and moments against rssa_cpu
    python study/rational_lane.py timing           PL cycles of 1,000 seeds (100000 up) against the C copy; 1,000 repeats
    python study/rational_lane.py devices [NAME..] time and energy: the board, rssa_cpu, jump_cpu, dm_gpu (quiet PC)
"""
from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "study"), str(ROOT / "stage1"), str(ROOT / "stage2"), str(ROOT / "compiler")]
import ir as I  # noqa: E402

from ssafpga import engines as E  # noqa: E402

OUT = ROOT / "study" / "results" / "rational_lane.json"
IMAGE = "img_8x16x16_rt6_net"                          # the saved bundle (docs/fpga_images.md)
TABLES = 6                                             # rate tables per lane of the image
T, TIMES = 300.0, tuple(30.0 * k for k in range(1, 11))  # minutes; the period is about 150
# Elowitz and Leibler, Nature 403:335 (2000), Box 1: the parameters of the stochastic model (K_M and hill_n belong to
# the continuous one; its 20 proteins per transcript would give 0.116 per mRNA per s); initial counts: BioModels BIOMD0000000012
PAR = dict(promoter_full_per_s=0.5, promoter_repressed_per_s=5e-4, translation_per_mRNA_per_s=0.167, hill_n=2,
           K_M=40.0, protein_half_life_min=10.0, mRNA_half_life_min=2.0)
X0 = [0, 20, 0, 0, 0, 0]
# operator sites, per second; the paper takes one molecule per cell as about 1 nM. off2: per bound repressor
SITE = dict(on=1.0, off1=224.0, off2=9.0)


@dataclass
class Mdl:
    ir: I.ModelIR
    network: object = None

    @property
    def name(self):
        return self.ir.name

    @property
    def species(self):
        return self.ir.species


def weights(n):
    """1 + 2 N / K1 + N (N - 1) / (K1 K2) as program code, N = the count of species n."""
    k1, k2 = SITE["off1"] / SITE["on"], SITE["off2"] / SITE["on"]
    return [["c", 1.0], ["n", n], ["c", 2 / k1], ["*"], ["+"], ["n", n], ["n", n], ["c", 1.0], ["-"], ["*"], ["c", k1 * k2], ["/"], ["+"]]


def repressilator(law=None, slow=None) -> Mdl:
    """15 reactions, 6 species, time in minutes. The Hill law of the paper's continuous model is used as the
    propensity of a one-step transcription (the paper's own stochastic run binds operators explicitly).
    law="two_site": the average over the states of a two-site operator with the paper's binding constants.
    law="total": the same average taken exactly over the operator's states at a given TOTAL repressor count (free and
    bound), which is what is constant while the operator switches; species 3..5 are then totals.
    slow=s: that operator explicitly, all mass action, with binding and unbinding s times slower."""
    p = PAR
    a0 = 60 * p["promoter_repressed_per_s"]
    a = 60 * p["promoter_full_per_s"] - a0
    km, kp = math.log(2) / p["mRNA_half_life_min"], math.log(2) / p["protein_half_life_min"]
    ktl = 60 * p["translation_per_mRNA_per_s"]
    K2 = p["K_M"] ** p["hill_n"]
    genes = ["LacI", "TetR", "cI"]                     # each is repressed by the one before it: cI -| LacI -| TetR -| cI
    rx = []
    for i, g in enumerate(genes):
        rep = 3 + (i + 2) % 3
        if slow:                                       # species 6 + 3 i ..: the operator with 0, 1, 2 repressors
            o, k = 6 + 3 * i, 60 / slow
            rx += [I.Reaction(f"transcribe_{g}", {i: 1}, I.MassAction(a, {o: 1}), "cell"),
                   I.Reaction(f"bind1_{g}", {o: -1, o + 1: 1, rep: -1}, I.MassAction(2 * k * SITE["on"], {o: 1, rep: 1}), "cell"),
                   I.Reaction(f"bind2_{g}", {o + 1: -1, o + 2: 1, rep: -1}, I.MassAction(k * SITE["on"], {o + 1: 1, rep: 1}), "cell"),
                   I.Reaction(f"free1_{g}", {o: 1, o + 1: -1, rep: 1}, I.MassAction(k * SITE["off1"], {o + 1: 1}), "cell"),
                   I.Reaction(f"free2_{g}", {o + 1: 1, o + 2: -1, rep: 1}, I.MassAction(2 * k * SITE["off2"], {o + 2: 1}), "cell")]
            continue
        code = [["c", a * K2], ["c", K2], ["n", rep], ["c", float(p["hill_n"])], ["^"], ["+"], ["/"]]
        if law == "two_site":                          # a / (1 + 2 x / K1 + x^2 / (K1 K2))
            k1, k2 = SITE["off1"] / SITE["on"], SITE["off2"] / SITE["on"]
            code = [["c", a], ["c", 1.0], ["n", rep], ["c", 2 / k1], ["*"], ["+"],
                    ["n", rep], ["c", 2.0], ["^"], ["c", k1 * k2], ["/"], ["+"], ["/"]]
        if law == "total":                             # weights 1, 2 N / K1, N (N - 1) / (K1 K2) of 0, 1, 2 bound
            code = [["c", a], *weights(rep), ["/"]]
        rx.append(I.Reaction(f"transcribe_{g}", {i: 1}, I.Program("rational", code), "cell"))
    for i, g in enumerate(genes):
        rx += [I.Reaction(f"leak_{g}", {i: 1}, I.MassAction(a0, {}), "cell"),
               I.Reaction(f"translate_{g}", {3 + i: 1}, I.MassAction(ktl, {i: 1}), "cell"),
               I.Reaction(f"decay_m{g}", {i: -1}, I.MassAction(km, {i: 1}), "cell"),
               I.Reaction(f"decay_{g}", {3 + i: -1}, I.MassAction(kp, {3 + i: 1}), "cell")]
    if law == "total":                                 # bound repressors do not decay: kp (N - mean bound)
        k1, k2 = SITE["off1"] / SITE["on"], SITE["off2"] / SITE["on"]
        for i, g in enumerate(genes):
            n = 3 + i
            bound = [["n", n], ["c", 2 / k1], ["*"], ["n", n], ["n", n], ["c", 1.0], ["-"], ["*"], ["c", 2 / (k1 * k2)], ["*"], ["+"]]
            j = next(k for k, r in enumerate(rx) if r.id == f"decay_{g}")
            rx[j] = I.Reaction(f"decay_{g}", {n: -1}, I.Program("rational", [["c", kp], ["n", n], *bound, *weights(n), ["/"],
                                                                           ["-"], ["*"]]), "cell")
    sp = [f"m{g}" for g in genes] + genes
    x0 = list(X0)
    if slow:
        sp += [f"op{j}_{g}" for g in genes for j in range(3)]
        x0 += [1, 0, 0] * 3
    return Mdl(I.ModelIR("repressilator", sp, x0, rx, ["cell"] * len(sp), [I.Compartment("cell", 1.0)]))


def problem() -> E.Problem:
    return E.Problem(repressilator("total"), T, times=TIMES)


def compiled(p, seed=1):
    from ssa_model.lane_a import LaneConfig

    from ssafpga.lane_w5 import compile_tl
    cfg = LaneConfig(count_bits=17)
    return compile_tl(p.ir, p.T, p.times, cfg=cfg, dseed=seed, tables=TABLES), cfg


def lane_c(p, n, seed, threads=20):
    """The lane's C copy with its rate tables: (moments per grid time, events, seconds, flags)."""
    import subprocess

    from ssa_model.lane_a import export_text_tl

    from ssafpga import config
    (cm, tl, grid), cfg = compiled(p, seed)
    path = E._tmp(export_text_tl(cm, cfg, tl, p.T))
    try:
        r = subprocess.run([str(config.lane_exe()), path, str(seed), "0", str(n), "moments", str(threads)],
                           capture_output=True, text=True, env=E._env(), check=True)
    finally:
        Path(path).unlink()
    d = E._last_json(r.stdout)
    return E.tl_parts(d, grid, p.ir.x0), d


def pooled(parts):
    """(n, mean, variance, fourth central moment) of every value, pooled over the batches."""
    m = parts[0]
    for q in parts[1:]:
        m = m.merge(q)
    n = m.n
    return n, m.mean, m.M2 / (n - 1), m.M4 / n


def compare(a, b, p):
    """z of every mean and variance (species x grid time) between two independent ensembles."""
    na, ma, va, fa = pooled(a)
    nb, mb, vb, fb = pooled(b)
    zm = (ma - mb) / np.sqrt(va / na + vb / nb)
    zv = (va - vb) / np.sqrt((fa - va ** 2) / na + (fb - vb ** 2) / nb)
    N = len(p.ir.species)
    row = lambda v: np.asarray(v).reshape(-1, N).tolist()  # noqa: E731
    k = zm.size
    return dict(trajectories=[int(na), int(nb)], comparisons=int(2 * k), max_abs_z_mean=float(np.abs(zm).max()),
                max_abs_z_variance=float(np.abs(zv).max()), rms_z_mean=float(np.sqrt(np.mean(zm ** 2))),
                rms_z_variance=float(np.sqrt(np.mean(zv ** 2))), times_min=list(p.times), species=p.ir.species,
                mean=[row(ma), row(mb)], variance=[row(va), row(vb)], z_mean=row(zm), z_variance=row(zv))


def save(key, value):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    d[key] = value
    OUT.write_text(json.dumps(d, indent=1) + "\n")


def stats(n=20000):
    p = problem()
    t0 = time.time()
    a, d = lane_c(p, n, 11)
    print(f"C copy: {n} trajectories, {d['events'] / n:.0f} events each, {time.time() - t0:.1f} s", flush=True)
    t0 = time.time()
    c = E.RssaCpu().run(p, n, 12)
    print(f"rssa_cpu: {c.n} trajectories, {c.work / c.n:.0f} events each, {time.time() - t0:.1f} s", flush=True)
    r = compare(a, c.parts, p)
    print({k: v for k, v in r.items() if k.startswith(("max", "rms", "comp", "traj"))})
    r["order"] = ["lane_c", "rssa_cpu"]
    return r


def promoter(n=6000, threads=12):
    """Is the noise of a Hill-type propensity right? Exact runs (RSSA) of three averaged laws and of the operator they
    replace, explicitly, with binding and unbinding 1, 10, 100 and 1,000 times slower than the paper's. Compared on the
    mRNA counts, which mean the same in all of them (the repressor counts are free or total)."""
    M = {"hill": (dict(), 40000), "free_count_law": (dict(law="two_site"), 40000), "total_count_law": (dict(law="total"), 40000),
         "operator": (dict(slow=1), n), "operator_10x_slower": (dict(slow=10), 8000),
         "operator_100x_slower": (dict(slow=100), 20000), "operator_1000x_slower": (dict(slow=1000), 20000)}
    out, S = {}, {}
    for i, (k, (kw, m)) in enumerate(M.items()):
        p, t0 = E.Problem(repressilator(**kw), T, times=TIMES), time.time()
        c = E.RssaCpu().run(p, m, 7101 + i, threads=threads)
        w = len(p.ir.species)
        cnt, mean, var, m4 = pooled(c.parts)
        S[k] = (cnt, *(np.asarray(x).reshape(-1, w)[:, :3] for x in (mean, var, m4)))
        out[k] = dict(trajectories=int(cnt), events_per_trajectory=c.work / c.n, mRNA_mean=S[k][1].tolist(),
                      mRNA_variance=S[k][2].tolist(), mRNA_m4=S[k][3].tolist())
        print(f"{k}: {cnt:.0f} trajectories, {c.work / c.n:.3g} events each, {time.time() - t0:.0f} s", flush=True)
    for a in [k for k in M if k.startswith("operator")]:
        for b in ("total_count_law", "free_count_law", "hill"):
            (na, ma, va, fa), (nb, mb, vb, fb) = S[a], S[b]
            zm = (ma - mb) / np.sqrt(va / na + vb / nb)
            zv = (va - vb) / np.sqrt((fa - va ** 2) / na + (fb - vb ** 2) / nb)
            r = out[f"{b} vs {a}"] = dict(
                comparisons=int(2 * zm.size), max_abs_z_mean=float(np.abs(zm).max()), max_abs_z_variance=float(np.abs(zv).max()),
                rms_z_mean=float(np.sqrt((zm ** 2).mean())), rms_z_variance=float(np.sqrt((zv ** 2).mean())),
                # error of the averaged law, over all genes and times
                mean_error_rms=float(np.sqrt(((mb - ma) ** 2).sum() / (ma ** 2).sum())),
                sd_error_rms=float(np.sqrt(((np.sqrt(vb) - np.sqrt(va)) ** 2).sum() / va.sum())),
                mean_noise_floor=float(np.sqrt((va / na + vb / nb).sum() / (ma ** 2).sum())))
            print(f"{b} vs {a}:", {k: round(v, 3) for k, v in r.items()}, flush=True)
    return out


def against_reference(parts):
    """An ensemble of the example against the explicit operator of `promoter`, on the mRNA counts."""
    r = json.loads(OUT.read_text())["promoter_noise"]["operator"]
    nb, (mb, vb, fb) = r["trajectories"], (np.array(r[f"mRNA_{k}"]) for k in ("mean", "variance", "m4"))
    na, *m = pooled(parts)
    ma, va, fa = (np.asarray(x).reshape(-1, 6)[:, :3] for x in m)
    zm = (ma - mb) / np.sqrt(va / na + vb / nb)
    zv = (va - vb) / np.sqrt((fa - va ** 2) / na + (fb - vb ** 2) / nb)
    return dict(trajectories=[int(na), nb], comparisons=int(2 * zm.size), max_abs_z_mean=float(np.abs(zm).max()),
                max_abs_z_variance=float(np.abs(zv).max()), rms_z_mean=float(np.sqrt((zm ** 2).mean())),
                rms_z_variance=float(np.sqrt((zv ** 2).mean())), mean_error_rms=float(np.sqrt(((ma - mb) ** 2).sum() / (mb ** 2).sum())),
                sd_error_rms=float(np.sqrt(((np.sqrt(va) - np.sqrt(vb)) ** 2).sum() / vb.sum())),
                mean_noise_floor=float(np.sqrt((va / na + vb / nb).sum() / (mb ** 2).sum())))


def enzyme():
    """-> S, S + E <-> C (k1, k-1), C -> E + P (k2) at half saturation: the stationary variance of S + C from the
    master equation itself, against the Michaelis-Menten propensity k2 E n / (K_M + n) in the same count n."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as sl

    def stationary(rows, size):
        i, j, r = map(np.concatenate, zip(*rows))
        q = sp.coo_matrix((r, (i, j)), (size, size)).tocsr()
        a = (q - sp.diags(np.asarray(q.sum(1)).ravel())).T.tolil()
        a[0, :] = 1
        return sl.spsolve(a.tocsc(), np.eye(1, size).ravel())
    out = []
    for et, km in ((1, 100), (5, 500)):
        for ratio in (0.01, 0.1, 1.0, 10.0, 100.0):    # k2 / k-1
            top, k2 = 5 * km, 1.0
            koff, k0 = k2 / ratio, 0.5 * k2 * et
            kon = (koff + k2) / km
            s, c = np.meshgrid(np.arange(top), np.arange(et + 1), indexing="ij")
            rows = []
            for ok, ds, dc, r in ((s < top - 1, 1, 0, np.full(s.shape, k0)), ((s > 0) & (c < et), -1, 1, kon * s * (et - c)),
                                  ((c > 0) & (s < top - 1), 1, -1, koff * c), (c > 0, 0, -1, k2 * c)):
                a = s * (et + 1) + c
                rows.append((a[ok], (a + ds * (et + 1) + dc)[ok], r[ok].astype(float)))
            p, n, x = stationary(rows, top * (et + 1)), (s + c).ravel(), np.arange(top)
            q = stationary([(x[:-1], x[1:], np.full(top - 1, k0)), (x[1:], x[:-1], k2 * et * x[1:] / (km + x[1:]))], top)
            m, u = p @ n, q @ x
            v, w = p @ (n - m) ** 2, q @ (x - u) ** 2
            out.append(dict(enzymes=et, K_M=km, k2_over_koff=ratio, mean=float(m), variance=float(v), law_mean=float(u),
                            law_variance=float(w), variance_error=float(w / v - 1)))
            print({k: round(v, 4) for k, v in out[-1].items()}, flush=True)
    return out


def errors():
    from ssa_model import rate_table
    p = problem()
    (cm, _, _), cfg = compiled(p)
    # counts visited: 256 trajectories sampled every 0.1 min
    fine = E.Problem(repressilator("total"), T, times=tuple(0.1 * k for k in range(1, 3001)))
    (c2, t2, _), _ = compiled(fine)
    _, rows = attempts(c2, t2, cfg, fine, 21, 256)
    seen = np.unique(np.array([[int(v) for v in r.split()[-3:]] for r in rows]))
    hill = lambda K, n, act: (lambda x: (x ** n if act else K ** n) / (K ** n + x ** n))  # noqa: E731
    from ssafpga.lane_w5 import _one_count_law
    own = [(lambda x, code=_one_count_law(p.ir, r)[1]: I.run(code, [x], 0.0, {}, {}))
           for r in p.ir.reactions if isinstance(r.prop, I.Program)]
    laws = {f"example: {k}": (cm.tables[j], own[j]) for k, j in (("transcription, total count", 0), ("decay, total count", 3))}
    laws["repression n=2 K=40"] = (rate_table.fit(hill(40.0, 2, False)), hill(40.0, 2, False))
    for name, f in {"activation n=2 K=40": hill(40.0, 2, True), "activation n=2 K=5000": hill(5000.0, 2, True),
                    "activation n=4 K=40": hill(40.0, 4, True), "activation n=4 K=5000": hill(5000.0, 4, True),
                    "Michaelis-Menten K=40": hill(40.0, 1, True), "Michaelis-Menten K=5000": hill(5000.0, 1, True)}.items():
        laws[name] = (rate_table.fit(f), f)
    out = {}
    for name, (tab, f) in laws.items():
        e = np.array([abs(tab.value(x) / f(x) - 1) if f(x) else abs(tab.value(x)) for x in range(1 << 17)])
        out[name] = dict(all_counts=float(e.max()), at_count=int(e.argmax()), counts_0_to_127=float(e[:128].max()))
        if "example" in name:
            out[name].update(visited=float(e[seen].max()), visited_min=int(seen.min()), visited_max=int(seen.max()),
                             visited_distinct=len(seen))
        print(name, out[name], flush=True)
    return out


def pilot(n=20000, seed=900002):
    p = problem()
    (cm, tl, _), cfg = compiled(p)
    a, _ = attempts(cm, tl, cfg, p, seed, n)
    print(f"{n} trajectories: attempts mean {np.mean(a):.0f}, sd {np.std(a, ddof=1):.0f}, max {max(a)}")
    f = OUT.with_name("rational_lane_pilot_total.json")
    f.write_text(json.dumps(dict(model="repressilator, total-count law", seed=seed, streams=[0, n], T_min=T, stops_per_trajectory=tl.GN + 1, attempts=a)) + "\n")


# ---- the board -----------------------------------------------------------------------------------------
class Board:
    """The rate-table image over 10G, one model. Never loads an image itself (see `load`)."""
    PL_HZ = 200e6

    def __init__(self):
        import host

        from ssafpga import net
        self.net, self.host = net, host
        self.link = net.Link()
        i = self.link.info()
        if i["image_id"] >> 16 != 0x55A4 or not net.serving(self.link):
            raise SystemExit(f"the board runs {i['image_id']:#010x}, not a rate-table image: use `load`")
        self.server = self.link.words(net.A_VERSION, 1)[0]
        self.info, self.L, self.g, self.held = i, i["lanes"], host.Geometry(i["M"], i["N"]), None

    def job(self, p, seed, refill=0, copy=False, batches=1):
        """One job: 64 L trajectories (+ refill per lane). The tables are sent once per model."""
        from ssa_model.lane_a import action_blob
        h, g, L = self.host, self.g, self.L
        (cm, tl, grid), cfg = compiled(p, 1)
        used = (1 << L) - 1
        key = (p.model.name, p.T, p.times)
        if self.held != key:
            q = h.Program()
            q.w(h.A_RUN, 0)
            q.poll(h.A_IDLE, used, used)
            h.load_tables(q, cm, used)
            r = self.net.run_job(self.link, self.net.encode(q.ops))
            if r.status != self.net.ST_DONE:
                raise RuntimeError(f"table load failed: {r.err}")
            self.held = key
        q = h.Program()
        q.w(h.A_RUN, 0)
        q.poll(h.A_IDLE, used, used)
        h.load_timeline(q, g, cm, tl, cfg, p.T, used, tables=False)
        for l in range(L):
            h.load_slots(q, g, list(cm.x0), l, seed, 64 * l)
            h.set_refill(q, g, list(cm.x0), l, refill)
        q.w(h.A_SEL, used)
        q.cmd(h.OP_SET_MODE, h.MODE_REFILL | h.MODE_TL)
        h.dma_setup(q, 0x10000000, 20)
        q.r(h.A_ERR)
        q.mark()
        q.w(h.A_RUN, used)
        aoff, blob = action_blob(tl)
        q.arm_tl_drain(used, g.rec_words, 0 if copy else 2, tl.GN, tl.dseed, [64 * l for l in range(L)], aoff, blob)
        q.mark()
        q.w(h.A_RUN, 0)
        q.poll(h.A_IDLE, used, used)
        q.w(h.A_DMA_CTL, 0)
        r = self.net.run_job(self.link, self.net.encode(q.ops), nsp=6, cb=g.CB, batches=batches,
                             nval=(tl.GN + 1) * 6, timeout=600)
        if r.status != self.net.ST_DONE:
            raise RuntimeError(f"board job failed: {r.err}")
        marks, err, i, r.recs = [], None, 0, []
        while i < len(r.out):                          # R addr value | M lo hi | record | per-lane counts
            w = r.out[i]
            if w == 0x52:
                err = r.out[i + 2]
                i += 3
            elif w == 0x4D:
                marks.append(r.out[i + 1] | r.out[i + 2] << 32)
                i += 3
            elif w == 0x51:
                r.recs.append((r.out[i + 1], r.out[i + 2:i + 2 + g.rec_words]))
                i += 2 + g.rec_words
            elif w in (0x43, 0x50):
                i += 66
            else:
                raise RuntimeError(f"unknown output word {w:#x}")
        if err != 0 or r.flagged or len(marks) != 2:
            raise RuntimeError(f"ERR {err}, {r.flagged} flagged records, {len(marks)} marks")
        r.cycles = (marks[1] - marks[0]) * self.PL_HZ / self.net.GT_HZ
        return r, cm, tl, cfg


def attempts(cm, tl, cfg, p, seed, n, threads=8):
    """Per stream (one trajectory each) of the C copy: attempts = events + grid times + 1."""
    import sim_tl
    rows = sim_tl.c_recs(dict(m=cm, tl=tl, T=p.T, seed=seed, first=0), cfg, [1] * n, False, threads)
    return [int(v[4]) + tl.GN + 1 for v in (r.split() for r in rows) if v[1] == "0"], rows


def exact():
    b, out = Board(), dict(jobs=[])
    p = E.Problem(repressilator("total"), T, times=(100.0, 200.0, T))        # 3 records per trajectory fit one copy job
    for seed in (201, 202, 203, 204):
        r, cm, tl, cfg = b.job(p, seed, copy=True)
        att, want = attempts(cm, tl, cfg, p, seed, 64 * b.L)
        got = {}
        for lane, w in r.recs:
            slot, _, line = b.host.decode_tl_record(b.g, w, 64 * lane, 6)
            got.setdefault(64 * lane + slot, []).append(line)
        got = [x for k in sorted(got) for x in got[k]]
        bad = sum(x.split() != y.split() for x, y in zip(want, got)) + abs(len(want) - len(got))
        ev = sum(att) - len(att) * (tl.GN + 1)
        out["jobs"].append(dict(seed=seed, records=len(got), different=bad, events=ev, trajectories=len(att)))
        print(f"seed {seed}: {len(got)} records, {ev} events, {bad} differ", flush=True)
    p = problem()
    jobs = [b.job(p, s, refill=5000 - 64, batches=E.BATCHES)[0] for s in (301, 302)]
    M = [E.Moments(float(q[0, 0]), *(q[:, k].copy() for k in range(1, 5))) for r in jobs for q in r.mom if q[0, 0] > 0]
    c = E.RssaCpu().run(p, 80000, 302)
    out["against_rssa_cpu"] = compare(M, c.parts, p)
    out["against_explicit_binding"] = against_reference(M)
    print(out["against_explicit_binding"])
    print({k: v for k, v in out["against_rssa_cpu"].items() if k.startswith(("max", "rms", "comp", "traj"))})
    return dict(out, image_id=f"{b.info['image_id']:08X}", server=b.server)


def timing(seeds=1000, repeats=1000):
    from concurrent.futures import ThreadPoolExecutor
    b, p = Board(), problem()
    n = 64 * b.L
    raw = OUT.with_name("rational_lane_jobs.jsonl")
    if raw.exists():
        raise SystemExit(f"{raw.name} exists: the seeds have been used. Keep that record; do not run them again")
    b.job(p, 999)
    rows = []
    for s in range(100000, 100000 + seeds):
        try:                                           # every seed counts: a failed job is recorded, never repeated
            r, cm, tl, cfg = b.job(p, s)
            row = dict(seed=s, events=r.events, cycles=r.cycles, marks_ms=r.cycles / b.PL_HZ * 1e3)
        except (RuntimeError, b.net.NetError, OSError) as e:
            row = dict(seed=s, failed=str(e))
            print(f"seed {s} FAILED: {e}", flush=True)
        rows.append(row)
        with raw.open("a") as f:
            f.write(json.dumps(row) + "\n")
    failed = [r for r in rows if "failed" in r]
    rows = [r for r in rows if "failed" not in r]
    (cm, tl, _), cfg = compiled(p, 1)
    same = [b.job(p, 200000)[0] for _ in range(repeats)]          # a seed of its own
    cyc = np.array([r.cycles for r in same])
    digest = {(r.events, r.mom.tobytes()) for r in same}
    with ThreadPoolExecutor(20) as pool:
        A = list(pool.map(lambda r: attempts(cm, tl, cfg, p, r["seed"], n, 1)[0], rows))
    for r, a in zip(rows, A):
        assert sum(a) - n * (tl.GN + 1) == r["events"]
        r["busiest_slot_attempts"] = max(a)
        r["predicted_cycles"] = max(64 * (x - 1) + i % 64 for i, x in enumerate(a))
        r["difference"] = r["cycles"] - r["predicted_cycles"]
    d, tot, cy = (np.array([r[k] for r in rows], float) for k in ("difference", "events", "cycles"))
    out = dict(image_id=f"{b.info['image_id']:08X}", server=b.server, trajectories_per_job=n, lanes=b.L, seeds=rows, failed=failed,
               difference=dict(min=d.min(), max=d.max(), mean=d.mean(), sd=d.std(ddof=1)),
               cycles=dict(min=cy.min(), max=cy.max(), sd=cy.std(ddof=1)),
               correlation_with_total_events=float(np.corrcoef(tot, cy)[0, 1]),
               repeats=dict(jobs=repeats, distinct_results=len(digest), median_ms=float(np.median(cyc) / 2e5),
                            cycles_min=cyc.min(), cycles_max=cyc.max(), cycles_sd=cyc.std(ddof=1),
                            cycles=[float(x) for x in cyc]))
    print({k: v for k, v in out.items() if k != "seeds" and k != "repeats"})
    print({k: v for k, v in out["repeats"].items() if k != "cycles"})
    return out


def devices(*only, rounds=3):
    """Whole jobs from Python on each device, in random order, with the CPU's, GPU's and board's own meters.
    only: a subset of the engines (the board and the GPU have meters of their own, so they tolerate a busy CPU)."""
    import random

    import device_comparison as D
    b, p = Board(), problem()
    refill, nb = 12500 - 64, 12500 * b.L
    eng = {"rssa_cpu": (E.RssaCpu(), 40000, "cpu"), "jump_cpu": (E.JumpCpu(), 20000, "cpu"), "dm_gpu": (E.DmGpu(), 40000, "gpu")}
    names = list(only) or [*eng, "board"]
    eng = {k: v for k, v in eng.items() if k in names}
    seed, rows, rng = [5000], [], random.Random(5)

    def once(x):
        seed[0] += 1
        if x == "board":
            r = b.job(p, seed[0], refill=refill, batches=E.BATCHES)[0]
            return dict(n=nb, events=r.events, own_s=r.drain_s)
        e, n, _ = eng[x]
        c = e.run(p, n, seed[0], threads=20)
        return dict(n=c.n, events=c.work, own_s=c.info.get("sim_wall_s", c.info.get("run_s")))
    for e, n, _ in eng.values():
        e.prepare(p, 20)
    with D.Bench() as bench:
        for x in names:
            once(x)                                    # caches, compilers, tables, clocks
        before = bench.rest()
        for k in range(rounds):
            order = list(names)
            rng.shuffle(order)
            for x in order:
                jobs, w = bench.window(lambda: once(x), 4.0)
                after = bench.rest()
                row = dict(engine=x, round=k, n=sum(j["n"] for j in jobs), events=sum(j["events"] for j in jobs), jobs=jobs,
                           before=before, after=after, **w)
                rows.append(row)
                before = after
    out = {}
    for x in names:
        dev = "board" if x == "board" else eng[x][2]
        R = [r for r in rows if r["engine"] == x]
        n = sum(r["n"] for r in R)
        out[x] = dict(device=dev, trajectories=n, trajectories_per_s=n / sum(r["seconds"] for r in R),
                      events_per_s=sum(r["events"] for r in R) / sum(r["seconds"] for r in R),
                      gross_mJ_per_trajectory=1e3 * sum(r[f"{dev}_J"] for r in R) / n,
                      net_mJ_per_trajectory=1e3 * sum(D.net_J(r, dev, rows) for r in R) / n)
        if x == "board":
            j = [q for r in R for q in r["jobs"]]
            out[x].update(lanes_only_events_per_s=sum(q["events"] for q in j) / sum(q["own_s"] for q in j),
                          idle_W=float(np.mean([r["after"]["board"] for r in R])),
                          running_W=float(np.mean([r["board_J"] / r["seconds"] for r in R])))
        print(x, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out[x].items()}, flush=True)
    return dict(image_id=f"{b.info['image_id']:08X}", server=b.server, summary=out, rows=rows)


if __name__ == "__main__":
    if sys.argv[1] == "errors":
        save("table_error", errors())
    if sys.argv[1] == "enzyme":
        save("enzyme_noise", enzyme())
    if sys.argv[1] == "promoter":
        save("promoter_noise", promoter(*map(int, sys.argv[2:])))
    if sys.argv[1] == "pilot":
        pilot(*map(int, sys.argv[2:]))
    if sys.argv[1] == "load":
        from ssafpga import images, net
        if E.foreign_board_tools():
            raise SystemExit("JTAG tools are running: the board may be in use")
        img = images.installed(ROOT / "stage3" / "build" / (sys.argv[2] if len(sys.argv) > 2 else IMAGE))
        print(net.bring_up(img, net.Link()))
    if sys.argv[1] in ("exact", "timing"):
        save(f"board_{sys.argv[1]}", globals()[sys.argv[1]]())
    if sys.argv[1] == "devices":
        save("_".join(["devices", *sys.argv[2:]]), devices(*sys.argv[2:]))
    if sys.argv[1] == "stats":
        r = stats(int(sys.argv[2]) if len(sys.argv) > 2 else 20000)
        if len(sys.argv) <= 2 or int(sys.argv[2]) >= 20000:
            save("parameters", dict(PAR, initial_counts=X0, T_min=T))
            save("c_copy_vs_rssa_cpu", r)
