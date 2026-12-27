"""Check timeline mode on the board (docs/board_tier1.md) over the 10G path, case by case.

    python stage3/net_tl_check.py --image stage3/build/img_9x16x16_net [--program] \
        [--cases grid windows division dose] [--copy-lanes 2] [--refill 200] [--observables] [--w5b]

Each case (stage1/tests/test_tl_bitexact.py) runs as two jobs, every lane on the case's model
(lane l: streams 64 l ..), the ARM answering pauses with the window's actions (ssajob.c op 10):
- copy (mode 0), on the first --copy-lanes lanes, one trajectory per slot: every record (grid,
  pause, final: kind, index, time, statistics, counts) must equal the C copy's `recs` output for
  its slot, so the RTL, the RESUME path and the ARM's actions (include/ssa_w5.h built for the A9)
  are bit-exact;
- (rate-table images, 55A4: --cases repressor laws totals laws_dose laws_ramp laws_threshold laws_division)
- moments (mode 2, or mode 4 with --observables), on every lane with refill: the moments per grid time and output must equal
  those of the C copy's records for the per-slot trajectory counts the board reports, to rounding
  (relative 1e-9), and the job's event count must equal theirs.
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage2"))
sys.path.insert(0, str(ROOT / "stage1"))
sys.path.insert(0, str(ROOT / "stage1" / "tests"))
sys.path.insert(0, str(ROOT))
import host  # noqa: E402
import sim_tl  # noqa: E402
from ssa_model.arm_w5 import OP  # noqa: E402
from ssa_model.lane_a import LaneConfig, action_blob, observable_blob  # noqa: E402
from test_tl_bitexact import CASES, RATE_CASES, W5B_CASES  # noqa: E402

from ssafpga import net  # noqa: E402
from ssafpga.moments import Moments  # noqa: E402

RING = 0x10000000


def _with_laws(kind):
    """Six rate tables together with what else a direct lane does, from the model IR as the supervisor compiles it."""
    from ssafpga.lane_w5 import TABLES, I, compile_tl

    mm = lambda i, v, k: I.Program("rational", [["c", v], ["n", i], ["*"], ["c", k], ["n", i], ["+"], ["/"]])  # noqa: E731
    hill = lambda i, v, k: I.Program("rational", [["c", v * k * k], ["c", k * k], ["n", i], ["c", 2.0], ["^"], ["+"], ["/"]])  # noqa: E731
    rx = [I.Reaction("feed", {0: 1}, I.MassAction(40.0, {}, {"P:k": 1.0}), "c")]
    rx += [I.Reaction(f"make{i}", {(i + 1) % 3: 1}, hill(i, 60.0, 30.0 + 200 * i), "c") for i in range(3)]
    rx += [I.Reaction(f"use{i}", {i: -1}, mm(i, 90.0, 50.0), "c") for i in range(3)]
    rx += [I.Reaction("pair", {0: -1, 1: -1, 3: 1}, I.MassAction(0.002, {0: 1, 1: 1}), "c")]
    comp = I.Compartment("c", 1.0)
    ev = []
    if kind == "dose":
        ev = [I.Event("e", {"time": 0.8}, [I.Assignment("parameter", "k", [["c", 3.0]]),
                                           I.Assignment("species", "2", [["n", 2], ["c", 500.0], ["+"]])])]
    if kind == "ramp":
        rx.append(I.Reaction("ramp", {2: 1}, I.Program("time", [["c", 5.0], ["t"], ["c", 30.0], ["*"], ["+"]]), "c"))
    if kind == "threshold":
        ev = [I.Event("e", {"state": [["n", 1], ["c", 44.0], [">="]]}, [I.Assignment("species", "1", [["c", 3.0]])])]
    if kind == "division":
        comp = I.Compartment("c", 1.0, I.VolumeLaw("exponential", 0.9), I.Division(2.0, 1.0))
        rx[-1].prop.scales = {"V:c": -1.0}
    ir = I.ModelIR(kind, ["a", "b", "d", "e"], [20, 40, 300, 0], rx, ["c"] * 4, [comp], {"k": 1.0}, ev)
    cm, tl, _ = compile_tl(ir, 2.0, (0.5, 1.0, 1.5, 2.0), cfg=LaneConfig(count_bits=17), tables=TABLES)
    assert len(cm.tables) == 6
    return cm, 2.0, tl


def _sums(kind):
    """The weighted-sum models of tests/test_table_laws.py: a changing enzyme and inhibitor; a growing, dividing cell."""
    sys.path.insert(0, str(ROOT / "tests"))
    import test_table_laws as t

    from ssafpga.lane_w5 import TABLES, compile_tl
    m = t.enzymes() if kind == "enzymes" else t.growing()
    cm, tl, _ = compile_tl(m, 3.0, (1.0, 2.0, 3.0) if kind == "growing" else (1.5, 3.0), cfg=LaneConfig(count_bits=17), tables=TABLES)
    assert cm.args
    return cm, 3.0, tl


LAW_CASES = RATE_CASES | {f"laws_{k}": (lambda k=k: _with_laws(k)) for k in ("dose", "ramp", "threshold", "division")} | {
    f"sums_{k}": (lambda k=k: _sums(k)) for k in ("enzymes", "growing")}


def parse_out(words: list[int]):
    reads, recs, counts, pauses, i = [], [], {}, {}, 0
    while i < len(words):
        tag = words[i]
        if tag == 0x52:
            reads.append((words[i + 1], words[i + 2]))
            i += 3
        elif tag == 0x51:
            recs.append((words[i + 1], words[i + 2:i + 2 + NW]))
            i += 2 + NW
        elif tag in (0x43, 0x50):
            (counts if tag == 0x43 else pauses)[words[i + 1]] = words[i + 2:i + 66]
            i += 66
        else:
            raise ValueError(f"bad output tag {tag:#x} at word {i}")
    return reads, recs, counts, pauses


NW = 0


def program(name: str, g: host.Geometry, cfg: LaneConfig, L: int, used: int, refill: int, mode: int,
            observables=False):
    case = (CASES | W5B_CASES | LAW_CASES)[name]
    m, T, tl = case(g.M) if name == "edge" else case()
    if observables:
        # A joint moment (square for single-species cases) and a signed fractional value.
        tl.observables = [[(OP["count"], 0), (OP["count"], len(m.x0) - 1), (OP["*"], 0)],
                          [(OP["count"], 0), (OP["const"], -0.25), (OP["*"], 0)]]
    p = host.Program()
    p.w(host.A_RUN, 0)
    p.r(host.A_ID)
    p.poll(host.A_IDLE, (1 << L) - 1, (1 << L) - 1)
    lanes = (1 << used) - 1
    host.load_timeline(p, g, m, tl, cfg, T, lanes, tables=False)
    for l in range(used):
        host.load_slots(p, g, list(m.x0), l, 1, 64 * l)
        host.set_refill(p, g, list(m.x0), l, refill)
    p.w(host.A_SEL, lanes)
    p.cmd(host.OP_SET_MODE, host.MODE_REFILL | host.MODE_TL)
    host.dma_setup(p, RING, 20)
    p.w(host.A_RUN, lanes)
    aoff, blob = action_blob(tl)
    p.arm_tl_drain(lanes, g.rec_words, mode, tl.GN, tl.dseed, [64 * l for l in range(used)], aoff, blob,
                   observable_blob(tl))
    p.w(host.A_RUN, 0)
    p.poll(host.A_IDLE, lanes, lanes)
    p.w(host.A_DMA_CTL, 0)
    p.r(host.A_ERR)
    for l in range(used):
        p.w(host.A_RDSEL, l << 8)
        p.r(host.A_RF_LEFT)
    specs = [dict(name=name, m=m, T=T, tl=tl, seed=1, first=64 * l) for l in range(used)]
    return p, specs


def send_tables(m, tl, L, link):
    """The model's rate tables, in jobs of their own (six can exceed one program)."""
    weights = link.info()["image_id"] >> 16 == 0x55A5
    for p in host.table_programs(m, tl, (1 << L) - 1, weights, net.encode, net.PROG_MAX_W):
        r = net.run_job(link, net.encode(p.ops))
        if r.status != net.ST_DONE:
            raise RuntimeError(f"loading the rate tables failed: {r.err}")


def check_copy(name, g, cfg, L, link, used) -> list[str]:
    p, specs = program(name, g, cfg, L, used, 0, 0)
    send_tables(specs[0]["m"], specs[0]["tl"], L, link)
    r = net.run_job(link, net.encode(p.ops), nsp=len(specs[0]["m"].x0), cb=g.CB, batches=1)
    if r.status != net.ST_DONE:
        return [f"copy job error {r.err}"]
    reads, recs, _, pauses = parse_out(r.out)
    bad = []
    if reads[0] != (host.A_ID, host.ID_VALUE):
        bad.append(f"ID {reads[0][1]:#x}")
    if reads[1][1] != 0:
        bad.append(f"ERR {reads[1][1]:#x}")
    nrec = npause = 0
    for l, s in enumerate(specs):
        per: dict[int, list[str]] = {}
        nfin = [0] * g.K
        for lane, w in recs:
            if lane != l:
                continue
            slot, kind, line = host.decode_tl_record(g, w, s["first"], len(s["m"].x0))
            per.setdefault(slot, []).append(line)
            nfin[slot] += kind == host.REC_FINAL
        got = [line for k in range(g.K) for line in per.get(k, [])]
        want = sim_tl.c_recs(s, cfg, nfin, False)
        nb = sum(a.split() != b.split() for a, b in zip(want, got)) + abs(len(want) - len(got))
        if nfin != [1] * g.K:
            bad.append(f"lane {l}: final records per slot {sorted(set(nfin))}, want 1")
        if nb:
            i = next((i for i in range(min(len(want), len(got))) if want[i].split() != got[i].split()), None)
            bad.append(f"lane {l}: {nb} records differ" + (f"; first: C {want[i]} / board {got[i]}" if i is not None else ""))
        nrec += len(got)
        npause += sum(pauses.get(l, [0]))
    print(f"  copy: {used} lanes, {nrec} records ({npause} pauses answered), "
          f"{'bit-exact' if not bad else 'DIFFERENT'}; ARM job {r.job_s:.3f} s")
    return bad


def check_moments(name, g, cfg, L, link, refill, batches, observables=False) -> list[str]:
    p, specs = program(name, g, cfg, L, L, refill, 2, observables)
    send_tables(specs[0]["m"], specs[0]["tl"], L, link)
    m, tl = specs[0]["m"], specs[0]["tl"]
    nsp = len(m.x0)
    width = nsp + len(tl.observables)
    nval = (tl.GN + 1) * width
    batches = min(batches, net.PROG_MAX_W // (10 * nval))
    if batches < 1:
        return ["grid exceeds moment memory"]
    r = net.run_job(link, net.encode(p.ops), nsp=nsp, cb=g.CB, batches=batches, nval=nval)
    if r.status != net.ST_DONE:
        return [f"moments job error {r.err}"]
    reads, _, counts, pauses = parse_out(r.out)
    bad = []
    if any(d != 0 for _, d in reads[2:]):
        bad.append(f"refill counters not 0: {[d for _, d in reads[2:]]}")
    samples = [[] for _ in range(tl.GN + 1)]           # per grid point (GN: T), every trajectory's counts
    ev = 0
    for l, s in enumerate(specs):
        c = list(counts.get(l, []))
        if sum(c) != g.K + refill:
            bad.append(f"lane {l}: {sum(c)} trajectories, want {g.K + refill}")
            continue
        for line in sim_tl.c_recs(s, cfg, c, False):
            v = line.split()
            kind = int(v[1])
            if kind == host.REC_PAUSE:
                continue
            row = [int(x) for x in v[11:11 + nsp]]
            if observables:
                row.extend([row[0] * row[-1], -0.25 * row[0]])
            samples[tl.GN if kind == host.REC_FINAL else int(v[2])].append(row)
            if kind == host.REC_FINAL:
                ev += int(v[4])
    worst = dict(n=0.0, mean=0.0, M2=0.0, M3=0.0, M4=0.0)
    used_pts = 0
    for k, rows in enumerate(samples):
        bb = [Moments(float(b[k * width, 0]), *(b[k * width:(k + 1) * width, q].copy() for q in range(1, 5)))
              for b in r.mom if b[k * width, 0] > 0]
        if not rows:
            if bb:
                bad.append(f"grid point {k}: the board has records, the C copy none")
            continue
        used_pts += 1
        # Compute central sums in translated coordinates. In the high-bit
        # case X*Y is near 2^32 with only a few counts of variation in Y.
        # Subtracting a rounded, unshifted mean biases the reference M3.
        values = np.asarray(rows, dtype=float)
        origin = np.rint(values.mean(axis=0))
        ref = Moments.from_samples(values - origin)
        for part in bb:
            part.mean -= origin
        got = Moments.merge_all(bb)
        got.mean += origin
        ref.mean += origin
        worst["n"] = max(worst["n"], abs(got.n - ref.n))
        sd = np.sqrt(ref.M2 / ref.n)
        scale = dict(mean=np.maximum.reduce([np.abs(ref.mean), sd, np.ones_like(sd)]), M2=np.maximum(ref.M2, 1.0),
                     M3=np.maximum.reduce([np.abs(ref.M3), 1e-3 * ref.n * sd ** 3, np.ones_like(sd)]),
                     M4=np.maximum(ref.M4, 1.0))
        for q in ("mean", "M2", "M3", "M4"):
            gap = float(np.max(np.abs(getattr(got, q) - getattr(ref, q)) / scale[q]))
            worst[q] = max(worst[q], gap) if np.isfinite(gap) else float("inf")
    if worst["n"]:
        bad.append(f"trajectory counts differ at some grid point (by {worst['n']:.0f})")
    if max(worst[q] for q in ("mean", "M2", "M3", "M4")) > 1e-9:
        bad.append(f"moments differ from the C copy: {worst}")
    if r.events != ev:
        bad.append(f"events {r.events} vs the C copy's {ev}")
    npause = sum(sum(v) for v in pauses.values())
    print(f"  moments: {L} lanes, {len(samples[-1])} trajectories x {used_pts} times x {width} outputs, {npause} pauses, "
          f"{r.records} records, {r.events} events; worst relative difference "
          + ", ".join(f"{k} {v:.1e}" for k, v in worst.items() if k != "n")
          + f"; ARM drain {r.drain_s:.3f} s ({r.records / max(r.drain_s, 1e-9):.3g} records/s), PC wall {r.wall_s:.3f} s")
    return bad


def check_dynamics(info):
    """Force the physical geometry, then test reset births against Poisson mod 5."""
    from ssafpga import Model, engines as E, supervise as S
    from ssafpga.lane_w5 import I

    # Put the ramp at the last reaction index and distribute its baseline
    # over all the other channels. This exercises both high index bits.
    count = info["M"] - 1
    rx = [I.Reaction(f"base{j}", {0: 1}, I.MassAction(2. / count, {}), "cell") for j in range(count)]
    rx.append(I.Reaction("ramp", {0: 1}, I.Program("time", [["t"], ["c", 3], ["*"]]), "cell"))
    ir = I.ModelIR("w5b_reset", ["X"], [0], rx, ["cell"], [I.Compartment("cell", 1.)],
                   events=[I.Event("reset", {"state": [["n", 0], ["c", 5], [">="]]},
                                   [I.Assignment("species", "0", [["c", 0]])])],
                   observables=[I.Observable("square", [["n", 0], ["n", 0], ["*"]])])
    model = Model(None, ROOT / "w5b_reset.xml", ir)
    grid = (0., .5, 1., 1.5, 2.)
    p, board = E.Problem(model, grid[-1], times=grid), E.Board()
    if info["image_id"] != board.image_id(p) or not board.probe(p):
        return ["could not confirm the revision 3 image and v5 job server"]
    prefs = S.Preferences(devices=("board",), n=4096 * info["lanes"], pilot_s=.25)
    res = S.run(model, p.T, prefs, seed=73, times=grid, force="board", verbose=False)
    if res.n < prefs.n or res.species != ["X", "square"] or np.any(res.stats["mean"][:2] != 0.):
        return ["unexpected ensemble size, outputs or initial record"]
    k = np.arange(96)
    values = np.column_stack([k % 5, (k % 5)**2])
    worst = 0.
    for t in grid[1:]:
        lam = 2*t + 1.5*t*t
        prob = np.array([math.exp(-lam)*lam**i/math.factorial(i) for i in range(len(k))])
        mu = prob @ values
        se = np.sqrt((prob @ ((values - mu)**2)) / res.n)
        z = np.abs(res.at(t)["stats"]["mean"] - mu) / se
        if not np.isfinite(z).all():
            return ["nonfinite reset result"]
        worst = max(worst, float(z.max()))
    print(f"reset supervisor: {res.n} trajectories, X and X squared, five times, worst gap {worst:.3f} SE")
    return [] if worst < 6 else ["reset means exceed six analytic standard errors"]


def check_supervisor(info):
    """Exercise the compiler, planner and output selection on the live image.
    Parallel A -> B channels give the same analytic binomial law at each lane size."""
    from ssafpga import Model, engines as E, supervise as S
    from ssafpga.lane_w5 import I

    m = info["M"]
    grid = [0., .5, 1., 1.5, 2.]
    ir = I.ModelIR("w5b_transfer", ["A", "B"], [8, 0],
                   [I.Reaction(f"move{j}", {0: -1, 1: 1}, I.MassAction(.75 / m, {0: 1}), "cell")
                    for j in range(m)], ["cell"] * 2, [I.Compartment("cell", 1.)],
                   events=[I.Event("start", {"time": 0.}, [I.Assignment("species", "0", [["c", 12]])])],
                   observables=[I.Observable("AB", [["n", 0], ["n", 1], ["*"]]),
                                I.Observable("signed", [["n", 1], ["n", 0], ["-"], ["c", .25], ["*"]])])
    model = Model(None, ROOT / "w5b_transfer.xml", ir)
    board = E.Board()
    p = E.Problem(model, grid[-1], times=grid)
    if info["image_id"] != board.image_id(p) or not board.probe(p):
        return ["the supervisor could not confirm the requested image and v5 job server"]
    prefs = S.Preferences(devices=("board",), n=4096 * info["lanes"], outputs=("signed", "AB"), pilot_s=.25)
    res = S.run(model, p.T, prefs, seed=73, times=grid, force="board", verbose=False)
    if res.species != list(prefs.outputs) or res.n < prefs.n or res.plan.engines != ["board"]:
        return ["unexpected supervisor outputs, ensemble size or engine"]
    if not np.array_equal(res.stats["mean"][:2], [-2., 0.]):
        return ["time zero must precede the initial assignment"]
    worst = 0.
    a = np.arange(13)
    values = np.column_stack([(12 - 2 * a) / 4, a * (12 - a)])
    for t in grid[1:]:
        q = math.exp(-.75 * t)
        prob = np.array([math.comb(12, k) * q**k * (1 - q)**(12-k) for k in range(13)])
        mu = prob @ values
        se = np.sqrt((prob @ ((values - mu)**2)) / res.n)
        z = np.abs(res.at(t)["stats"]["mean"] - mu) / se
        if not np.isfinite(z).all():
            return ["nonfinite supervisor result"]
        worst = max(worst, float(z.max()))
    print(f"supervisor: {res.n} trajectories, two observables, five times, worst mean gap {worst:.3f} SE")
    return [] if worst < 6 else ["observable means exceed six analytic standard errors"]


def check_laws(info):
    """Six Michaelis-Menten laws and a birth in ten parts, through the supervisor, against the master equation of the
    one species itself (a tridiagonal generator, solved numerically)."""
    from scipy.sparse import diags
    from scipy.sparse.linalg import expm_multiply

    from ssafpga import Model, engines as E, supervise as S
    from ssafpga.lane_w5 import I

    law = I.Program("rational", [["c", 25.0], ["n", 0], ["*"], ["c", 30.0], ["n", 0], ["+"], ["/"]])
    rx = [I.Reaction(f"use{j}", {0: -1}, law, "cell") for j in range(6)]
    rx += [I.Reaction(f"make{j}", {0: 1}, I.MassAction(9.0, {}), "cell") for j in range(10)]
    ir = I.ModelIR("rate_table_check", ["X"], [5], rx, ["cell"], [I.Compartment("cell", 1.)],
                   observables=[I.Observable("square", [["n", 0], ["n", 0], ["*"]])])
    model, grid = Model(None, ROOT / "rate_table_check.xml", ir), (0., 1., 2., 3., 4.)
    p, board = E.Problem(model, grid[-1], times=grid), E.Board()
    if info["image_id"] != board.image_id(p) or not board.probe(p):
        return ["could not confirm the rate-table image and v5 job server"]
    prefs = S.Preferences(devices=("board",), n=16384 * info["lanes"], pilot_s=.25)
    res = S.run(model, p.T, prefs, seed=73, times=grid, force="board", verbose=False)
    if res.n < prefs.n or res.species != ["X", "square"] or list(res.stats["mean"][:2]) != [5., 25.]:
        return ["unexpected ensemble size, outputs or initial record"]
    n = np.arange(700.)
    up, down = np.full(699, 90.), 150. * n[1:] / (30. + n[1:])
    out = np.append(up, 0.) + np.append(0., down)
    gen = diags([up, -out, down], [-1, 0, 1], format="csc")
    prob, worst = (n == 5).astype(float), 0.
    values = np.column_stack([n, n * n])
    for t in grid[1:]:
        prob = expm_multiply(gen, prob)
        mu = prob @ values
        se = np.sqrt((prob @ ((values - mu)**2)) / res.n)
        worst = max(worst, float(np.nan_to_num(np.abs(res.at(t)["stats"]["mean"] - mu) / se, nan=np.inf).max()))
    print(f"rate laws through the supervisor: {res.n} trajectories, mean and mean square at four times, "
          f"worst gap {worst:.2f} SE from the master equation")
    return [] if worst < 5 and abs(prob.sum() - 1) < 1e-9 else ["the means do not follow the master equation"]


def check_sums(info=None, engine="board"):
    """Tables of weighted sums (revision 5) through the board engine: a growing cell in which an enzyme made at a rate of
    two nonlinear factors converts a substrate, whose loss is inhibited by the product. Means against the master
    equation of the three species, integrated numerically with the volume's exact value at every step.
    engine="lane_c" checks the C copy instead (no board needed)."""
    from scipy.integrate import solve_ivp

    from ssafpga import Model, engines as E
    from ssafpga.lane_w5 import I

    n, v, c = (lambda i: ["n", i]), ["V", "cell"], (lambda x: ["c", x])  # noqa: E731
    mul, add, div = ["*"], ["+"], ["/"]
    convert = [c(2.5), n(1), mul, n(0), mul, c(10.0), v, mul, n(0), add, div]                        # 2.5 E S / (10 V + S)
    lose = [c(12.0), n(0), mul, c(8.0), v, mul, c(1.0), n(2), c(3.0), v, mul, div, add, mul, n(0), add, div]
    make = [c(6.0), n(0), mul, c(6.0), v, mul, n(0), add, div, c(1.0), n(2), c(4.0), v, mul, div, c(2.0), ["^"], add, div]
    ma = I.MassAction
    rx = [I.Reaction("convert", {0: -1, 2: 1}, I.Program("rational", convert), "cell"), I.Reaction("lose", {0: -1}, I.Program("rational", lose), "cell"),
          I.Reaction("make", {1: 1}, I.Program("rational", make), "cell"), I.Reaction("feed", {0: 1}, ma(8.0, {}, {"V:cell": 1.0}), "cell"),
          I.Reaction("e-", {1: -1}, ma(0.8, {1: 1}), "cell"), I.Reaction("p-", {2: -1}, ma(1.0, {2: 1}), "cell")]
    ir = I.ModelIR("weighted_sum_check", ["S", "E", "P"], [6, 3, 2], rx, ["cell"] * 3,
                   [I.Compartment("cell", 1.0, I.VolumeLaw("exponential", 0.35))],
                   observables=[I.Observable("SE", [n(0), n(1), mul]), I.Observable("PP", [n(2), n(2), mul])])
    model, grid = Model(None, ROOT / "weighted_sum_check.xml", ir), (1.0, 2.0, 3.0)
    p, board = E.Problem(model, grid[-1], times=grid), E.Board()
    if engine == "board" and (info["image_id"] != board.image_id(p) or not board.probe(p)):
        return ["could not confirm the weighted-sum image and v5 job server"]
    size = 131072
    if engine == "board":
        run = board.run(p, size, 73)
    else:
        run = E.LaneC().run(p, size, 73, threads=12)
    size, means = run.n, run.mom.mean.reshape(3, 5)
    s, e, q = np.meshgrid(np.arange(90.), np.arange(24.), np.arange(26.), indexing="ij")

    def rhs(t, y):
        y, V = y.reshape(s.shape), math.exp(0.35 * t)
        out = np.zeros_like(y)

        def move(rate, ds, de, dp):
            f = rate * y
            out[...] -= f                                         # what leaves the grid is lost, and checked below
            src = tuple(slice(max(0, -d), min(m, m - d)) for d, m in zip((ds, de, dp), y.shape))
            dst = tuple(slice(max(0, d), min(m, m + d)) for d, m in zip((ds, de, dp), y.shape))
            out[dst] += f[src]
        move(2.5 * e * s / (10 * V + s), -1, 0, 1)
        move(12 * s / (8 * V * (1 + q / (3 * V)) + s), -1, 0, 0)
        move(6 * s / (6 * V + s) / (1 + (q / (4 * V)) ** 2), 0, 1, 0)
        move(8 * V, 1, 0, 0)
        move(0.8 * e, 0, -1, 0)
        move(1.0 * q, 0, 0, -1)
        return out.ravel()
    y0 = np.zeros(s.shape)
    y0[6, 3, 2] = 1.0
    sol = solve_ivp(rhs, (0, 3), y0.ravel(), t_eval=grid, rtol=1e-8, atol=1e-12)
    values, worst = np.stack([a.ravel() for a in (s, e, q, s * e, q * q)], 1), 0.0
    for k, t in enumerate(grid):
        prob = sol.y[:, k]
        mu = prob @ values
        z = (means[k] - mu) / np.sqrt(prob @ (values - mu) ** 2 / size)
        worst = max(worst, float(np.nan_to_num(np.abs(z), nan=np.inf).max()))
    lost = abs(prob.sum() - 1)
    print(f"weighted sums in a growing cell, {engine}: {size} trajectories, five means at three times, worst gap "
          f"{worst:.2f} SE from the master equation (probability outside its grid {lost:.1e})")
    return [] if worst < 5 and lost < 1e-6 else ["the means do not follow the master equation"]


def main() -> int:
    global NW
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--image", type=Path, required=True)
    ap.add_argument("--program", action="store_true")
    ap.add_argument("--cases", nargs="+", choices=list(CASES | W5B_CASES | LAW_CASES), default=list(CASES))
    ap.add_argument("--w5b", action="store_true", help="include revision 3 ramp and count threshold cases")
    ap.add_argument("--copy-lanes", type=int, default=2)
    ap.add_argument("--refill", type=int, default=200)
    ap.add_argument("--batches", type=int, default=16)
    ap.add_argument("--observables", action="store_true", help="also check ARM observables (ssajob v5+)")
    a = ap.parse_args()
    if a.w5b:
        a.cases = list(dict.fromkeys([*a.cases, *W5B_CASES]))
    link = net.Link()
    if a.program or not net.serving(link):
        info = net.bring_up(a.image, link, program=True)
        print(f"brought up in {info['bring_up_s']:.1f} s")
    info = link.info()
    if a.observables and link.words(net.A_VERSION, 1)[0] < 5:
        ap.error("--observables requires ssajob version 5 or later")
    print("board:", {k: (hex(v) if k == "image_id" else v) for k, v in info.items()})
    L, M = info["lanes"], info["M"]
    if set(a.cases).intersection(W5B_CASES) and info["image_id"] not in (0x55A30000 | L << 8 | M, 0x55A40000 | L << 8 | M, 0x55A50000 | L << 8 | M):
        ap.error("ramp and threshold cases require a revision 3, 4 or 5 direct-lane image")
    g = host.Geometry(M, 16)
    NW = g.rec_words
    cfg = LaneConfig(count_bits=g.CB)
    fails = 0
    for name in a.cases:
        print(f"{name}:")
        bad = check_copy(name, g, cfg, L, link, min(a.copy_lanes, L))
        bad += check_moments(name, g, cfg, L, link, a.refill, a.batches, a.observables)
        for b in bad:
            print("  FAIL", b)
        fails += bool(bad)
        print("  PASS" if not bad else "  FAIL")
    print(f"{len(a.cases) - fails}/{len(a.cases)} cases pass")
    if a.observables and info["image_id"] >> 16 in (0x55A4, 0x55A5):
        bad = check_laws(info) if info["image_id"] >> 16 == 0x55A4 else check_sums(info)
        for b in bad:
            print("  FAIL", b)
        fails += bool(bad)
    elif a.observables:
        bad = check_dynamics(info) if a.w5b else check_supervisor(info)
        for b in bad:
            print("  FAIL", b)
        fails += bool(bad)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
