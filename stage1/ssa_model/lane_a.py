"""Bit-exact reference model of a Design A lane (docs/design_space.md §3): direct method, all
propensities recomputed every event, integer arithmetic only.

Per trajectory the hardware holds: counts x (count_bits each), time t (64-bit fixed point, Ft
fractional bits), and a xoroshiro128** state. One event, exactly as computed here:

 1. Propensities. For each reaction j:  P_j = C_j * h_j(x), an integer, where
      h_j = 1 | x_a | x_a * x_b | x_a (x_a - 1) / 2,
    optionally rounded to Hm significant bits (half up) before the multiply, so that one DSP
    (25 x 18) can form P_j. Hm = 0 keeps h_j exact.
    and c_j = C_j * 2^ce_j, with C_j an Mc-bit mantissa (top bit set).
    So a_j = P_j * 2^ce_j exactly, up to the rounding of c_j to Mc bits.
 2. Shared exponent. E = max_j (bitlen(P_j) + ce_j) over P_j > 0. Each A_j is P_j * 2^(W - E + ce_j),
    truncated (floor). So 0 <= A_j < 2^W, a_j ~= A_j * 2^(E - W), and A0 = sum_j A_j < M * 2^W.
    E is recomputed every event, so it can rise and fall (the lesson of FDFD_PE's stall).
    Guard: with Emin the smallest bitlen(P_j) + ce_j over P_j > 0, an event with E - Emin > W - 20
    counts in gap_exceeded: some propensity kept fewer than 20 bits (relative error > 2^-20).
 3. Waiting time.
    - r1 = next64(). U = (r1 >> 11) + 1, in [1, 2^53]. L = -ln(U / 2^53) from the NegLog unit
      (FL fractional bits).
    - (R, n) = Recip(A0), so 1/A0 ~= R * 2^-FR * 2^-(n-1).
    - tau = L * R * 2^(Ft - FL - FR - (n-1) + W - E), rounded to the time LSB.
    - If t + tau >= T_end the trajectory ends with its current state. tau == 0 counts as a stall.
 4. Selection. r2 = next64(). target = floor(r2 * A0 / 2^64), in [0, A0). mu is the first j whose
    prefix sum A_0 + ... + A_j exceeds target. Exact given the A_j.
    With Wsel > 0 the multiply uses only the top Wsel bits of r2 and of A0 (a Wsel x Wsel multiplier):
      s = max(0, bitlen(A0) - Wsel);  target = ((r2 >> (64 - Wsel)) * (A0 >> s) >> Wsel) << s.
    Each reaction's selection probability then changes by at most about 2^-(Wsel-1).
    With Wtau > 0 the waiting-time product uses L and R rounded to Wtau significant bits.
 5. Update: x += net stoichiometry of mu; t += tau.

Draw order per event is fixed: r1 (time), then r2 (selection). When the trajectory ends at step 3,
r2 is not drawn.

Statistics kept for the precision study: stalls; reactions with P_j > 0 truncated to A_j == 0;
widths of h, P and A0; the range of E; counts that overflow count_bits or go negative.
"""
from __future__ import annotations

import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

from .funcunit import NegLog, Recip
from .xoroshiro import Stream, stream_state, stream_states

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "stage0"))
import bngnet  # noqa: E402

from . import rate_table  # noqa: E402


@dataclass
class LaneConfig:
    """Number formats. Defaults are the formats chosen by the precision study (README); the
    near-exact reference is W=52, Mc=24, Hm=Wsel=Wtau=0."""
    W: int = 48                 # propensity alignment width (bits of the largest A_j)
    Mc: int = 17                # rate-constant mantissa bits
    count_bits: int = 24        # species count width; exceeding it is flagged, never wrapped
    Hm: int = 24                # significant bits kept in h_j (round half up); 0 = exact
    Wsel: int = 48              # bits of r and of A0 used by the selection multiply; 0 = 64 x full
    Wtau: int = 24              # significant bits of L and R in the waiting-time product; 0 = full
    Ft: int | None = None       # time fraction bits; None: as many as fit T_end in 63 bits
    neglog: NegLog = field(default_factory=NegLog)
    recip: Recip = field(default_factory=Recip)


@dataclass
class CompiledModel:
    name: str
    species: list[str]
    x0: list[int]
    C: list[int]                # rate-constant mantissas
    ce: list[int]               # exponents: c_j = C_j * 2^ce_j
    reac: list[tuple]           # per reaction: () | ((s,1),) | ((s,1),(s2,1)) | ((s,2),)
    net: list[list[tuple[int, int]]]
    c_rel_err: list[float]
    # reactions 0 .. len(tables) - 1 read a rate table of their one reactant's count (rate_table.py;
    # timeline mode of a lane built with that many table slots)
    tables: list = field(default_factory=list)
    # rate_table.Arg per table, with weights per window in Timeline.wt (lanes of revision 5); empty: every table
    # reads its reaction's one reactant with weight 1
    args: list = field(default_factory=list)

    @classmethod
    def from_network(cls, nw: "bngnet.Network", Mc: int) -> "CompiledModel":
        C, ce, err, reac, net = [], [], [], [], []
        for r in nw.reactions:
            if r.order() > 2:
                raise ValueError("Design A handles reactions of order <= 2")
            m, e = math.frexp(r.c)                  # c = m * 2^e, m in [0.5, 1)
            Cj = int(round(m * (1 << Mc)))
            ej = e - Mc
            if Cj == 1 << Mc:                       # rounding carried into the next binade
                Cj >>= 1
                ej += 1
            C.append(Cj)
            ce.append(ej)
            err.append(abs(Cj * 2.0 ** ej - r.c) / r.c)
            reac.append(tuple(sorted(r.reactants.items())))
            net.append(sorted(r.net().items()))
        return cls(nw.name, list(nw.species), list(nw.x0), C, ce, reac, net, err)

    @classmethod
    def from_net_file(cls, path: str | Path, Mc: int | None = None) -> "CompiledModel":
        """A BioNetGen .net or an SBML file (.xml, .sbml; compiler/sbml_import.py). Mc defaults to
        LaneConfig's, so a model and a config built with defaults agree."""
        path = Path(path)
        Mc = LaneConfig.Mc if Mc is None else Mc
        if path.suffix.lower() in (".xml", ".sbml"):
            sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "compiler"))
            from sbml_import import load_lane_network
            return cls.from_network(load_lane_network(path), Mc)
        return cls.from_network(bngnet.read_net(path), Mc)


def round_sig(h: int, bits: int) -> int:
    """h rounded half up to `bits` significant bits (0: unchanged)."""
    if bits <= 0:
        return h
    s = h.bit_length() - bits
    if s <= 0:
        return h
    return ((h + (1 << (s - 1))) >> s) << s


def propensity(model: CompiledModel, j: int, x: list[int], C: int, Hm: int, wt=None) -> int:
    """P_j before its exponent ce_j: the constant times the rounded count product, or the rate table's rule
    (rate_table.py). wt: the window's weights, (wa, wb) per table."""
    if j >= len(model.tables):
        return C * round_sig(_h(model.reac[j], x), Hm)
    if not model.args:
        m, s = model.tables[j](x[model.reac[j][0][0]])
        return C * m << s

    def read(k):
        g = model.args[k]
        return model.tables[k].at(rate_table.argument(*wt[k], x[g.a], x[g.b] if g.b >= 0 else 0))
    g = model.args[j]
    m, s = read(j)
    if g.mode == 2:
        m2, s2 = read(j + 1)
        return (m2 >> 7) * m << s + s2 + 7
    return (round_sig(C * x[g.m], 17) if g.mode else C) * m << s


def _h(reac: tuple, x: list[int]) -> int:
    if not reac:
        return 1
    if len(reac) == 2:
        return x[reac[0][0]] * x[reac[1][0]]
    s, n = reac[0]
    v = x[s]
    return v if n == 1 else v * (v - 1) >> 1


@dataclass
class TrajStats:
    events: int = 0
    stalls: int = 0
    truncated_to_zero: int = 0
    max_h_bits: int = 0
    max_P_bits: int = 0
    max_A0_bits: int = 0
    E_min: int = 1 << 30
    E_max: int = -(1 << 30)
    count_overflow: int = 0
    negative: int = 0
    absorbed: bool = False
    t_final: int = 0            # time (integer, Ft fraction bits) of the last event
    gap_exceeded: int = 0       # events where a nonzero propensity kept < 20 bits (E - Emin > W - 20)


def simulate(model: CompiledModel, cfg: LaneConfig, stream: Stream, T_end: float,
             max_events: int | None = None) -> tuple[list[int], TrajStats]:
    """One trajectory to T_end. Returns (state at T_end, statistics).

    The stream is left where the next trajectory of the same slot starts (slot refill, stage 3):
    the state at the start of the final event attempt (the one that ends the trajectory: time
    beyond T_end, or absorbed), advanced by two draws, whatever that attempt consumed. The
    hardware computes exactly that state at every event.
    """
    if model.tables:
        raise ValueError("rate tables run in timeline mode (simulate_tl)")
    Ft = cfg.Ft if cfg.Ft is not None else 62 - max(1, math.ceil(math.log2(T_end + 1)))
    T_int = int(round(T_end * (1 << Ft)))
    W, FL, FR = cfg.W, cfg.neglog.F, cfg.recip.F
    x = list(model.x0)
    t = 0
    st = TrajStats()
    M = len(model.C)
    cmax = (1 << cfg.count_bits) - 1
    while max_events is None or st.events < max_events:
        s_att = (stream.s0, stream.s1)
        # 1. propensities
        P = [model.C[j] * round_sig(_h(model.reac[j], x), cfg.Hm) for j in range(M)]
        E = Emin = None
        for j in range(M):
            if P[j] > 0:
                e = P[j].bit_length() + model.ce[j]
                E = e if E is None or e > E else E
                Emin = e if Emin is None or e < Emin else Emin
        if E is None:
            st.absorbed = True
            _finish(stream, s_att)
            break
        if E - Emin > cfg.W - 20:
            st.gap_exceeded += 1
        # 2. shared exponent
        A = []
        for j in range(M):
            p = P[j]
            if p == 0:
                A.append(0)
                continue
            sh = W - E + model.ce[j]
            a = p << sh if sh >= 0 else p >> (-sh)
            if a == 0:
                st.truncated_to_zero += 1
            A.append(a)
        A0 = sum(A)
        # 3. waiting time
        U = (stream.next64() >> 11) + 1
        L = cfg.neglog(U)
        R, n = cfg.recip(A0)
        sh = Ft - FL - FR - (n - 1) + W - E
        prod = round_sig(L, cfg.Wtau) * round_sig(R, cfg.Wtau)
        tau = prod << sh if sh >= 0 else (prod + (1 << (-sh - 1))) >> (-sh)
        if t + tau >= T_int:
            _finish(stream, s_att)
            break
        if tau == 0:
            st.stalls += 1
        # 4. selection
        r2 = stream.next64()
        if cfg.Wsel > 0:
            ssel = max(0, A0.bit_length() - cfg.Wsel)
            target = (((r2 >> (64 - cfg.Wsel)) * (A0 >> ssel)) >> cfg.Wsel) << ssel
        else:
            target = (r2 * A0) >> 64
        acc = 0
        mu = M - 1
        for j in range(M):
            acc += A[j]
            if acc > target:
                mu = j
                break
        # 5. update
        for s, d in model.net[mu]:
            v = x[s] + d
            if v < 0:
                st.negative += 1
            if v > cmax:
                st.count_overflow += 1
            x[s] = v
        t += tau
        st.events += 1
        # statistics
        st.max_P_bits = max(st.max_P_bits, max(P).bit_length())
        st.max_A0_bits = max(st.max_A0_bits, A0.bit_length())
        st.E_min, st.E_max = min(st.E_min, E), max(st.E_max, E)
    st.t_final = t
    return x, st


def _finish(stream: Stream, s_att: tuple[int, int]) -> None:
    stream.s0, stream.s1 = s_att
    stream.next64()
    stream.next64()


def run_sequence(model: CompiledModel, cfg: LaneConfig, T_end: float, n: int, seed: int = 1,
                 index: int = 0) -> tuple[list[list[int]], list[TrajStats]]:
    """n trajectories back to back on stream `index`, as one slot runs them with refill."""
    s0, s1 = stream_state(seed, index)
    stream = Stream(s0, s1)
    finals, stats = [], []
    for _ in range(n):
        xf, st = simulate(model, cfg, stream, T_end)
        finals.append(xf)
        stats.append(st)
    return finals, stats


def run_ensemble(model: CompiledModel, cfg: LaneConfig, T_end: float, ntraj: int, seed: int = 1,
                 first: int = 0) -> tuple[list[list[int]], list[TrajStats]]:
    """Trajectories first .. first+ntraj-1 (stream i = seed state jumped 2^64 * i)."""
    states = stream_states(seed, first + ntraj, first)
    finals, stats = [], []
    for s0, s1 in states:
        xf, st = simulate(model, cfg, Stream(s0, s1), T_end)
        finals.append(xf)
        stats.append(st)
    return finals, stats


def export_text(model: CompiledModel, cfg: LaneConfig, T_end: float) -> str:
    """Everything the C copy needs, as whitespace-separated integers (and a few names).

    Layout:
      LANE_A 3
      W Mc count_bits Ft T_int Hm Wsel Wtau
      neglog: xin k degree D F G ln2  then 2^k rows of (degree+1) coefficients
      recip:  xin k degree D F G      then 2^k rows of (degree+1) coefficients
      M N, x0 (N values)
      per reaction: C ce nreac (s n)*nreac nnet (s d)*nnet
    """
    Ft = cfg.Ft if cfg.Ft is not None else 62 - max(1, math.ceil(math.log2(T_end + 1)))
    T_int = int(round(T_end * (1 << Ft)))
    out = ["LANE_A 3", f"{cfg.W} {cfg.Mc} {cfg.count_bits} {Ft} {T_int} {cfg.Hm} {cfg.Wsel} {cfg.Wtau}"]
    for unit, extra in ((cfg.neglog.ln1p, [cfg.neglog.ln2]), (cfg.recip.inv1p, [])):
        out.append(" ".join(map(str, [unit.xin, unit.k, unit.degree, unit.D, unit.F, unit.G, *extra])))
        out += [" ".join(map(str, c)) for c in unit.coefs]
    out.append(f"{len(model.C)} {len(model.x0)}")
    out.append(" ".join(map(str, model.x0)))
    for j in range(len(model.C)):
        r = [model.C[j], model.ce[j], len(model.reac[j])]
        for s, n in model.reac[j]:
            r += [s, n]
        r.append(len(model.net[j]))
        for s, d in model.net[j]:
            r += [s, d]
        out.append(" ".join(map(str, r)))
    return "\n".join(out) + "\n"


# ---- timeline mode (docs/board_tier1.md) -------------------------------------------------------
NEVER = (1 << 64) - 1           # a stop that never comes (saturated time)
FINAL, GRID, PAUSE = 0, 1, 2    # record kinds
STATE_PAUSE = 512              # action index outside the 9-bit window table
K_WIN, K_GRID, K_END = 0, 1, 2  # stop kinds


@dataclass
class Timeline:
    """Per-lane schedule. Times are lane integers (Ft fraction bits). C[w][j], ce[w][j]: the rate
    constants of window w; D[w]: its length (NEVER: unbounded); pause[w]: the slot pauses where
    window w ends and the ARM applies actions[w]; wrap[w]: the window after w is WRAP0, not w + 1.
    G0, DG, GN: GN grid times G0 + k DG (GN = 0: no grid). dseed: the ARM's division streams."""
    C: list[list[int]]
    ce: list[list[int]]
    D: list[int]
    pause: list[bool]
    wrap: list[bool]
    G0: int = NEVER
    DG: int = 0
    GN: int = 0
    WRAP0: int = 0
    actions: dict = field(default_factory=dict)
    dseed: int = 0
    observables: list = field(default_factory=list)  # ARM codes in output order
    trigger: tuple[int, int, bool] | None = None    # species, cut, below (else >=)
    ramp: tuple[int, bool] | None = None             # reaction, falling (else rising)
    wt: list = field(default_factory=list)           # [w][table] = (wa, wb), with CompiledModel.args

    @classmethod
    def single(cls, model: CompiledModel, G0: int = NEVER, DG: int = 0, GN: int = 0) -> "Timeline":
        """One unbounded window with the model's own constants (a plain time course)."""
        return cls([list(model.C)], [list(model.ce)], [NEVER], [False], [False], G0, DG, GN)


def sat_add(a: int, b: int) -> int:
    return min(a + b, NEVER)


def stop_of(g: int, nb: int, T: int) -> tuple[int, int]:
    """Stop kind and time: window ends first at ties (hybrid.c applies divisions and time events
    before it records a grid time), then grid times before T, then T."""
    if nb <= g and nb <= T:
        return K_WIN, nb
    if g < T:
        return K_GRID, g
    return K_END, T


@dataclass
class Record:
    kind: int
    k: int                      # grid index (GRID, FINAL) or the window that ended (PAUSE)
    x: tuple
    t: int
    stats: tuple                # events, stalls, trunc0, neg, ovf, gapx
    absorbed: bool


def _stats_tuple(st: TrajStats) -> tuple:
    return (st.events, st.stalls, st.truncated_to_zero, st.negative, st.count_overflow, st.gap_exceeded)


def simulate_tl(model: CompiledModel, cfg: LaneConfig, tl: Timeline, stream: Stream, dstream: Stream,
                T_end: float, out: list) -> None:
    """One trajectory in timeline mode, from x0 at t = 0 to its FINAL record at T_end. Appends its
    records to `out`. A pause applies the ARM's actions at once (the slot's own sequence does not
    depend on when the ARM resumes it). `stream` is left where the slot's next trajectory starts,
    `dstream` where its next division draws."""
    from .arm_w5 import apply_actions
    cmax = (1 << cfg.count_bits) - 1
    gen = tl_slot(model, cfg, tl, stream, T_end, list(model.x0))
    rec = next(gen)
    while True:
        out.append(rec)
        if rec.kind == FINAL:
            gen.close()
            return
        if rec.kind == PAUSE:
            x = list(rec.x)
            apply_actions(tl.actions.get(rec.k, []), x, dstream, cmax)
            rec = gen.send(x)
        else:
            rec = next(gen)


def tl_slot(model: CompiledModel, cfg: LaneConfig, tl: Timeline, stream: Stream, T_end: float, x: list[int]):
    """One slot in timeline mode as a generator of its records. After a PAUSE record the caller sends
    the counts the slot resumes with (the RESUME's load); after GRID it calls next(); FINAL ends it."""
    Ft = cfg.Ft if cfg.Ft is not None else 62 - max(1, math.ceil(math.log2(T_end + 1)))
    T_int = int(round(T_end * (1 << Ft)))
    W, FL, FR = cfg.W, cfg.neglog.F, cfg.recip.F
    M = len(model.C)
    cmax = (1 << cfg.count_bits) - 1
    x = list(x)
    if tl.ramp and cfg.Wsel != 48:
        raise ValueError("linear thinning needs the low 16 bits of r2")
    def active():
        i, cut, below = tl.trigger
        return (x[i] < cut) == below
    t = 0
    st = TrajStats()
    g, k = (tl.G0 if tl.GN > 0 else NEVER), 0
    w = 0
    nb = sat_add(0, tl.D[0])
    while True:
        s_att = (stream.s0, stream.s1)
        C, ce = tl.C[w], tl.ce[w]
        P = [propensity(model, j, x, C[j], cfg.Hm, tl.wt[w] if tl.wt else None) for j in range(M)]
        E = Emin = None
        for j in range(M):
            if P[j] > 0:
                e = P[j].bit_length() + ce[j]
                E = e if E is None or e > E else E
                Emin = e if Emin is None or e < Emin else Emin
        kind, stop = stop_of(g, nb, T_int)
        cross = E is None
        if not cross:
            if E - Emin > cfg.W - 20:
                st.gap_exceeded += 1
            A = []
            for j in range(M):
                p = P[j]
                if p == 0:
                    A.append(0)
                    continue
                sh = W - E + ce[j]
                a = p << sh if sh >= 0 else p >> (-sh)
                if a == 0:
                    st.truncated_to_zero += 1
                A.append(a)
            A0 = sum(A)
            U = (stream.next64() >> 11) + 1
            L = cfg.neglog(U)
            R, n = cfg.recip(A0)
            sh = Ft - FL - FR - (n - 1) + W - E
            prod = round_sig(L, cfg.Wtau) * round_sig(R, cfg.Wtau)
            tau = prod << sh if sh >= 0 else (prod + (1 << (-sh - 1))) >> (-sh)
            cross = t + tau >= stop
        if cross:
            absorbed = E is None
            _finish(stream, s_att)
            t = stop
            if kind == K_GRID:
                yield Record(GRID, k, tuple(x), t, _stats_tuple(st), absorbed)
                k += 1
                g = NEVER if k >= tl.GN else sat_add(g, tl.DG)
            elif kind == K_WIN:
                if tl.pause[w]:
                    x = list((yield Record(PAUSE, w, tuple(x), t, _stats_tuple(st), absorbed)))
                w = tl.WRAP0 if tl.wrap[w] else w + 1
                nb = sat_add(nb, tl.D[w])
            else:
                yield Record(FINAL, k, tuple(x), t, _stats_tuple(st), absorbed)
                return
            continue
        if tau == 0:
            st.stalls += 1
        r2 = stream.next64()
        if cfg.Wsel > 0:
            ssel = max(0, A0.bit_length() - cfg.Wsel)
            target = (((r2 >> (64 - cfg.Wsel)) * (A0 >> ssel)) >> cfg.Wsel) << ssel
        else:
            target = (r2 * A0) >> 64
        acc = 0
        mu = M - 1
        for j in range(M):
            acc += A[j]
            if acc > target:
                mu = j
                break
        t += tau
        if tl.ramp and mu == tl.ramp[0]:
            rising = (t << 17) >= T_int * (2 * (r2 & 65535) + 1)
            if rising == tl.ramp[1]:
                continue  # rejected candidate still consumes time and both draws
        before = tl.trigger and active()
        for s, d in model.net[mu]:
            v = x[s] + d
            if v < 0:
                st.negative += 1
            if v > cmax:
                st.count_overflow += 1
            x[s] = v
        st.events += 1
        if tl.trigger and not before and active():
            x = list((yield Record(PAUSE, STATE_PAUSE, tuple(x), t, _stats_tuple(st), False)))


def run_sequence_tl(model: CompiledModel, cfg: LaneConfig, tl: Timeline, T_end: float, n: int, seed: int = 1,
                    index: int = 0) -> list[Record]:
    """n trajectories back to back on stream `index` (a slot with refill): all their records, in order."""
    from .arm_w5 import dstream_state
    stream = Stream(*stream_state(seed, index))
    ds = Stream(*dstream_state(tl.dseed, index))
    out: list[Record] = []
    for _ in range(n):
        simulate_tl(model, cfg, tl, stream, ds, T_end, out)
    return out


def _code_text(code) -> str:
    return " ".join(f"{op} {float(a).hex()}" for op, a in code)


def export_text_tl(model: CompiledModel, cfg: LaneConfig, tl: Timeline, T_end: float) -> str:
    """LANE_A 4: export_text's content (window 0's constants as the reactions' C, ce), then

      TL G0 DG GN WRAP0 NW dseed
      per window: D pause wrap  C_0 ce_0 ... C_{M-1} ce_{M-1}
      NACT (pause windows with actions), then per window: w nactions, and per action
        D n s...                         (divide)
        A n (s len (op arg)*len)*n       (assign; arg as a C99 hex float)
    LANE_A 5 adds a word count and the ARM observable program after the actions.
    LANE_A 6 also appends the trigger and ramp fields to the TL header.
    LANE_A 7 is LANE_A 6 followed by the rate tables of reactions 0 .. n - 1: n and the entries per
    table, then per entry c0 c1 c2 s.
    LANE_A 8 is LANE_A 7 followed by a b mode m of each table and, per window, wa wb of each table.
    """
    version = 8 if model.args else 7 if model.tables else 6 if tl.trigger or tl.ramp else 5 if tl.observables else 4
    base = export_text(model, cfg, T_end).replace("LANE_A 3", f"LANE_A {version}", 1)
    out = [base.rstrip("\n"), f"TL {tl.G0} {tl.DG} {tl.GN} {tl.WRAP0} {len(tl.D)} {tl.dseed}"]
    if version >= 6:
        i, cut, below = tl.trigger or (-1, 0, False)
        j, falling = tl.ramp or (-1, False)
        out[-1] += f" {i} {cut} {int(below)} {j} {int(falling)}"
    for w in range(len(tl.D)):
        r = [tl.D[w], int(tl.pause[w]), int(tl.wrap[w])]
        for j in range(len(model.C)):
            r += [tl.C[w][j], tl.ce[w][j]]
        out.append(" ".join(map(str, r)))
    from .arm_w5 import Divide
    acts = {w: a for w, a in tl.actions.items() if a}
    out.append(str(len(acts)))
    for w in sorted(acts):
        out.append(f"{w} {len(acts[w])}")
        for a in acts[w]:
            if isinstance(a, Divide):
                out.append("D " + " ".join(map(str, [len(a.species), *a.species])))
            else:
                parts = [f"A {len(a.targets)}"]
                for s, c in zip(a.targets, a.codes):
                    parts.append(f"{s} {len(c)} {_code_text(c)}")
                out.append(" ".join(parts))
    if version >= 5:
        words = observable_blob(tl)
        out.append(" ".join(map(str, [len(words), *words])))
    if version >= 7:
        out.append(f"{len(model.tables)} {len(model.tables[0].rows)}")
        out += [" ".join(map(str, r)) for tab in model.tables for r in tab.rows]
    if version >= 8:
        out += [f"{g.a} {g.b} {g.mode} {g.m}" for g in model.args]
        out += [" ".join(f"{a} {b}" for a, b in row) for row in tl.wt]
    return "\n".join(out) + "\n"


def _code_words(codes):
    import struct
    for code in codes:
        yield len(code)
        for op, arg in code:
            yield op
            yield from struct.unpack("<II", struct.pack("<d", float(arg)))


def observable_blob(tl: Timeline) -> list[int]:
    return [len(tl.observables), *_code_words(tl.observables)] if tl.observables else []


def action_blob(tl: Timeline) -> tuple[list[int], list[int]]:
    """The ARM's form of the pause actions (include/ssa_w5.h; the C copy's loader builds the same):
    (aoff per window, all ones for none; the flat blob of 32-bit words)."""
    from .arm_w5 import Divide
    aoff, blob = [0xFFFFFFFF] * (STATE_PAUSE + 1 if tl.trigger else len(tl.D)), []
    for w in sorted(w for w, a in tl.actions.items() if a):
        aoff[w] = len(blob)
        acts = tl.actions[w]
        blob.append(len(acts))
        for a in acts:
            if isinstance(a, Divide):
                blob += [0, len(a.species), *a.species]
            else:
                blob += [1, len(a.targets), *a.targets]
                blob.extend(_code_words(a.codes))
    return aoff, blob
