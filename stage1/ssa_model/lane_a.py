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
