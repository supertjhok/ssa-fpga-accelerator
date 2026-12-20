"""Specification of the voxel-slot lane's diffusion unit (docs/voxel_lane.md): one Strang half step of
operator-split RDME on the counts of the lane's slots (slot = voxel), in integers only. The RTL
(stage2/rtl/diffuse_unit.sv) and the C copy (study/voxel_lane.c, SPEC mode) match it bit for bit.

Per voxel v, in species order i, for every species that hops and has n = x[v][i] > 0:
    L = BIN(n, leave table of (i, m))                       m = number of face neighbours of v
    rem = L; for the neighbours w_0..w_{m-1} of v in direction order (-a, +a, -b, +b, -c, +c):
        k = BIN(rem, split table of m - u) for u < m - 1, else rem;   flow v -> w_u of species i = k; rem -= k
All draws of the job (v, i) come from its own xoroshiro128** stream (the diffusion unit's RNG memory, one
state per voxel and species; the lane's reaction streams are separate), one 64-bit output per draw, in that
order; BIN(0, .) draws nothing. Jobs are therefore independent of each other: the hardware may run them in any
order and interleaving. Then x' = x - outflow + inflow for every voxel at once.

BIN(n, t), table t = (p_fix, v_fix, n_norm, alias rows):
    n < n_norm (always when n <= 16): the sum of ALIAS(t, 16) over the full chunks of 16, then ALIAS(t, n mod 16)
        if nonzero; ALIAS(t, c): u = out >> 32 (32 bits); col = u >> 27; f = u & (2^27 - 1);
        k = col if f < thr[c][col] else alias[c][col]. Row c is Bin(c, p_fix / 2^32) as integer masses that
        sum to 2^32 (exact rationals, largest remainder), split by Vose's method into 32 columns of 2^27.
    otherwise one normal draw: u as above; z = ZT[j] + ((ZT[j+1] - ZT[j]) (2 w + 1) >> 17) with j = u >> 22,
        w = (u >> 6) & 0xFFFF (z in units of 2^-24); sigma = SQRT(n v_fix) (units 2^-20);
        k = (n p_fix 2^12 + z sigma + 2^43) >> 44, clamped to [0, n].
ZT: the inverse normal CDF at the bin edges j/1024 (the ends at 1/4 and 1023.75 bins), round(. 2^24).
SQRT(s): s normalised by an even shift into [2^22, 2^24), a = top 8 bits, linear interpolation in SQ
(round(sqrt(a 2^16) 2^4), a = 64..256) on the low 16 bits, shifted back by half the shift.
"""
from __future__ import annotations

import itertools
from fractions import Fraction
from math import comb
from statistics import NormalDist

from .xoroshiro import step

CH = 16           # chunk: alias rows Bin(c, p), c = 1..16
COLS = 32
CAP = 1 << 27     # column mass (32 columns x 2^27 = 2^32)
ZB = 10
ONE = 1 << 32


def masses(c: int, p_fix: int) -> list[int]:
    """Bin(c, p_fix / 2^32) as integer masses summing to exactly 2^32: floors of the exact probabilities,
    the remainder to the largest fractional parts (ties: lower k)."""
    den = ONE ** c
    exact = [comb(c, k) * p_fix ** k * (ONE - p_fix) ** (c - k) for k in range(c + 1)]   # / den, times 2^32
    fl = [e * ONE // den for e in exact]
    rem = [e * ONE - f * den for e, f in zip(exact, fl)]
    short = ONE - sum(fl)
    for k in sorted(range(c + 1), key=lambda k: (-rem[k], k))[:short]:
        fl[k] += 1
    assert sum(fl) == ONE
    return fl


def alias_row(w: list[int]) -> list[tuple[int, int]]:
    """Vose's alias method in integers: 32 columns of mass 2^27; entry (thr, alias), thr in [0, 2^27]."""
    w = list(w) + [0] * (COLS - len(w))
    thr, al = [CAP] * COLS, list(range(COLS))
    small = [k for k in range(COLS) if w[k] < CAP]
    large = [k for k in range(COLS) if w[k] >= CAP]
    while small and large:
        s, l = small.pop(), large.pop()
        thr[s], al[s] = w[s], l
        w[l] -= CAP - w[s]
        (small if w[l] < CAP else large).append(l)
    return list(zip(thr, al))


def table(p: float | Fraction, mu0: float = 10.0) -> dict:
    """A binomial table for probability p (the ARM builds these per species, neighbour count and step)."""
    p_fix = min(ONE, max(0, round(p * ONE)))
    pf = Fraction(p_fix, ONE)
    v_fix = round(pf * (1 - pf) * ONE)
    n_norm = CH + 1 if pf == 0 else max(CH + 1, int(mu0 / pf) + 1)
    return dict(p_fix=p_fix, v_fix=v_fix, n_norm=min(n_norm, (1 << 17)), rows=[alias_row(masses(c, p_fix)) for c in range(1, CH + 1)])


def _zt() -> list[int]:
    nd = NormalDist()
    N = 1 << ZB
    return [round(nd.inv_cdf((0.25 if j == 0 else N - 0.25 if j == N else j) / N) * (1 << 24)) for j in range(N + 1)]


def _sq() -> list[int]:
    from math import isqrt
    # round(sqrt(a 2^16) 2^4) = round(sqrt(a 2^24)), exactly: isqrt of 4 a 2^24, then halve with rounding
    return [(isqrt(a << 26) + 1) >> 1 for a in range(256 + 1)]


ZT = _zt()
SQ = _sq()


def sqrt_t(s: int) -> int:
    if s <= 0:
        return 0
    sh = s.bit_length() - 24
    if sh & 1:
        sh += 1
    f = s >> sh if sh >= 0 else s << -sh
    a, lo = f >> 16, f & 0xFFFF
    r = SQ[a] + (((SQ[a + 1] - SQ[a]) * lo) >> 16)
    h = sh // 2
    return r << h if h >= 0 else r >> -h


class Rng:
    """One job's stream: the (voxel, species) xoroshiro128** state."""
    def __init__(self, s0: int, s1: int):
        self.s0, self.s1, self.draws = s0, s1, 0

    def u32(self) -> int:
        out, self.s0, self.s1 = step(self.s0, self.s1)
        self.draws += 1
        return out >> 32


def alias_draw(row, u: int) -> int:
    col, f = u >> 27, u & (CAP - 1)
    thr, al = row[col]
    return col if f < thr else al


def normal_draw(n: int, t: dict, u: int) -> int:
    j, w = u >> 22, (u >> 6) & 0xFFFF
    z = ZT[j] + (((ZT[j + 1] - ZT[j]) * (2 * w + 1)) >> 17)
    sg = sqrt_t(n * t["v_fix"])
    k = (n * t["p_fix"] * (1 << 12) + z * sg + (1 << 43)) >> 44
    return min(max(k, 0), n)


def binom(n: int, t: dict, g: Rng, cnt: dict | None = None) -> int:
    if n <= 0:
        return 0
    if n < t["n_norm"]:
        k = 0
        full, r = divmod(n, CH)
        for _ in range(full):
            k += alias_draw(t["rows"][CH - 1], g.u32())
        if r:
            k += alias_draw(t["rows"][r - 1], g.u32())
        if cnt is not None:
            cnt["alias"] = cnt.get("alias", 0) + full + (1 if r else 0)
        return k
    if cnt is not None:
        cnt["normal"] = cnt.get("normal", 0) + 1
    return normal_draw(n, t, g.u32())


def neighbours(shape) -> list[list[int]]:
    """Face neighbours in direction order (-a, +a, -b, +b, -c, +c), reflecting boundaries; row-major voxels.
    Same order as compiler/lattice.py and study/spatial.py."""
    cells = list(itertools.product(*[range(n) for n in shape]))
    index = {c: i for i, c in enumerate(cells)}
    out = []
    for c in cells:
        nb = []
        for d in range(len(shape)):
            for s in (-1, 1):
                q = list(c)
                q[d] += s
                if 0 <= q[d] < shape[d]:
                    nb.append(index[tuple(q)])
        out.append(nb)
    return out


def table_key(t: dict) -> tuple:
    """Fixed probability determines variance and alias rows. Cutover may vary with mu0."""
    return t["p_fix"], t["n_norm"]


def split_tables(mu0: float = 10.0) -> dict[int, dict]:
    """The fixed split tables: p = 1/r for r = 2..6 remaining neighbours."""
    return {r: table(Fraction(1, r), mu0) for r in range(2, 7)}


def leave_tables(q: list[float], ms, mu0: float = 10.0) -> dict[tuple[int, int], dict]:
    """Leave tables per (species, neighbour count): p = min(m q_i, 1), q_i = 1 - exp(-k_i h) (0: no hop)."""
    return {(i, m): table(min(1.0, m * qi), mu0) for i, qi in enumerate(q) if qi > 0 for m in sorted(set(ms))}


def half_step(x: list[list[int]], rngs: list[list[Rng]], nbr: list[list[int]], hop: list[bool],
              leave: dict, split: dict, cnt: dict | None = None):
    """One diffusion half step. x[v][i] counts (updated in place); rngs[v][i] advanced. Returns flows
    {(v, w, i): k} for the checks."""
    V, N = len(x), len(x[0])
    dx = [[0] * N for _ in range(V)]
    flows = {}
    for v in range(V):
        m = len(nbr[v])
        for i in range(N):
            g, n = rngs[v][i], x[v][i]
            if not hop[i] or n == 0 or m == 0:
                continue
            L = binom(n, leave[(i, m)], g, cnt)
            if L == 0:
                continue
            dx[v][i] -= L
            rem = L
            for u, w in enumerate(nbr[v]):
                k = rem if u == m - 1 else binom(rem, split[m - u], g, cnt)
                if k:
                    dx[w][i] += k
                    flows[(v, w, i)] = k
                rem -= k
    for v in range(V):
        for i in range(N):
            x[v][i] += dx[v][i]
    return flows


def thin_table(mu0: float = 10.0) -> dict:
    """Division's table: p = 1/2."""
    return table(Fraction(1, 2), mu0)


def thin(x: list[list[int]], jobs: list[Rng], species: list[int], t: dict, cnt: dict | None = None) -> None:
    """Division (the unit's thin pass): for every voxel v and the r-th species i of `species`, L = BIN(x[v][i],
    t) molecules go to the other daughter: x[v][i] -= L. The job (v, r) is j = v H + r (H = len(species)) and
    draws from jobs[j], the unit's RNG memory by job index (the diffusion's jobs share it: job v H' + r' of a
    half step with H' hopping species). One draw sequence per job, as a leave draw; nothing is split."""
    H = len(species)
    for v in range(len(x)):
        for r, i in enumerate(species):
            x[v][i] -= binom(x[v][i], t, jobs[v * H + r], cnt)


def export_tables(leave: dict, split: dict, nspecies: int) -> str:
    """Text for study/voxel_lane.c SPEC mode: NT tables (p_fix v_fix n_norm, then 16 x 32 "thr alias"), ZT,
    SQ, the species count, the leave map [i][m] (m = 0..6; -1 none) and the split map [r] (r = 0..6)."""
    tabs, idx = [], {}
    for key, t in list(leave.items()) + [(("s", r), t) for r, t in split.items()]:
        idx[key] = len(tabs)
        tabs.append(t)
    L = [str(len(tabs))]
    for t in tabs:
        L.append(f"{t['p_fix']} {t['v_fix']} {t['n_norm']}")
        for row in t["rows"]:
            L.append(" ".join(f"{a} {b}" for a, b in row))
    L.append(" ".join(map(str, ZT)))
    L.append(" ".join(map(str, SQ)))
    L.append(str(nspecies))
    L.append(" ".join(str(idx.get((i, m), -1)) for i in range(nspecies) for m in range(7)))
    L.append(" ".join(str(idx.get(("s", r), -1)) for r in range(7)))
    return "\n".join(L) + "\n"
