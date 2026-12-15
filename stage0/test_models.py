#!/usr/bin/env python3
"""Small networks with exact answers, written as BioNetGen .net files so the whole conversion path
(bngnet.py, and each engine's propensity convention) is under test.

- birth_death:   0 -> A (k_b), A -> 0 (g). Stationary law Poisson(k_b/g): mean = var = k_b/g.
- two_stage:     0 -> M (kr), M -> 0 (gr), M -> M + P (kp), P -> 0 (gp). M ~ Poisson(kr/gr);
  <P> = (kp/gp) <M>; protein Fano factor 1 + kp/(gr + gp) (thesis eqs. 7.16-7.19 are its limits;
  general form Thattai & van Oudenaarden 2001).
- telegraph:     Off -> On (ka), On -> Off (ga), one gene. On-fraction D = ka/(ka + ga) (thesis eq. 7.15).
- isomerisation: A -> B (kf), B -> A (kb), A + B = n. A ~ Binomial(n, kb/(kf + kb)).
  two_stage, telegraph and isomerisation start at their stationary means, so a few relaxation times
  of burn-in suffice.
- dimerisation:  2A -> B, B -> 2A, closed (A + 2B = n_tot). The stationary law follows from detailed
  balance, so mean and variance of A are exact. In the .net file the 2A -> B rate is written as
  "0.5*kf" (BioNetGen's symmetry factor), so the canonical constant is c_f = kf: an engine that gets the
  A + A convention wrong is off by a factor of 2 in c_f and fails the check.

Time-dependent versions (sensitive to waiting-time errors, which a stationary law hardly sees):
- birth_death_t5:            birth_death from A = 0, evaluated at T = 5: A ~ Poisson(100 (1 - e^-0.5)).
- isomerisation_transient:   A = 100000, B = 0 at t = 0, evaluated at T = 0.3: each molecule is
  independent, so A ~ Binomial(n, p(T)), p(t) = kb/(kf+kb) + kf/(kf+kb) e^-(kf+kb)t.
Entries with "net" and "T" in exact.json name the .net file to run and the evaluation time.

Stress versions for the precision study (large counts, so rounding in the datapath can show):
- isomerisation_big: n = 100000 (h ~ 2^17).
- dimerisation_big:  n_tot = 4000 (C(A, 2) ~ 2^20); exact law again by detailed balance.

Writes the .net files into third_party/converted/tests and prints the exact moments as JSON.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "third_party" / "converted" / "tests"

BIRTH_DEATH = """begin parameters
    1 kb 10
    2 g  0.1
end parameters
begin species
    1 A() 0
    2 Trash() 0
end species
begin reactions
    1 0 1 kb
    2 1 0 g
end reactions
begin groups
    1 A 1
end groups
"""

KR, GR, KP, GP = 10.0, 1.0, 4.0, 0.2
TWO_STAGE = f"""begin parameters
    1 kr {KR}
    2 gr {GR}
    3 kp {KP}
    4 gp {GP}
end parameters
begin species
    1 M() {int(KR / GR)}
    2 P() {int(KP / GP * KR / GR)}
end species
begin reactions
    1 0 1 kr
    2 1 0 gr
    3 1 1,2 kp
    4 2 0 gp
end reactions
"""

KA, GA = 1.0, 3.0
TELEGRAPH = f"""begin parameters
    1 ka {KA}
    2 ga {GA}
end parameters
begin species
    1 Off() 1
    2 On() 0
end species
begin reactions
    1 1 2 ka
    2 2 1 ga
end reactions
"""

KF, KB, NISO = 1.0, 2.0, 100
ISOMERISATION = f"""begin parameters
    1 kf {KF}
    2 kb {KB}
end parameters
begin species
    1 A() {round(NISO * KB / (KF + KB))}
    2 B() {NISO - round(NISO * KB / (KF + KB))}
end species
begin reactions
    1 1 2 kf
    2 2 1 kb
end reactions
"""

DIM_KF, DIM_KR, DIM_NTOT = 0.02, 1.0, 40
DIMERISATION = f"""begin parameters
    1 kf {DIM_KF}
    2 kr {DIM_KR}
end parameters
begin species
    1 A() {DIM_NTOT}
    2 B() 0
end species
begin reactions
    1 1,1 2 0.5*kf
    2 2 1,1 kr
end reactions
begin groups
    1 A 1
    2 B 2
end groups
"""


def dimerisation_exact(kf: float = None, kr: float = None, ntot: int = None) -> dict:
    """Stationary law of b (number of B); A = n_tot - 2b. Canonical c_f = kf (see module doc).
    Computed in log space, so large n_tot does not overflow."""
    kf, kr, ntot = kf or DIM_KF, kr or DIM_KR, ntot or DIM_NTOT
    bmax = ntot // 2
    lw = [0.0]
    for b in range(bmax):
        a = ntot - 2 * b
        fwd = kf * a * (a - 1) / 2              # c_f * C(A, 2)
        rev = kr * (b + 1)                      # c_r * (B + 1)
        lw.append(lw[-1] + math.log(fwd / rev) if fwd > 0 else -math.inf)
    top = max(lw)
    w = [math.exp(v - top) for v in lw]
    z = sum(w)
    p = [x / z for x in w]
    mA = sum(pi * (ntot - 2 * b) for b, pi in enumerate(p))
    vA = sum(pi * (ntot - 2 * b - mA) ** 2 for b, pi in enumerate(p))
    mB = sum(pi * b for b, pi in enumerate(p))
    vB = sum(pi * (b - mB) ** 2 for b, pi in enumerate(p))
    return {"mean": [mA, mB], "var": [vA, vB]}


def _dim_net(kf: float, kr: float, ntot: int) -> str:
    return f"""begin parameters
    1 kf {kf}
    2 kr {kr}
end parameters
begin species
    1 A() {ntot}
    2 B() 0
end species
begin reactions
    1 1,1 2 0.5*kf
    2 2 1,1 kr
end reactions
"""


def _iso_net(kf: float, kb: float, n: int) -> str:
    a0 = round(n * kb / (kf + kb))
    return f"""begin parameters
    1 kf {kf}
    2 kb {kb}
end parameters
begin species
    1 A() {a0}
    2 B() {n - a0}
end species
begin reactions
    1 1 2 kf
    2 2 1 kb
end reactions
"""


BIG_N, BIGD_KF, BIGD_KR, BIGD_NTOT = 100_000, 0.001, 1.0, 4000


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "birth_death.net").write_text(BIRTH_DEATH)
    (OUT / "dimerisation.net").write_text(DIMERISATION)
    (OUT / "two_stage.net").write_text(TWO_STAGE)
    (OUT / "telegraph.net").write_text(TELEGRAPH)
    (OUT / "isomerisation.net").write_text(ISOMERISATION)
    (OUT / "isomerisation_big.net").write_text(_iso_net(KF, KB, BIG_N))
    (OUT / "dimerisation_big.net").write_text(_dim_net(BIGD_KF, BIGD_KR, BIGD_NTOT))
    (OUT / "isomerisation_transient.net").write_text(_iso_net(KF, KB, BIG_N).replace(
        f"1 A() {round(BIG_N * KB / (KF + KB))}", f"1 A() {BIG_N}").replace(
        f"2 B() {BIG_N - round(BIG_N * KB / (KF + KB))}", "2 B() 0"))
    lam = 100.0 * (1 - math.exp(-0.5))
    pt = KB / (KF + KB) + KF / (KF + KB) * math.exp(-(KF + KB) * 0.3)
    m, p_mean = KR / GR, KP / GP * KR / GR
    piso = KB / (KF + KB)
    D = KA / (KA + GA)
    exact = {
        # Trash is a placeholder species (never produced): mean = var = 0
        "birth_death": {"mean": [100.0, 0.0], "var": [100.0, 0.0], "t_relax": 1 / 0.1},
        "dimerisation": {**dimerisation_exact(), "t_relax": 1.0},
        "two_stage": {"mean": [m, p_mean], "var": [m, p_mean * (1 + KP / (GR + GP))], "t_relax": 1 / GP},
        "telegraph": {"mean": [1 - D, D], "var": [D * (1 - D), D * (1 - D)], "t_relax": 1 / (KA + GA)},
        "isomerisation": {"mean": [NISO * piso, NISO * (1 - piso)],
                          "var": [NISO * piso * (1 - piso)] * 2, "t_relax": 1 / (KF + KB)},
        "isomerisation_big": {"mean": [BIG_N * piso, BIG_N * (1 - piso)],
                              "var": [BIG_N * piso * (1 - piso)] * 2, "t_relax": 1 / (KF + KB), "stress": True},
        "birth_death_t5": {"net": "birth_death", "T": 5.0, "mean": [lam, 0.0], "var": [lam, 0.0], "t_relax": 10.0},
        "isomerisation_transient": {"T": 0.3, "mean": [BIG_N * pt, BIG_N * (1 - pt)],
                                    "var": [BIG_N * pt * (1 - pt)] * 2, "t_relax": 1 / (KF + KB)},
        "dimerisation_big": {**dimerisation_exact(BIGD_KF, BIGD_KR, BIGD_NTOT), "t_relax": 1.0, "stress": True},
    }
    (OUT / "exact.json").write_text(json.dumps(exact, indent=1))
    print(json.dumps(exact))
    return 0


if __name__ == "__main__":
    sys.exit(main())
