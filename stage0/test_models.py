#!/usr/bin/env python3
"""Small networks with exact answers, written as BioNetGen .net files so the whole conversion path
(bngnet.py, and each engine's propensity convention) is under test.

- birth_death:   0 -> A (k_b), A -> 0 (g). Stationary law Poisson(k_b/g): mean = var = k_b/g.
- dimerisation:  2A -> B, B -> 2A, closed (A + 2B = n_tot). The stationary law follows from detailed
  balance, so mean and variance of A are exact. In the .net file the 2A -> B rate is written as
  "0.5*kf" (BioNetGen's symmetry factor), so the canonical constant is c_f = kf: an engine that gets the
  A + A convention wrong is off by a factor of 2 in c_f and fails the check.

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


def dimerisation_exact() -> dict:
    """Stationary law of b (number of B); A = n_tot - 2b. Canonical c_f = kf (see module doc)."""
    bmax = DIM_NTOT // 2
    w = [1.0]
    for b in range(bmax):
        a = DIM_NTOT - 2 * b
        fwd = DIM_KF * a * (a - 1) / 2          # c_f * C(A, 2)
        rev = DIM_KR * (b + 1)                  # c_r * (B + 1)
        w.append(w[-1] * fwd / rev)
    z = sum(w)
    p = [x / z for x in w]
    mA = sum(pi * (DIM_NTOT - 2 * b) for b, pi in enumerate(p))
    vA = sum(pi * (DIM_NTOT - 2 * b - mA) ** 2 for b, pi in enumerate(p))
    mB = sum(pi * b for b, pi in enumerate(p))
    vB = sum(pi * (b - mB) ** 2 for b, pi in enumerate(p))
    return {"mean": [mA, mB], "var": [vA, vB]}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "birth_death.net").write_text(BIRTH_DEATH)
    (OUT / "dimerisation.net").write_text(DIMERISATION)
    exact = {
        # Trash is a placeholder species (never produced): mean = var = 0
        "birth_death": {"mean": [100.0, 0.0], "var": [100.0, 0.0], "t_relax": 1 / 0.1},
        "dimerisation": {**dimerisation_exact(), "t_relax": 1.0},
    }
    (OUT / "exact.json").write_text(json.dumps(exact, indent=1))
    print(json.dumps(exact))
    return 0


if __name__ == "__main__":
    sys.exit(main())
