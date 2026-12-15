#!/usr/bin/env python3
"""DSP48E1 count of one Design A lane, from the number formats of the bit-exact model.

Rule: an unsigned a x b multiply on DSP48E1 (25 x 18 signed, i.e. 24 x 17 unsigned per slice) takes
ceil(a/24) * ceil(b/17) slices, choosing the cheaper orientation. Multiplies by small constants or
below 6 x 6 bits go to LUTs (counted as 0 DSP). Shifters, adders, comparators and the prefix tree are
LUT logic and are not counted here. This is a first-order estimate for comparing formats; stage 2
replaces it with synthesis.

Per reaction j (the lane computes all M every clock):
  order 2, A + B : x_a * x_b (count x count), then * C_j (h width or Hm) x Mc
  order 2, 2A    : x (x - 1) (count x count), then * C_j
  order 1        : x * C_j (count x Mc, or Hm x Mc)
  order 0        : constant, no multiply
Per lane: -ln u and 1/A Horner steps (coefficient width x D, degree steps each), L x R, and the
selection multiply r x A0.

Usage: python stage1/cost_a.py MODEL.net [MODEL.net ...]
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ssa_model.funcunit import NegLog, Recip  # noqa: E402

sys.path.insert(0, str(HERE.parent / "stage0"))
import bngnet  # noqa: E402


def dsp(a: int, b: int) -> int:
    if a <= 0 or b <= 0 or min(a, b) <= 6:
        return 0
    return min(math.ceil(a / 24) * math.ceil(b / 17), math.ceil(b / 24) * math.ceil(a / 17))


def lane_dsp(nw, count_bits: int, Mc: int, Hm: int, Wsel: int, Wtau: int, nl: NegLog, rc: Recip) -> dict:
    per_reaction = 0
    for r in nw.reactions:
        o = r.order()
        if o == 0:
            continue
        hw = count_bits if o == 1 else 2 * count_bits
        prod = dsp(count_bits, count_bits) if o == 2 else 0
        per_reaction += prod + dsp(min(hw, Hm) if Hm else hw, Mc)
    fu = 0
    for unit in (nl.ln1p, rc.inv1p):
        w = unit.coef_widths()
        fu += sum(dsp(w[i], unit.D) for i in range(1, unit.degree + 1))
    Lw = (nl.F + 6) if not Wtau else Wtau
    Rw = (rc.F + 1) if not Wtau else Wtau
    tau = dsp(Lw, Rw)
    sel = dsp(Wsel, Wsel) if Wsel else dsp(64, 64)
    return {"reactions": per_reaction, "func_units": fu, "tau": tau, "select": sel,
            "total": per_reaction + fu + tau + sel}


def main() -> int:
    nl, rc = NegLog(), Recip()
    configs = {
        "full (current reference)": dict(count_bits=32, Mc=24, Hm=0, Wsel=0, Wtau=0),
        "24-bit counts": dict(count_bits=24, Mc=24, Hm=0, Wsel=0, Wtau=0),
        "trimmed: 24-bit counts, Hm 24, Mc 17, Wsel 32, Wtau 32": dict(count_bits=24, Mc=17, Hm=24, Wsel=32, Wtau=32),
        "lean: 20-bit counts, Hm 17, Mc 17, Wsel 24, Wtau 24": dict(count_bits=20, Mc=17, Hm=17, Wsel=24, Wtau=24),
        "previous pick: 24-bit counts, Hm 24, Mc 17, Wsel 32, Wtau 24": dict(count_bits=24, Mc=17, Hm=24, Wsel=32, Wtau=24),
        "RECOMMENDED: 24-bit counts, Hm 24, Mc 17, Wsel 48, Wtau 24": dict(count_bits=24, Mc=17, Hm=24, Wsel=48, Wtau=24),
        "RECOMMENDED, 17-bit counts": dict(count_bits=17, Mc=17, Hm=24, Wsel=48, Wtau=24),
    }
    for path in sys.argv[1:] or [str(HERE.parent / "third_party/catalyst_models/multistate.net")]:
        nw = bngnet.read_net(Path(path))
        xmax = max(nw.x0)
        print(f"{nw.name}: M = {len(nw.reactions)}, N = {len(nw.species)}, max initial count {xmax} "
              f"({xmax.bit_length()} bits)")
        for name, c in configs.items():
            d = lane_dsp(nw, nl=nl, rc=rc, **c)
            lanes = 720 // d["total"]
            print(f"  {name:55s} DSP/lane {d['total']:4d} (reactions {d['reactions']}, -ln/recip {d['func_units']}, "
                  f"tau {d['tau']}, select {d['select']})  -> {lanes} lanes in 720 DSP")
    return 0


if __name__ == "__main__":
    sys.exit(main())
