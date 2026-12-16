"""Supervisor on a lattice problem: reversible binding A + B <-> C on 4^3 voxels (spatial_bench.py
part C, 1e5 copies). The exact engines run the expanded network (64 x 3 species, 1,152 hop
reactions); the operator-split engine runs the lattice directly.

Usage: python study/supervise_spatial.py [ACCURACY] [N]
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "stage0"))
import bngnet                                           # noqa: E402  (stage0)
from spatial import Spatial, compartmentalize          # noqa: E402

from ssafpga import engines as E, supervise as S        # noqa: E402

# as study/spatial_bench.py (which runs its benchmark on import)
D = {"A": 1.0, "B": 1.0, "C": 0.5}


def rx(re, pr, c, name=""):
    return bngnet.Reaction(reactants=re, products=pr, c=c, k_bng=c, rate_expr=repr(c), name=name)


def binding(n0, c_on):
    return bngnet.Network(name=f"bind{n0}", species=["A", "B", "C"], x0=[n0, n0, 0],
                          reactions=[rx({0: 1, 1: 1}, {2: 1}, c_on, "on"), rx({2: 1}, {0: 1, 1: 1}, 1.0, "off")],
                          params={})


acc = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
n = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
k = 4
shape = (k, k, k)
hop = {s: D[s] * k * k for s in D}
base = binding(100000, 1e-5)
net = compartmentalize(base, shape, hop)
r = S.run(Spatial(net), 1.0, S.Preferences(accuracy=acc, weight=0.5, n=n), lattice=E.Lattice(base, shape, hop))
print(r.report(top=6))
