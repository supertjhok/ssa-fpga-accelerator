"""Spatial models as reaction networks: well-mixed compartments (voxels) on a grid, joined by diffusion hops.

The reaction-diffusion master equation (RDME) on a lattice is itself a chemical master equation: species x
voxels, with each reaction copied into every voxel and diffusion of species s as first-order hops
A_s@v -> A_s@w to each neighbour w at rate k_s = D_s / h^2. So every tool in study/ (netstat, hybrid,
tauleap, MFK) and the lane C model run on it unchanged. See study/spatial.md.

Volume scaling when one well-mixed volume is split into V voxels of equal size (c is the stochastic constant):
zero-order c / V, first-order c, bimolecular c * V (A + B and 2A alike).

    from spatial import compartmentalize
    net = compartmentalize(Model.load(...).network, shape=(4, 4), hop={"A": 2.0}, init="uniform")
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "stage0"))
import bngnet  # noqa: E402


def neighbours(shape: tuple[int, ...]) -> list[list[int]]:
    """Face neighbours of every voxel (row-major index), reflecting boundaries (no wrap)."""
    cells = list(itertools.product(*[range(n) for n in shape]))
    index = {c: i for i, c in enumerate(cells)}
    out = []
    for c in cells:
        nb = []
        for d in range(len(shape)):
            for s in (-1, 1):
                q = list(c); q[d] += s
                if 0 <= q[d] < shape[d]:
                    nb.append(index[tuple(q)])
        out.append(nb)
    return out


def compartmentalize(net: "bngnet.Network", shape: tuple[int, ...], hop: dict[str, float],
                     init: str | dict[str, list[int]] = "uniform", where: dict[int, list[int]] | None = None,
                     scale_volume: bool = True, name: str | None = None,
                     moves: list[tuple[str, int, int, float]] = ()) -> "bngnet.Network":
    """Copy `net` into every voxel of a grid `shape` and add diffusion hops.

    hop: species name -> hop rate to EACH neighbour (D / h^2); species not listed do not move.
    init: "uniform" (each species' x0 split as evenly as possible, remainder to the first voxels),
          "first" (everything in voxel 0), or {species name: per-voxel counts}.
    where: reaction index -> voxels it exists in (default: all), e.g. a source in one corner.
    moves: extra directed transport (species, from voxel, to voxel, rate), e.g. nuclear export.
    """
    V = 1
    for n in shape:
        V *= n
    N = len(net.species)
    nb = neighbours(shape)
    sid = {s: i for i, s in enumerate(net.species)}
    species = [f"{s}@{v}" for v in range(V) for s in net.species]   # index v * N + i
    x0 = [0] * (V * N)
    for i, s in enumerate(net.species):
        if isinstance(init, dict) and s in init:
            counts = list(init[s])
        elif init == "first":
            counts = [net.x0[i]] + [0] * (V - 1)
        else:
            q, r = divmod(net.x0[i], V)
            counts = [q + (1 if v < r else 0) for v in range(V)]
        for v in range(V):
            x0[v * N + i] = counts[v]
    rx = []
    for j, r in enumerate(net.reactions):
        order = r.order()
        f = (1.0 / V if order == 0 else V ** (order - 1)) if scale_volume else 1.0
        for v in (where or {}).get(j, range(V)):
            rx.append(bngnet.Reaction(reactants={v * N + s: n for s, n in r.reactants.items()},
                                      products={v * N + s: n for s, n in r.products.items()},
                                      c=r.c * f, k_bng=r.k_bng, rate_expr=r.rate_expr, name=f"{r.name}@{v}"))
    for s, k in hop.items():
        i = sid[s]
        for v in range(V):
            for w in nb[v]:
                rx.append(bngnet.Reaction(reactants={v * N + i: 1}, products={w * N + i: 1}, c=k, k_bng=k,
                                          rate_expr=str(k), name=f"hop_{s}_{v}_{w}"))
    for s, v, w, k in moves:
        i = sid[s]
        rx.append(bngnet.Reaction(reactants={v * N + i: 1}, products={w * N + i: 1}, c=k, k_bng=k,
                                  rate_expr=str(k), name=f"hop_{s}_{v}_{w}"))
    tag = "x".join(map(str, shape))
    return bngnet.Network(name=name or f"{net.name}_{tag}", species=species, x0=x0, reactions=rx, params=dict(net.params))


class Spatial:
    """Model-like wrapper (name, network) accepted by the study drivers' run() functions."""

    def __init__(self, network: "bngnet.Network"):
        self.network = network

    @property
    def name(self) -> str:
        return self.network.name

    @property
    def species(self) -> list[str]:
        return list(self.network.species)


def is_diffusion(r: "bngnet.Reaction") -> bool:
    return r.name.startswith("hop_")


def os_input(net: "bngnet.Network", shape: tuple[int, ...], hop: dict[str, float],
             init: str | dict[str, list[int]] = "uniform", where: dict[int, list[int]] | None = None,
             scale_volume: bool = True) -> str:
    """Input text for spatial_os.c: the base network once, with per-voxel initial counts, volume-scaled
    constants, reaction voxel sets and hop rates. Same conventions as compartmentalize()."""
    V = 1
    for n in shape:
        V *= n
    N = len(net.species)
    full = compartmentalize(net, shape, {}, init=init, scale_volume=scale_volume)
    L = [f"{len(net.reactions)} {N} {V} {len(shape)}", " ".join(map(str, shape))]
    for v in range(V):
        L.append(" ".join(str(full.x0[v * N + i]) for i in range(N)))
    for j, r in enumerate(net.reactions):
        order = r.order()
        f = (1.0 / V if order == 0 else V ** (order - 1)) if scale_volume else 1.0
        re, nt = sorted(r.reactants.items()), sorted(r.net().items())
        w = (where or {}).get(j)
        L.append(" ".join(map(str, [repr(r.c * f), len(re), *[x for p in re for x in p], len(nt),
                                    *[x for p in nt for x in p], len(w) if w else 0, *(w or [])])))
    L.append(" ".join(repr(float(hop.get(s, 0.0))) for s in net.species))
    return "\n".join(L) + "\n"


def run_os(net, shape, hop, T, dt, n=1000, init="uniform", where=None, seed=1, threads=20) -> dict:
    """Run study/spatial_os.exe; returns its JSON."""
    import json, subprocess, tempfile
    sys.path.insert(0, str(ROOT))
    from ssafpga import config
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(os_input(net, shape, hop, init, where))
        path = f.name
    try:
        r = subprocess.run([str(Path(__file__).resolve().parent / "spatial_os.exe"), path, f"{T:g}", str(n), str(seed),
                            f"{dt:g}", str(threads)], capture_output=True, text=True, env=config.tool_env())
    finally:
        Path(path).unlink()
    if r.returncode:
        raise SystemExit(r.stderr)
    return json.loads(r.stdout)
