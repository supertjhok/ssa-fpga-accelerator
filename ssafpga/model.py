"""Reaction-network models: load a BioNetGen .net or SBML file, inspect it, export it."""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

from .config import ROOT

for _d in ("stage0", "stage1", "stage2", "compiler"):
    if str(ROOT / _d) not in sys.path:
        sys.path.insert(0, str(ROOT / _d))

import bngnet  # noqa: E402

# Lane sizes of the board images (reactions, species) and lanes per image: stage3/README.md.
IMAGES = {(16, 16): 10, (24, 16): 7, (32, 16): 5}


@dataclass(frozen=True)
class Reaction:
    """One lane channel: propensity c * prod_i C(x_i, n_i) (canonical form, C = binomial)."""
    reactants: dict[str, int]
    products: dict[str, int]
    c: float

    @property
    def change(self) -> dict[str, int]:
        """Net change of each species when the reaction fires (zeros left out)."""
        d = {s: self.products.get(s, 0) - self.reactants.get(s, 0) for s in {**self.reactants, **self.products}}
        return {s: v for s, v in sorted(d.items()) if v}

    def __str__(self) -> str:
        def side(d: dict[str, int]) -> str:
            return " + ".join((f"{n} " if n > 1 else "") + s for s, n in d.items()) or "0"
        return f"{side(self.reactants)} -> {side(self.products)}   c = {self.c:.6g}"


class Model:
    """A reaction network as the hardware lane sees it: species with initial counts, and reactions
    of order <= 2 in the canonical stochastic form.

    >>> m = Model.load("stage0/models/vilar_oscillator.net")
    >>> m.n_reactions, m.n_species, m.lane_size
    (16, 9, (16, 16))
    """

    def __init__(self, network: "bngnet.Network", path: Path):
        self.network = network
        self.path = path

    @classmethod
    def load(cls, path: str | Path, **sbml_options) -> "Model":
        """Load a BioNetGen .net, or an SBML file (.xml or .sbml). SBML options are those of
        compiler/sbml_import.py: substance_units, literal, convention. SBML reactions the lane cannot
        take (order 3 and up, rational laws, rules, events) raise an error naming them."""
        path = Path(path).resolve()
        if path.suffix.lower() in (".xml", ".sbml"):
            from sbml_import import load_lane_network
            return cls(load_lane_network(path, **sbml_options), path)
        return cls(bngnet.read_net(path), path)

    @property
    def name(self) -> str:
        return self.network.name

    @property
    def species(self) -> list[str]:
        return list(self.network.species)

    @property
    def x0(self) -> dict[str, int]:
        return dict(zip(self.network.species, self.network.x0))

    @property
    def reactions(self) -> list[Reaction]:
        sp = self.network.species
        return [Reaction({sp[i]: n for i, n in sorted(r.reactants.items())},
                         {sp[i]: n for i, n in sorted(r.products.items())}, r.c) for r in self.network.reactions]

    @property
    def n_species(self) -> int:
        return len(self.network.species)

    @property
    def n_reactions(self) -> int:
        return len(self.network.reactions)

    @property
    def max_order(self) -> int:
        return max((r.order() for r in self.network.reactions), default=0)

    @property
    def lane_size(self) -> tuple[int, int] | None:
        """The smallest board lane size (reactions, species) that holds the model, or None."""
        if self.max_order > 2:
            return None
        for (m, n) in IMAGES:
            if self.n_reactions <= m and self.n_species <= n:
                return (m, n)
        return None

    @property
    def image(self) -> str | None:
        """Name of the board image for this model's lane size (stage3/build/<name>)."""
        s = self.lane_size
        return None if s is None else f"img_{IMAGES[s]}x{s[0]}x{s[1]}"

    def compiled(self, count_bits: int = 17):
        """The fixed-point form the lane runs (stage1 CompiledModel) and its LaneConfig."""
        from ssa_model.lane_a import CompiledModel, LaneConfig
        cfg = LaneConfig(count_bits=count_bits)
        return CompiledModel.from_network(self.network, cfg.Mc), cfg

    def info(self) -> dict:
        size = self.lane_size
        return {"name": self.name, "path": str(self.path), "species": self.n_species,
                "reactions": self.n_reactions, "max_order": self.max_order,
                "lane_size": list(size) if size else None, "image": self.image,
                "lanes_per_image": IMAGES[size] if size else None, "x0": self.x0}

    def to_sbml(self, out: str | Path, style: str = "stochastic", volume: float = 1e-15) -> Path:
        """Write the model as SBML Level 3 (compiler/sbml_export.py)."""
        from sbml_export import export
        out = Path(out)
        out.write_text(export(self.network, style=style, volume=volume), encoding="utf-8")
        return out

    def __repr__(self) -> str:
        return f"Model({self.name!r}: {self.n_species} species, {self.n_reactions} reactions)"
