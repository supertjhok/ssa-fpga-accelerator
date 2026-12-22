"""Reaction-network models: load a BioNetGen .net or SBML file, inspect it, export it.

Every model carries the model IR (compiler/ir.py), v2 for discrete models and v3 for explicit
rate rules. It includes compartments, reactions, events, observables and unsupported features. The
mass-action network of stage 0 (`.network`), which today's engines take, exists only for *plain*
models: constant volumes, mass action, no events. For any other model `.network` raises, so an
engine that does not understand growth, rate laws or events can never run it silently wrong
(docs/work_plan.md: the supervisor routes such models to the engines that cover them, W2-W5).
"""
from __future__ import annotations

import sys
from functools import cached_property, lru_cache
from dataclasses import dataclass
from pathlib import Path

from .config import ROOT

# Editable installs also need the study namespace when invoked outside the checkout.
for _d in ("", "stage0", "stage1", "stage2", "compiler"):
    if str(ROOT / _d) not in sys.path:
        sys.path.insert(0, str(ROOT / _d))

import bngnet  # noqa: E402
import ir as _ir  # noqa: E402

# Lane sizes of the board images (reactions, species) and lanes per image: stage3/README.md.
IMAGES = {(16, 16): 9, (24, 16): 7, (32, 16): 5}       # W5 images (16 x 16 was 10 lanes before W5)


class NotPlainModel(ValueError):
    """The model needs features (growth, division, rate laws, events, ...) that the mass-action
    network form cannot express."""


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


# Retain only the last two parsed files. Read the actual text on every
# load, including same-size edits with unchanged file timestamps.
_net_template = lru_cache(maxsize=2)(bngnet.parse_net)


def _copy_network(source):
    return bngnet.Network(source.name, source.species.copy(), source.x0.copy(),
                          [bngnet.Reaction(r.reactants.copy(), r.products.copy(), r.c,
                                           r.k_bng, r.rate_expr, r.name) for r in source.reactions],
                          source.params.copy(), {k: v.copy() for k,v in source.groups.items()})


class Model:
    """A reaction network: species with initial counts, reactions, and (optionally) compartments
    whose volume changes, division, non-mass-action laws, events and observables.

    >>> m = Model.load("stage0/models/vilar_oscillator.net")
    >>> m.n_reactions, m.n_species, m.lane_size
    (16, 9, (16, 16))
    >>> g = m.with_growth(0.01)          # exponential growth, binomial division at 2 V0
    >>> sorted(g.features)
    ['division', 'mass_action', 'volume_exponential']
    """

    def __init__(self, network: "bngnet.Network | None", path: Path, ir: "_ir.ModelIR | None" = None,
                 *, _snapshot=None):
        if network is None and ir is None:
            raise ValueError("a Model needs a network or an IR")
        self._network = network
        self.path = path
        if _snapshot is None:
            self.ir = ir if ir is not None else _ir.from_network(network)
        else:
            self._snapshot = _snapshot

    @cached_property
    def ir(self):
        # The DDR compiler needs only the network. If another consumer
        # asks for the IR, construct it from the original unedited file.
        return _ir.from_network(self._snapshot)

    @classmethod
    def load(cls, path: str | Path, **sbml_options) -> "Model":
        """Load a BioNetGen .net, or an SBML file (.xml or .sbml). SBML options are those of
        compiler/sbml_ir.py: substance_units, convention (or literal=True). Nothing is refused:
        what no engine runs yet is in `.ir.unsupported` and `.unsupported`."""
        path = Path(path).resolve()
        if path.suffix.lower() in (".xml", ".sbml"):
            from sbml_ir import import_ir
            if sbml_options.pop("literal", False):
                sbml_options["convention"] = "literal"
            m_ir = import_ir(path, **sbml_options)
            for w in m_ir.warnings:
                print(f"[sbml] warning: {w}", file=sys.stderr)
            net = None
            if m_ir.plain:
                from sbml_import import import_sbml
                net = import_sbml(path, **sbml_options).lane_network() if m_ir.max_order() <= 2 \
                    else _network_of(m_ir)
            return cls(net, path, m_ir)
        source = _net_template(path.stem, path.read_text())
        return cls(_copy_network(source), path, _snapshot=source)

    @property
    def _lazy_net(self):
        # A loaded .net has exactly the semantics of from_network until
        # a caller requests the editable IR. The parser template is private.
        return self._snapshot if "ir" not in self.__dict__ else None

    # ---- the IR's view ----
    @property
    def features(self) -> set[str]:
        if self._lazy_net is not None:
            features = {"mass_action"} if self._snapshot.reactions else set()
            if self.max_order > 2:
                features.add("order3")
            return features
        return self.ir.features

    @property
    def plain(self) -> bool:
        return self._lazy_net is not None or self.ir.plain

    @property
    def unsupported(self) -> list[str]:
        return [f"{u.what}: {u.why}" for u in self.ir.unsupported]

    @property
    def network(self) -> "bngnet.Network":
        """The mass-action network of today's engines. Raises NotPlainModel for any other model."""
        if self._network is None:
            if not self.ir.plain:
                raise NotPlainModel(f"{self.name} needs {sorted(self.ir.features - {'mass_action', 'order3'})}: "
                                    "not expressible as a mass-action network (docs/work_plan.md W2-W5)")
            self._network = _network_of(self.ir)
        return self._network

    def with_growth(self, g: float, divide_at: float | None = 2.0, compartment: str | None = None) -> "Model":
        """Exponential growth V0 e^(g tau) with binomial division at divide_at x V0 (None: none);
        mass-action reactions get V^(1 - order). See compiler/ir.py with_growth."""
        return Model(None, self.path, _ir.with_growth(self.ir, g, divide_at, compartment))

    def on_lattice(self, shape, hop: dict, **options) -> "Model":
        """The model with one compartment cut into a grid of voxels (default: the first), species hopping
        to each face neighbour at hop[name] per unit time; every other feature keeps working inside the
        voxels. Options: compartment, init, where, moves, event_voxels, programs (compiler/lattice.py)."""
        from lattice import on_lattice
        return Model(None, self.path, on_lattice(self.ir, shape, hop, **options))

    @property
    def name(self) -> str:
        return self._snapshot.name if self._lazy_net is not None else self.ir.name

    @property
    def species(self) -> list[str]:
        return list(self._snapshot.species if self._lazy_net is not None else self.ir.species)

    @property
    def x0(self) -> dict[str, int | float]:
        return dict(zip(self.ir.species, self.ir.x0))

    @property
    def reactions(self) -> list[Reaction]:
        """Mass-action reactions of a plain model (raises otherwise)."""
        sp = self.network.species
        return [Reaction({sp[i]: n for i, n in sorted(r.reactants.items())},
                         {sp[i]: n for i, n in sorted(r.products.items())}, r.c) for r in self.network.reactions]

    @property
    def n_species(self) -> int:
        return len(self._snapshot.species if self._lazy_net is not None else self.ir.species)

    @property
    def n_reactions(self) -> int:
        return len(self._snapshot.reactions if self._lazy_net is not None else self.ir.reactions)

    @property
    def max_order(self) -> int:
        if self._lazy_net is not None:
            return max((r.order() for r in self._snapshot.reactions), default=0)
        return self.ir.max_order()

    @property
    def lane_size(self) -> tuple[int, int] | None:
        """The smallest direct lane for a plain model, or None. See board_family for W7."""
        if not self.plain or self.max_order > 2:
            return None
        for (m, n) in IMAGES:
            if self.n_reactions <= m and self.n_species <= n:
                return (m, n)
        return None

    @property
    def image(self) -> str | None:
        """Name of the board image for this model's lane size (stage3/build/<name>): the 10G image,
        which since W5 is the only one matching the register map."""
        s = self.lane_size
        return None if s is None else f"img_{IMAGES[s]}x{s[0]}x{s[1]}_net"

    def compiled(self, count_bits: int = 17):
        """The fixed-point form the lane runs (stage1 CompiledModel) and its LaneConfig."""
        from ssa_model.lane_a import CompiledModel, LaneConfig
        cfg = LaneConfig(count_bits=count_bits)
        return CompiledModel.from_network(self.network, cfg.Mc), cfg

    @property
    def board_family(self) -> str | None:
        """Static geometry hint only. The supervisor checks features, arithmetic and releases."""
        if self.lane_size:
            return "direct"
        if not self.plain or self.max_order > 4 or not self.n_species or not self.n_reactions:
            return None
        if self.n_species <= 512 and self.n_reactions <= 4096:
            return "w7_array"
        if self.n_species <= 2048 and self.n_reactions <= 61440:
            return "w7_ddr"
        return None

    def info(self) -> dict:
        size = self.lane_size
        return {"name": self.name, "path": str(self.path), "species": self.n_species,
                "reactions": self.n_reactions, "max_order": self.max_order,
                "features": sorted(self.features), "unsupported": self.unsupported, "plain": self.plain,
                "board_family": self.board_family,
                "lane_size": list(size) if size else None, "image": self.image,
                "lanes_per_image": IMAGES[size] if size else None, "x0": self.x0}

    def to_sbml(self, out: str | Path, style: str = "stochastic", volume: float = 1e-15) -> Path:
        """Write a plain model as SBML Level 3 (compiler/sbml_export.py)."""
        from sbml_export import export
        out = Path(out)
        out.write_text(export(self.network, style=style, volume=volume), encoding="utf-8")
        return out

    def __repr__(self) -> str:
        extra = "" if self.plain else f", {sorted(self.features - {'mass_action'})}"
        return f"Model({self.name!r}: {self.n_species} species, {self.n_reactions} reactions{extra})"


def _network_of(m: "_ir.ModelIR") -> "bngnet.Network":
    """A plain IR as a stage-0 Network (canonical c)."""
    rx = []
    for r in m.reactions:
        p = r.prop
        prod = dict(p.pattern)
        for s, d in r.net.items():
            prod[s] = prod.get(s, 0) + d
        prod = {s: n for s, n in prod.items() if n}
        if any(n < 0 for n in prod.values()):
            raise ValueError(f"{r.id}: consumes a species its propensity does not depend on")
        rx.append(bngnet.Reaction(dict(p.pattern), prod, p.c, p.c, "ir", r.id))
    return bngnet.Network(m.name, list(m.species), list(m.x0), rx, {})
