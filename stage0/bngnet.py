#!/usr/bin/env python3
"""Read a BioNetGen .net reaction network into one canonical form, and write it out for each engine.

The canonical form is the one used throughout this project (thesis §5.15 and Gillespie 1977):

    a_j(x) = c_j * prod_i C(x_i, n_ij)        C(x, n) = x (x-1) ... (x-n+1) / n!

where n_ij is how many molecules of species i reaction j consumes.

Conventions of the inputs and outputs, and how this module converts between them:

- BioNetGen .net files give k_j with propensity k_j * prod_i x_i (x_i - 1) ... (x_i - n_ij + 1), that is the
  FALLING factorial without 1/n!. Symmetry factors are already written into the rate expression
  (for example "0.5*kp2" for A + A). Catalyst / ReactionNetworkImporters load them with
  combinatoric_ratelaws = false for that reason. So c_j = k_j * prod_i n_ij!.
- RSSALib computes c_j * prod_i C(x_i, n_ij), the canonical form, but only if each species appears
  once per side with its coefficient ("2A"). Written "A + A" it would give x^2.
- The CUDA baseline and the bit-exact model take the canonical form.

Usage:
    python stage0/bngnet.py MODEL.net --rssalib OUT.txt     # RSSALib model text
    python stage0/bngnet.py MODEL.net --json OUT.json       # canonical tables (JSON)
    python stage0/bngnet.py MODEL.net --flat OUT.txt        # plain tables for the CUDA baseline
    python stage0/bngnet.py MODEL.net                       # summary only
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

_SAFE = {k: getattr(math, k) for k in ("exp", "log", "log10", "sqrt", "sin", "cos", "tan", "pi", "e")}
_SAFE.update({"ln": math.log, "abs": abs, "min": min, "max": max})


def _eval(expr: str, params: dict[str, float]) -> float:
    expr = expr.replace("^", "**")
    if not re.fullmatch(r"[\w\s.+\-*/()^,eE]*", expr):
        raise ValueError(f"unsupported expression {expr!r}")
    return float(eval(expr, {"__builtins__": {}}, {**_SAFE, **params}))  # noqa: S307 (restricted)


@dataclass
class Reaction:
    reactants: dict[int, int]       # species index (0-based) -> molecules consumed
    products: dict[int, int]        # species index -> molecules produced
    c: float                        # canonical stochastic rate constant
    k_bng: float                    # the .net value, for reference
    rate_expr: str
    name: str = ""

    def order(self) -> int:
        return sum(self.reactants.values())

    def net(self) -> dict[int, int]:
        d: Counter = Counter()
        for s, n in self.products.items():
            d[s] += n
        for s, n in self.reactants.items():
            d[s] -= n
        return {s: n for s, n in d.items() if n}


@dataclass
class Network:
    name: str
    species: list[str]
    x0: list[int]
    reactions: list[Reaction]
    params: dict[str, float]
    groups: dict[str, list[tuple[int, float]]] = field(default_factory=dict)

    # ---- statistics used by the design-space estimates -------------------------------------------
    def stats(self) -> dict:
        M, N = len(self.reactions), len(self.species)
        uses: dict[int, set[int]] = {i: set() for i in range(N)}     # species -> reactions reading it
        for j, r in enumerate(self.reactions):
            for s in r.reactants:
                uses[s].add(j)
        deg = []                                                     # reactions to update per firing
        changed = []
        for r in self.reactions:
            ch = r.net()
            changed.append(len(ch))
            dep: set[int] = set()
            for s in ch:
                dep |= uses[s]
            deg.append(len(dep))
        orders = Counter(r.order() for r in self.reactions)
        return {
            "model": self.name, "species": N, "reactions": M,
            "reactions_by_order": dict(sorted(orders.items())),
            "repeated_reactant": sum(1 for r in self.reactions if any(n > 1 for n in r.reactants.values())),
            "mean_species_changed": round(sum(changed) / M, 2),
            "max_species_changed": max(changed),
            "mean_dependents": round(sum(deg) / M, 1),   # unweighted; the firing-weighted mean needs a run
            "max_dependents": max(deg),
            "max_reactions_per_species": max(len(v) for v in uses.values()),
            "factored_graph_entries": sum(changed) + sum(len(v) for v in uses.values()),
            "expanded_graph_entries": sum(deg),
            "x0_total": sum(self.x0), "x0_max": max(self.x0),
        }

    # ---- writers ---------------------------------------------------------------------------------
    def to_rssalib(self) -> str:
        """RSSALib model text. Species are renamed S1..SN (BNG names are not identifiers)."""
        out = [f"# {self.name}: converted from BioNetGen .net by stage0/bngnet.py",
               "# species renamed S<k> (1-based .net index); rate = canonical c_j (binomial convention)",
               "#Species"]
        out += [f"S{i + 1} = {x}" for i, x in enumerate(self.x0)]
        out.append("#Reactions")

        def side(d: dict[int, int]) -> str:
            if not d:
                return "_"
            return " + ".join((f"{n}S{s + 1}" if n > 1 else f"S{s + 1}") for s, n in sorted(d.items()))

        for r in self.reactions:
            out.append(f"{side(r.reactants)} -> {side(r.products)} , {r.c!r}")
        return "\n".join(out) + "\n"

    def dependents(self) -> list[list[int]]:
        """For each reaction j, the reactions whose propensity changes when j fires (j included if so)."""
        uses: dict[int, set[int]] = {i: set() for i in range(len(self.species))}
        for j, r in enumerate(self.reactions):
            for s in r.reactants:
                uses[s].add(j)
        out = []
        for r in self.reactions:
            dep: set[int] = set()
            for s in r.net():
                dep |= uses[s]
            out.append(sorted(dep))
        return out

    def to_flat(self) -> str:
        """Plain-text tables for the CUDA baseline: one line per reaction.

        Line 1: N M.  Line 2: x0.  Then per reaction:
            c  nr (s n)*nr  nnet (s d)*nnet  ndep (r)*ndep        (0-based indices)
        """
        lines = [f"{len(self.species)} {len(self.reactions)}", " ".join(map(str, self.x0))]
        for r, dep in zip(self.reactions, self.dependents()):
            if r.order() > 2:
                raise ValueError("the CUDA baseline handles reactions of order <= 2")
            re_ = [x for s, n in sorted(r.reactants.items()) for x in (s, n)]
            ne = [x for s, n in sorted(r.net().items()) for x in (s, n)]
            lines.append(" ".join(map(str, [repr(r.c), len(r.reactants), *re_, len(r.net()), *ne, len(dep), *dep])))
        return "\n".join(lines) + "\n"

    def to_json(self) -> dict:
        return {
            "name": self.name,
            "convention": "a_j = c_j * prod_i C(x_i, n_ij)",
            "species": self.species,
            "x0": self.x0,
            "reactions": [{"reactants": [[s, n] for s, n in sorted(r.reactants.items())],
                           "net": [[s, n] for s, n in sorted(r.net().items())],
                           "c": r.c} for r in self.reactions],
            "groups": {g: [[s, w] for s, w in v] for g, v in self.groups.items()},
        }


def _blocks(text: str) -> dict[str, list[str]]:
    blocks: dict[str, list[str]] = {}
    cur = None
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].rstrip() if not raw.lstrip().startswith("#") else ""
        m = re.match(r"\s*begin\s+(\w+)", raw)
        if m:
            cur = m.group(1)
            blocks[cur] = []
            continue
        if re.match(r"\s*end\s+\w+", raw):
            cur = None
            continue
        if cur and line.strip():
            blocks[cur].append(line.strip())
    return blocks


def read_net(path: Path) -> Network:
    return parse_net(path.stem, path.read_text())


def parse_net(name: str, text: str) -> Network:
    """Parse a single snapshot so the cache key and parsed network agree."""
    model_name = name
    b = _blocks(text)
    params: dict[str, float] = {}
    for line in b.get("parameters", []):
        _, name, expr = line.split(None, 2)
        params[name] = _eval(expr, params)

    species, x0 = [], []
    for i, line in enumerate(b["species"]):
        idx, name, expr = line.split(None, 2)
        if int(idx) != i + 1:
            raise ValueError(f"species index {idx} out of order")
        v = _eval(expr, params)
        if v != int(v) or v < 0:
            raise ValueError(f"species {name}: initial amount {v} is not a count")
        species.append(name)
        x0.append(int(v))

    reactions = []
    rates = {}
    for line in b["reactions"]:
        parts = line.split()
        _, rs, ps, rate = parts[:4]
        reac = Counter(int(s) - 1 for s in rs.split(",") if s != "0")
        prod = Counter(int(s) - 1 for s in ps.split(",") if s != "0")
        # Parameters are fixed by this point. Evaluate each expression
        # once even for generated networks with thousands of uses.
        if rate not in rates:
            rates[rate] = _eval(rate, params)
        k = rates[rate]
        c = k * math.prod(math.factorial(n) for n in reac.values())
        reactions.append(Reaction(dict(reac), dict(prod), c, k, rate))

    groups: dict[str, list[tuple[int, float]]] = {}
    for line in b.get("groups", []):
        _, gname, *members = line.split()
        lst: list[tuple[int, float]] = []
        for tok in ",".join(members).split(","):
            if not tok:
                continue
            w, _, s = tok.rpartition("*")
            lst.append((int(s) - 1, float(w) if w else 1.0))
        groups[gname] = lst
    return Network(model_name, species, x0, reactions, params, groups)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("net", type=Path)
    ap.add_argument("--rssalib", type=Path)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--flat", type=Path, help="plain-text tables for the CUDA baseline")
    a = ap.parse_args()
    nw = read_net(a.net)
    print(json.dumps(nw.stats()))
    if a.rssalib:
        a.rssalib.write_text(nw.to_rssalib())
    if a.json:
        a.json.write_text(json.dumps(nw.to_json()))
    if a.flat:
        a.flat.write_text(nw.to_flat())
    return 0


if __name__ == "__main__":
    sys.exit(main())
