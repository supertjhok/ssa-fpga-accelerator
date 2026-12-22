"""W8. A fixed-design, common-seed forward map for fitting ensemble means."""
from __future__ import annotations

import ast
import math
from numbers import Integral

import numpy as np

from . import engines as E
from .model import Model, _copy_network, bngnet


def _integer(value, name, lo=1, hi=2**31 - 1):
    if isinstance(value, bool) or not isinstance(value, Integral) or not lo <= value <= hi:
        raise ValueError(f"{name} must be an integer in [{lo}, {hi}]")
    return int(value)


def _names(expr):
    tree = ast.parse(expr.replace("^", "**"), mode="eval")
    return {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}


def _dependencies(path, network, parameters):
    """Find affected expressions in .net evaluation order, including indirect uses."""
    names = {p for p in parameters if isinstance(p, str)}
    if not names:
        return [], []
    if path is None or path.suffix.lower() != ".net":
        raise ValueError("named rates require the original .net source")
    if not names <= network.params.keys():
        raise ValueError(f"unknown .net parameters {sorted(names - network.params.keys())}")
    # The parser folds derived constants and initial counts. Recover their
    # expressions once and ensure we have the same source as the loaded model.
    text = path.read_text()
    if bngnet.parse_net(path.stem, text) != network:
        raise ValueError("named rates require the original, unmodified .net model")
    blocks = bngnet._blocks(text)
    deps, derived, rates = {}, [], []
    for line in blocks["parameters"]:
        _, name, expr = line.split(None, 2)
        via = set().union(*(deps.get(k, set()) for k in _names(expr)))
        if name in names:
            if via:
                raise ValueError(f"{name} depends on another fitted parameter")
            deps[name] = {name}
        elif via:
            deps[name] = via
            derived.append((name, expr))
    for line in blocks["species"]:
        if _names(line.split(None, 2)[2]) & deps.keys():
            raise ValueError("fitted rates must leave initial counts fixed")
    used = set()
    for j, r in enumerate(network.reactions):
        via = _names(r.rate_expr) & deps.keys()
        if via:
            if j in parameters:
                raise ValueError(f"reaction {j} also depends on a fitted parameter")
            rates.append(j)
            for k in via:
                used.update(deps[k])
    if names - used:
        raise ValueError(f"parameters unused by reaction rates {sorted(names - used)}")
    return derived, rates


class ForwardModel:
    """Map a vector of .net parameter names or zero-based reaction rates to means.

    Construct once, call with many rate vectors. Times are strictly increasing.
    Output columns are species or linear .net groups in the requested order.
    Every evaluation restarts the same trajectories with the same engine and
    seed. See docs/forward.md for conventions and a complete fit.
    """

    def __init__(self, model, parameters, times, outputs, *, n=1024, seed=1, threads=1, engine="auto"):
        m = model if isinstance(model, Model) else Model.load(model)
        if not m.plain or m.unsupported:
            raise ValueError("expected a plain mass-action model")
        self._path = m.path
        self._base = net = _copy_network(m.network)
        self.n = _integer(n, "n")
        self.threads = _integer(threads, "threads")
        self.seed = _integer(seed, "seed", 0, 2**64 - 1)
        if engine == "auto":
            engine = "rssa_cpu" if (E.STUDY / E.RssaCpu.exe).is_file() else "ir_ref"
        if engine not in ("rssa_cpu", "ir_ref"):
            raise ValueError("engine must be auto, rssa_cpu or ir_ref")
        self.engine = engine
        self.times = t = tuple(map(float, times))
        if (not t or not all(map(math.isfinite, t)) or t[0] < 0 or t[-1] <= 0
                or any(a >= b for a, b in zip(t, t[1:]))):
            raise ValueError("times must be finite, nonnegative, strictly increasing and end after zero")
        if isinstance(parameters, str) or isinstance(outputs, str):
            raise ValueError("supply sequences for parameters and outputs")
        self.parameters = tuple(p if isinstance(p, str) else _integer(p, "reaction index", 0, len(net.reactions)-1)
                                for p in parameters)
        if not self.parameters or len(set(self.parameters)) != len(self.parameters):
            raise ValueError("specify one or more distinct parameters")
        self._derived, self._rates = _dependencies(m.path, net, self.parameters)
        self._theta(self.x0)
        self.outputs = tuple(outputs)
        if not self.outputs or len(set(self.outputs)) != len(self.outputs):
            raise ValueError("specify one or more distinct outputs")
        self._columns = []
        for key in self.outputs:
            matches = [i for i, s in enumerate(net.species) if s == key]
            if len(matches) + int(key in net.groups) != 1:
                raise ValueError(f"unknown or ambiguous species or group {key!r}")
            members = [(matches[0], 1.)] if matches else net.groups[key]
            if any(not 0 <= i < len(net.species) or not math.isfinite(w) for i, w in members):
                raise ValueError(f"invalid members of group {key!r}")
            self._columns.append(([i for i, _ in members], [w for _, w in members]))

    @property
    def x0(self):
        """Original rate vector, ordered like parameters."""
        return np.array([self._base.params[p] if isinstance(p, str) else self._base.reactions[p].c
                         for p in self.parameters], dtype=float)

    def _theta(self, theta):
        x = np.asarray(theta, dtype=float)
        if x.shape != (len(self.parameters),) or not np.isfinite(x).all() or np.any(x < 0):
            raise ValueError("expected one finite nonnegative rate per parameter")
        return x

    def model_at(self, theta) -> Model:
        """Build an isolated model for this point, suitable for a separate supervisor run."""
        x = self._theta(theta)
        net = _copy_network(self._base)
        for p, value in zip(self.parameters, x.tolist()):
            if isinstance(p, str):
                net.params[p] = value
            else:
                r = net.reactions[p]
                r.c = value
                r.k_bng = value / math.prod(math.factorial(a) for a in r.reactants.values())
                r.rate_expr = repr(r.k_bng)
        try:
            for name, expr in self._derived:
                net.params[name] = bngnet._eval(expr, net.params)
            for j in self._rates:
                r = net.reactions[j]
                r.k_bng = bngnet._eval(r.rate_expr, net.params)
                r.c = r.k_bng * math.prod(math.factorial(a) for a in r.reactants.values())
        except (ArithmeticError, TypeError, ValueError) as exc:
            raise ValueError("invalid rate expression at this parameter vector") from exc
        if any(not math.isfinite(r.c) or r.c < 0 for r in net.reactions):
            raise ValueError("all resulting reaction rates must be finite and nonnegative")
        return Model(net, self._path)

    def __call__(self, theta):
        """Ensemble means in a (time, output) matrix."""
        model = self.model_at(theta)
        if self.engine == "rssa_cpu":
            problem = E.Problem(model, self.times[-1], times=self.times)
            mom = E.RssaCpu().run(problem, self.n, self.seed, threads=self.threads).mom
            if mom.n != self.n:
                raise RuntimeError("incomplete forward ensemble")
            mean = mom.mean
        else:
            # In-process reference is usable from notebooks and external optimizers.
            from .ir_engine import simulate
            samples, _ = simulate(model.ir.to_json(), list(self.times), self.n, self.seed)
            mean = samples.mean(axis=0)
        grid = mean.reshape(len(self.times), len(model.species))
        result = np.column_stack([grid[:, idx] @ weights for idx, weights in self._columns])
        if not np.isfinite(result).all():
            raise RuntimeError("nonfinite forward prediction")
        return result

    def residuals(self, theta, observed, sigma=1.):
        """Time-major residual vector, scaled by positive measurement errors."""
        shape = (len(self.times), len(self.outputs))
        y, s = np.asarray(observed, float), np.asarray(sigma, float)
        if shape[1] == 1:
            if y.ndim == 1:
                y = y[:, None]
            if s.ndim == 1:
                s = s[:, None]
        if y.shape != shape or not np.isfinite(y).all():
            raise ValueError(f"observed must be finite with shape {shape}")
        s = np.broadcast_to(s, shape)
        if np.any(s <= 0) or not np.isfinite(s).all():
            raise ValueError("sigma must be finite and positive")
        return ((self(theta) - y) / s).ravel()

    def fit(self, observed, x0=None, *, sigma=1., bounds=(0., np.inf), maxiter=100):
        """Bounded Powell fit. The returned SciPy result has fun = sum of squared residuals."""
        from scipy.optimize import minimize
        start = self._theta(self.x0 if x0 is None else x0)
        lo, hi = (np.broadcast_to(np.asarray(v, float), start.shape) for v in bounds)
        if not np.all((0 <= lo) & (lo < hi) & (lo <= start) & (start <= hi)):
            raise ValueError("expected ordered nonnegative bounds containing x0")

        def loss(x):
            r = self.residuals(x, observed, sigma)
            return float(r @ r)

        # A finite-seed SSA mean is locally constant. Machine-epsilon finite
        # differences routinely give a spurious zero gradient at the start.
        return minimize(loss, start, method="Powell", bounds=list(zip(lo, hi)),
                        options={"maxiter": _integer(maxiter, "maxiter")})
