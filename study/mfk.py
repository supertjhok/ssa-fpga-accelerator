"""Mass fluctuation kinetics (Gomez-Uribe & Verghese, J. Chem. Phys. 126:024109, 2007): means and
covariances of a reaction network as one ODE system, closed by setting third central moments to zero.

For propensities of order <= 2 in the canonical form (a = c, c x_A, c x_A x_B, c x_A (x_A - 1) / 2):
    E[a_j]          = a_j(mu) + 1/2 sum_kl H_j,kl C_kl           (H_j: constant Hessian of a_j)
    E[(X-mu) a_j]   = C grad a_j(mu)                             (exact once third moments vanish)
    d mu / dt       = sum_j nu_j E[a_j]
    d C / dt        = J C + C J^T + sum_j nu_j nu_j^T E[a_j],    J = sum_j nu_j grad a_j(mu)^T
With C = 0 in E[a_j] the mean equation is deterministic mass action and the covariance equation is
the linear noise approximation; MFK keeps the coupling both ways.

Modes: "full" (dense C, N(N+1)/2 unknowns), "diag" (variances only: off-diagonal C dropped), and
"lna" (mass-action mean, LNA covariance). Usage as a library (study/README.md) or:
    python study/mfk.py MODEL T [--mode full|diag|lna] [--json OUT]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_netstat import Model, resolve  # noqa: E402


class MFK:
    def __init__(self, model: Model):
        nw = model.network
        self.N, self.M = len(nw.species), len(nw.reactions)
        self.species = list(nw.species)
        self.x0 = np.array(nw.x0, dtype=float)
        N, M = self.N, self.M
        self.c = np.array([r.c for r in nw.reactions], dtype=float)
        # reactant slots: kind 0 none, 1 A, 2 A+B, 3 2A
        self.kind = np.zeros(M, int)
        self.ra = np.zeros(M, int)
        self.rb = np.zeros(M, int)
        rows, cols, vals = [], [], []
        for j, r in enumerate(nw.reactions):
            re = sorted(r.reactants.items())
            if sum(r.reactants.values()) > 2:
                raise ValueError("order > 2")
            if not re:
                self.kind[j] = 0
            elif len(re) == 1 and re[0][1] == 1:
                self.kind[j], self.ra[j] = 1, re[0][0]
            elif len(re) == 1 and re[0][1] == 2:
                self.kind[j], self.ra[j] = 3, re[0][0]
            elif len(re) == 2:
                self.kind[j], self.ra[j], self.rb[j] = 2, re[0][0], re[1][0]
            else:
                raise ValueError("order > 2")
            for s, d in r.net().items():
                rows.append(s); cols.append(j); vals.append(d)
        self.S = sparse.csr_matrix((vals, (rows, cols)), shape=(N, M))      # stoichiometry nu
        # Diag(S diag(E[a]) S.T) needs only squared stoichiometric
        # coefficients. Build the full outer-product pattern on demand.
        self.squared = self.S.astype(float).power(2)
        self.oi = None
        self.m1 = self.kind == 1
        self.m2 = self.kind == 2
        self.m3 = self.kind == 3
        # Only reactants that are also changed contribute to diag(S G).
        # Avoid constructing the entire sparse Jacobian for each fast pilot step.
        self.diag_terms = []
        for mask, species, other, offset in ((self.m1, self.ra, None, 0.), (self.m2, self.ra, self.rb, 0.),
                                             (self.m2, self.rb, self.ra, 0.), (self.m3, self.ra, self.ra, .5)):
            j = np.flatnonzero(mask)
            if len(j):
                i = species[j]
                weight = self.c[j] * np.asarray(self.S[i, j]).ravel()
                self.diag_terms.append((i, weight, None if other is None else other[j], offset))
        self.j1, self.j2, self.j3 = (np.flatnonzero(m) for m in (self.m1, self.m2, self.m3))
        self.nfev = 0

    def _outer_pattern(self):
        # nu nu^T weighted by E[a]: precompute the outer-product pattern per reaction
        Sc = self.S.tocsc()
        oi, ok, oj, ov = [], [], [], []
        for j in range(self.M):
            idx = Sc.indices[Sc.indptr[j]:Sc.indptr[j + 1]]
            dv = Sc.data[Sc.indptr[j]:Sc.indptr[j + 1]]
            for a, da in zip(idx, dv):
                for b, db in zip(idx, dv):
                    oi.append(a); ok.append(b); oj.append(j); ov.append(da * db)
        self.oi, self.ok, self.oj, self.ov = (np.asarray(v, dtype=int) for v in (oi, ok, oj, ov))

    def prop(self, mu, C):
        """E[a_j] (C=None: a_j(mu)) and the gradient pieces."""
        a = self.c.copy()
        x = mu
        a[self.j1] *= x[self.ra[self.j1]]
        a[self.j2] *= x[self.ra[self.j2]] * x[self.rb[self.j2]]
        xa3 = x[self.ra[self.j3]]
        a[self.j3] *= xa3 * (xa3 - 1) / 2
        if C is not None:
            if C.ndim == 2:
                a[self.j2] += self.c[self.j2] * C[self.ra[self.j2], self.rb[self.j2]]
                a[self.j3] += self.c[self.j3] * C[self.ra[self.j3], self.ra[self.j3]] / 2
            else:   # diag mode: only variances known; covariance terms of A+B dropped
                a[self.j3] += self.c[self.j3] * C[self.ra[self.j3]] / 2
        return a

    def jac(self, mu):
        """J = S * G, G[j, k] = d a_j / d x_k at mu (sparse)."""
        rows, cols, vals = [], [], []
        j1 = np.nonzero(self.m1)[0]
        rows += list(j1); cols += list(self.ra[j1]); vals += list(self.c[j1])
        j2 = np.nonzero(self.m2)[0]
        rows += list(j2); cols += list(self.ra[j2]); vals += list(self.c[j2] * mu[self.rb[j2]])
        rows += list(j2); cols += list(self.rb[j2]); vals += list(self.c[j2] * mu[self.ra[j2]])
        j3 = np.nonzero(self.m3)[0]
        rows += list(j3); cols += list(self.ra[j3]); vals += list(self.c[j3] * (mu[self.ra[j3]] - 0.5))
        G = sparse.csr_matrix((vals, (rows, cols)), shape=(self.M, self.N))
        return (self.S @ G).tocsr()

    def noise(self, Ea, diag: bool):
        if diag:
            return self.squared @ Ea
        if self.oi is None:
            self._outer_pattern()
        w = self.ov * Ea[self.oj]
        D = np.zeros((self.N, self.N))
        np.add.at(D, (self.oi, self.ok), w)
        return D

    def jac_diag(self, mu):
        result = np.zeros(self.N)
        for i, weight, other, offset in self.diag_terms:
            v = weight if other is None else weight * (mu[other]-offset)
            result += np.bincount(i, v, minlength=self.N)
        return result

    def rhs(self, mode):
        N = self.N

        def f(t, y):
            self.nfev += 1
            mu = y[:N]
            if mode == "full":
                C = y[N:].reshape(N, N)
                Ea = self.prop(mu, C)
                J = self.jac(mu)
                JC = J @ C
                dC = JC + JC.T + self.noise(Ea, False)
                return np.concatenate([self.S @ Ea, dC.ravel()])
            if mode == "diag":
                v = y[N:]
                Ea = self.prop(mu, v)
                dv = 2 * self.jac_diag(mu) * v + self.noise(Ea, True)
                return np.concatenate([self.S @ Ea, dv])
            # lna: mass-action mean, LNA covariance
            C = y[N:].reshape(N, N)
            a = self.prop(mu, None)
            J = self.jac(mu)
            JC = J @ C
            return np.concatenate([self.S @ a, (JC + JC.T + self.noise(a, False)).ravel()])
        return f

    def solve(self, T: float, mode: str = "full", t_eval=None, method: str = "LSODA", rtol=1e-6, atol=1e-8):
        N = self.N
        y0 = np.concatenate([self.x0, np.zeros(N if mode == "diag" else N * N)])
        self.nfev = 0
        t0 = time.perf_counter()
        sol = solve_ivp(self.rhs(mode), (0, T), y0, method=method, t_eval=t_eval, rtol=rtol, atol=atol)
        wall = time.perf_counter() - t0
        mu = sol.y[:N, -1]
        var = sol.y[N:, -1] if mode == "diag" else np.diag(sol.y[N:, -1].reshape(N, N))
        # expected events per trajectory: integral of sum_j E[a_j] (trapezoid over the solver's steps)
        ev = 0.0
        if t_eval is None:
            ts = sol.t
            a0 = []
            for k in range(len(ts)):
                y = sol.y[:, k]
                Cm = y[N:] if mode == "diag" else (y[N:].reshape(N, N) if mode == "full" else None)
                a0.append(self.prop(y[:N], Cm).sum())
            ev = float(np.trapezoid(a0, ts))
        return dict(success=bool(sol.success), message=sol.message, mean=mu.tolist(), var=var.tolist(),
                    events=ev, nfev=self.nfev, steps=len(sol.t), wall_s=wall, unknowns=len(y0),
                    traj=sol)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model"); ap.add_argument("T", type=float)
    ap.add_argument("--mode", default="full", choices=("full", "diag", "lna"))
    ap.add_argument("--method", default="LSODA")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    m = MFK(Model.load(resolve(a.model)))
    r = m.solve(a.T, a.mode, method=a.method)
    r.pop("traj")
    print(json.dumps({k: v for k, v in r.items() if k not in ("mean", "var")}))
    if a.json:
        a.json.write_text(json.dumps(r, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
