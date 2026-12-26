"""Shared pieces: reaction networks, linear noise, moment equations, exact and switched-current simulation.

Time is in units of the slowest decay time unless a network says otherwise.
"Strength" f of a noise source on a flux J means that the integral of the noisy
flux has variance f*J per unit time.  A Poisson flux has f = 1.  A chip that puts
all the noise of a balanced production/removal pair on production needs f = 2.
"""
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import fsolve


class Net:
    """Mass-action network with reactions up to second order."""

    def __init__(self, name, species, reactions, forward, guess):
        # reactions: list of (rate constant, reactant list, change vector)
        self.name, self.species, self.guess = name, species, np.array(guess, float)
        self.k = np.array([r[0] for r in reactions], float)
        self.reac = [r[1] for r in reactions]
        self.S = np.array([r[2] for r in reactions], float).T
        self.forward = np.array(forward, bool)  # fluxes that carry switched noise on the chip

    def flux(self, x, discrete=False):
        out = []
        for k, r in zip(self.k, self.reac):
            v = k * np.ones_like(x[0])
            if len(r) == 1:
                v = v * x[r[0]]
            elif len(r) == 2:
                v = v * x[r[0]] * (x[r[1]] - (discrete and r[0] == r[1]))
            out.append(v)
        return np.array(out)

    def dflux(self, x):
        d = np.zeros((len(self.k), len(x)))
        for j, (k, r) in enumerate(zip(self.k, self.reac)):
            if len(r) == 1:
                d[j, r[0]] = k
            elif len(r) == 2:
                d[j, r[0]] += k * x[r[1]]
                d[j, r[1]] += k * x[r[0]]
        return d

    def steady(self):
        return fsolve(lambda x: self.S @ self.flux(x), self.guess, xtol=1e-12)

    def lna(self, strength):
        """Covariance in the linear noise approximation with a strength per reaction."""
        m = self.steady()
        J = self.S @ self.dflux(m)
        D = self.S @ np.diag(self.flux(m) * np.asarray(strength, float)) @ self.S.T
        return m, solve_continuous_lyapunov(J, -D), J

    def one_sided(self, f=2.0):
        return np.where(self.forward, f, 0.0)

    def independent(self):
        """Same variance of each species' own flux, but no correlation between species."""
        m = self.steady()
        J = self.S @ self.dflux(m)
        D = np.diag(np.diag(self.S @ np.diag(self.flux(m)) @ self.S.T))
        return m, solve_continuous_lyapunov(J, -D)

    def mfk(self):
        """Steady state of the mean and covariance equations with third central moments dropped."""
        n = len(self.guess)
        iu = np.triu_indices(n)

        def rhs(z):
            m = z[:n]
            P = np.zeros((n, n))
            P[iu] = z[n:]
            P = P + P.T - np.diag(np.diag(P))
            v = self.flux(m)
            for j, r in enumerate(self.reac):
                if len(r) == 2:
                    v[j] += self.k[j] * (P[r[0], r[1]] - (m[r[0]] if r[0] == r[1] else 0))
            d = self.dflux(m)
            for j, r in enumerate(self.reac):
                if len(r) == 2 and r[0] == r[1]:
                    d[j, r[0]] -= self.k[j]
            A = self.S @ d
            dP = A @ P + P @ A.T + self.S @ np.diag(v) @ self.S.T
            return np.concatenate([self.S @ v, dP[iu]])

        m, P, _ = self.lna(np.ones(len(self.k)))
        z = fsolve(rhs, np.concatenate([m, P[iu]]), xtol=1e-12)
        P = np.zeros((n, n))
        P[iu] = z[n:]
        return z[:n], P + P.T - np.diag(np.diag(P))

    def ssa(self, runs, T, seed=1):
        """Exact simulation; one sample per independent run at time T."""
        rng = np.random.default_rng(seed)
        x = np.tile(np.round(self.steady())[:, None], (1, runs))
        t = np.zeros(runs)
        while True:
            c = self.flux(x, True).cumsum(0)
            t = t + rng.exponential(size=runs) / c[-1]
            on = t < T
            if not on.any():
                return x
            j = np.minimum((rng.random(runs) * c[-1] >= c).sum(0), len(self.k) - 1)
            x = x + self.S[:, j] * on

    def switched(self, runs, T, dt, f=2.0, seed=2, warm=None, every=None):
        """Chip model: every forward flux J is 2J or 0, switching at random with rate J/f."""
        rng = np.random.default_rng(seed)
        x = np.tile(self.steady()[:, None], (1, runs))
        fw = np.where(self.forward)[0]
        s = rng.integers(0, 2, (len(fw), runs)).astype(bool)
        warm = T / 2 if warm is None else warm
        out, f = [], np.broadcast_to(np.asarray(f, float), (len(fw),))[:, None]
        every = int((every or 2.0) / dt)
        for i in range(int(T / dt)):
            v = self.flux(np.maximum(x, 0))
            flip = rng.random(s.shape) < 0.5 * (1 - np.exp(-2 * v[fw] / f * dt))
            s ^= flip
            v[fw] *= 2.0 * s
            x = x + dt * (self.S @ v)
            if i * dt > warm and i % every == 0:
                out.append(x.copy())
        return np.concatenate(out, 1)


def summary(m, P):
    m, P = np.asarray(m), np.asarray(P)
    s = np.sqrt(np.diag(P))
    R = P / np.outer(s, s)
    return dict(mean=m.tolist(), ratio=(np.diag(P) / m).tolist(), corr=R[np.triu_indices(len(m), 1)].tolist())


def summary_samples(x):
    d = summary(x.mean(1), np.cov(x))
    n = x.shape[1]
    d["ratio_se"] = (np.array(d["ratio"]) * np.sqrt(2.0 / n)).tolist()
    d["corr_se"] = ((1 - np.array(d["corr"]) ** 2) / np.sqrt(n)).tolist()
    d["samples"] = n
    return d


def binding(name, k1, k2, k3, k4, k5, k6, k7=0.0, guess=(50, 50, 20)):
    """0->A->0, 0->B->0, A+B<->C, C->0.  Forward (noisy) fluxes: the two productions and the binding."""
    r = [(k1, [], [1, 0, 0]), (k2, [0], [-1, 0, 0]), (k3, [], [0, 1, 0]), (k4, [1], [0, -1, 0]),
         (k5, [0, 1], [-1, -1, 1]), (k6, [2], [1, 1, -1]), (k7, [2], [0, 0, -1])]
    return Net(name, list("ABC"), r, [1, 0, 1, 0, 1, 0, 0], guess)


def chain(n, m=20.0):
    r = [(m, [], [1] + [0] * (n - 1))]
    for i in range(n):
        ch = [0] * n
        ch[i] = -1
        if i + 1 < n:
            ch[i + 1] = 1
        r.append((1.0, [i], ch))
    return Net(f"chain{n}", [f"X{i+1}" for i in range(n)], r, [1] * n + [0], [m] * n)


def gene(b, km=10.0, gm=1.0, gp=0.1):
    r = [(km, [], [1, 0]), (gm, [0], [-1, 0]), (b * gm, [0], [0, 1]), (gp, [1], [0, -1])]
    return Net("gene", ["mRNA", "protein"], r, [1, 0, 1, 0], [km, km * b / gp])


def dimer(reversible):
    # 0->A->0 slow, 2A->D, then D->2A (reversible) or D->0 (driven)
    k = 0.01
    r = [(40.0, [], [1, 0]), (1.0, [0], [-1, 0]), (k, [0, 0], [-2, 1])]
    r.append((1.0, [1], [2, -1]) if reversible else (1.0, [1], [0, -1]))
    return Net("dimer", ["A", "D"], r, [1, 0, 1, 0], [30, 10])


# Woo thesis Fig. 4-7(b): rate constants divided by 120 per second
IRREVERSIBLE = binding("irreversible", 100, 1, 300, 1, 0.01, 0, 1, (30, 230, 70))
