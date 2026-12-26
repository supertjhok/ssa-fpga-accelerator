"""One species X driven by switched currents: stationary law and mean first-passage times.

Each noisy flux J(x) is 2J or 0 and switches at rate J/f.  The switching process is solved
as a Markov chain on a fine grid (upwind transport), so there is no sampling error.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def generator(x, prod, rem, noisy_prod, noisy_rem, f):
    n, h = len(x), x[1] - x[0]
    P, R = prod(x), rem(x)
    states = [(a, b) for a in ((0, 2) if noisy_prod else (1,)) for b in ((0, 2) if noisy_rem else (1,))]
    rows, cols, vals = [], [], []

    def add(i, j, v):
        rows.append(i), cols.append(j), vals.append(v)
        rows.append(i), cols.append(i), vals.append(-v)

    idx = np.arange(n)
    for s, (a, b) in enumerate(states):
        v = a * P - b * R
        up, dn = np.where(v > 0, v / h, 0.0), np.where(v < 0, -v / h, 0.0)
        up[-1] = dn[0] = 0
        add(s * n + idx[:-1], s * n + idx[:-1] + 1, up[:-1])
        add(s * n + idx[1:], s * n + idx[1:] - 1, dn[1:])
        for r, (c, d) in enumerate(states):
            if (a != c) != (b != d):
                add(s * n + idx, r * n + idx, (P if a != c else R) / f)
    N = n * len(states)
    return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N)), len(states)


def stationary(Q, k, ref=None):
    """ref: index of a reachable grid point where the unnormalised law is pinned."""
    N = Q.shape[0]
    A = Q.T.tolil()
    ref = N // (2 * k) if ref is None else ref
    A[ref] = 0
    A[ref, ref] = 1
    b = np.zeros(N)
    b[ref] = 1
    p = sla.spsolve(A.tocsc(), b).reshape(k, -1).sum(0)
    return np.maximum(p, 0) / np.maximum(p, 0).sum()


def passage(Q, k, x, start, target):
    """Mean time from start to target, averaged over the switch states."""
    n = len(x)
    keep = x < target if target > start else x > target
    K = np.where(np.tile(keep, k))[0]
    t = np.zeros(Q.shape[0])
    t[K] = sla.spsolve(Q[K][:, K].tocsc(), -np.ones(len(K)))
    return float(np.mean([np.interp(start, x, t[s * n:(s + 1) * n]) for s in range(k)]))


def moments(x, p):
    m = (p * x).sum()
    v = (p * (x - m) ** 2).sum()
    return float(m), float(v), float((p * (x - m) ** 3).sum() / v ** 1.5)
