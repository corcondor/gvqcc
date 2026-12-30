"""Local objective at the R34 Hungarian assignment. A changed permutation disqualifies the trial."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from pathlib import Path

def init():
    global M0, V, D, K, J, w, W, off, e2sq, x0, w0, B0, blocks, JJ, KK, dd, sz
    with np.load(Path(__file__).parent / 'cache.npz') as a:
        globals().update({k: a[k].copy() for k in a.files})
    w0 = w.copy()
    B0 = w @ w.transpose(0, 2, 1)
    x0 = np.concatenate((w, W[:, None, :]), axis=1)
    blocks = K.reshape(9, 127, 9, 127).transpose(0, 2, 1, 3).copy()
    JJ = np.stack([v[i] for i, v in enumerate(J.reshape(9, 127, 9, 127).transpose(0, 2, 1, 3))])
    KK = blocks.transpose(0, 1, 3, 2).copy()
    dd = D.reshape(9, 127, -1)
    sz = x0.size
init()

def ho(x):
    w = x[:, :127]
    a = x[:, 127]
    return M0 - ((w @ a[:, :, None]).ravel() @ D).reshape(76, 76)

def assign(H):
    e, T = np.linalg.eigh(H)
    ii, jj = linear_sum_assignment(-np.abs(V @ T))
    return (e, T, jj)
E0, T0, order0 = assign(ho(x0))

def matgrad(y, x):
    w = x[:, :127]
    a = x[:, 127]
    t = (D @ y.ravel()).reshape(9, 127, 1)
    return np.concatenate((-t * a[:, None, :], -t.transpose(0, 2, 1) @ w), axis=1)

def evaluate(x):
    """Return the objective, its gradient, three physical gates, their derivatives and diagnostics."""
    w = x[:, :127]
    a = x[:, 127]
    M = ho(x)
    e, T, p = assign(M)
    observed = p
    p = order0
    y = V.T * e[p] @ V - M
    e1sq = (y * y).sum()
    l1 = abs(e).sum()
    g = off + l1 - e.sum() + 0.5 * np.sum(a * a)
    L = abs(w).sum(1) + abs(w.sum(1) + a)
    lam = l1 + 0.25 * (L * L).sum()
    P = T * np.sign(e) @ T.T
    t = matgrad(P, x)
    tau = L * 0.5
    t[:, :127] += tau[:, None, :] * np.sign(w)
    t += np.sign(w.sum(1) + a)[:, None, :] * tau[:, None, :]
    gg = matgrad(P - np.eye(76), x)
    gg[:, 127] += a
    ve = np.empty(76)
    ve[p] = (V @ y * V).sum(1)
    ge = matgrad(T * ve @ T.T - y, x)
    d = w @ w.transpose(0, 2, 1) - B0
    z = (blocks @ d[None, :, :, :] @ KK).sum(1)
    sq = e2sq + np.sum(d * (2 * JJ + z))
    gh = np.zeros_like(x)
    gh[:, :127] = (JJ + z) @ w
    if sq < 0:
        raise ArithmeticError
    c = np.array([0.5 * (e1sq - 0.02 ** 2), 0.25 * (sq - 0.02 ** 2), 3.914898 - g])
    J = np.stack([ge, gh, -gg])
    f = np.sqrt(g * (2 * lam - g))
    grad = ((lam - g) * gg + g * t) / f
    return (f, grad, c, J, dict(e1=e1sq ** 0.5, e2=sq ** 0.5, gap=g, Lambda=lam, le=f, perm=int((observed != order0).sum()), eig=e[60:62].tolist(), support=int(np.count_nonzero(w))))
import itertools
from functools import lru_cache

@lru_cache
def cycles():
    Z = []
    for idx in ([7, 14, 23, 39, 55], [51, 73]):
        for l in range(2, len(idx) + 1):
            for B in itertools.combinations(idx, l):
                for rest in itertools.permutations(B[1:]):
                    cyc = np.array([B[0], *rest])
                    a = order0[cyc]
                    b = np.roll(a, 1)
                    C = abs(V @ T0)
                    g = (C[cyc, a] - C[cyc, b]).sum()
                    if g < 0.001:
                        Z.append((cyc, a, b, g))
    return Z

def side(x):
    """Monitor four short assignment cycles and two nearly coincident eigenvalues."""
    e, T = np.linalg.eigh(ho(x))
    U = V @ T

    def eiggrad(k):
        return matgrad(np.outer(T[:, k], T[:, k]), x)
    cs = []
    gs = []
    for I, a, b, g in cycles():
        c = (np.abs(U[I, b]) - np.abs(U[I, a])).sum()
        Q = np.zeros_like(V)
        Q[:, b] = V[I].T * np.sign(U[I, b])
        Q[:, a] -= V[I].T * np.sign(U[I, a])
        z = T.T @ Q / (e[None, :] - e[:, None] + np.eye(76))
        np.fill_diagonal(z, 0)
        t = T @ z @ T.T
        gs.append(matgrad((t + t.T) * 0.5, x))
        cs.append(c)
    for k in [60, 61]:
        cs.append(e[k] - E0[k])
        gs.append(eiggrad(k))
    return (np.array(cs), np.array(gs))
import sys, time
norm = np.linalg.norm
free = x0 != 0
free[:, 127, :] = 1
flat = abs(x0.sum(1)) < 1e-08

def proj(x):
    """Remove frozen entries and project onto the tangent plane of zero H2_I entries."""
    u = x.reshape((-1,) + x0.shape).copy() * free[None]
    a = u.sum(2) / free.sum(1)[None]
    u -= a[:, :, None, :] * flat[None, :, None, :] * free[None]
    return u.reshape(len(u), -1)

def exact(x):
    w = x[:, :127]
    h = w.sum(1) + x[:, 127]
    h[flat] = 0
    return np.concatenate((w, (h - w.sum(1))[:, None, :]), axis=1)

def save(x, path):
    d = dict(np.load('parent/submission.npz'))
    d['W'] = x[:, :127]
    h = x.sum(1)
    h[flat] = 0
    d['H2_I'] = h
    np.savez_compressed(path, **d)
