"""Fit physical coefficients with fixed angle words and tree."""
import sys
import numpy as np
from scipy.optimize import linear_sum_assignment
a = np.load('base.npz')
f = dict(np.load(sys.argv[1]))
base, e0, u1, u2, T, q0 = [a[k] for k in ('base', 'e0', 'u1', 'u2', 'T', 'q0')]
D = np.concatenate([f['W'], f['H2_I'][:, None, :]], axis=1)
A = (u2[:, :, None] * u2[:, None, :]).reshape(1143, -1)

def bt(y):
    return y.transpose(0, 2, 1)

def norm(y):
    return np.linalg.norm(y.ravel())

def mat(c):
    return (c.ravel() @ A).reshape(76, 76)

def cof(x):
    return (A @ x.ravel()).reshape(9, 127)

def db(w, q, g, dq=0):
    """Gradient through w and q = H2_I minus the sum of w."""
    y = g[:, None, :] @ w + dq
    return np.concatenate([g[:, :, None] * q[:, None, :] - y, y], axis=1)
import time
K = ((u2 @ u2.T) ** 2).reshape(9, 127, 9, 127).transpose(0, 2, 1, 3).copy()
F = np.sign(D)
w0 = D[:, :-1, :]

def wq(d):
    return (d[:, :-1, :], d[:, -1, :] - d[:, :-1, :].sum(1))

def state(d):
    """Objective, four face constraints, derivatives and Hessian data."""
    w, q = wq(d)
    v = (w @ q[:, :, None])[:, :, 0]
    x = base - mat(v)
    l, V = np.linalg.eigh(x)
    p = np.argsort(linear_sum_assignment(-abs(u1 @ V))[1])
    Q = u1[p]
    S = np.sign(l)
    S[61] = 0
    R = Q.T * l @ Q - x
    diag = np.einsum('ij,ij->i', Q @ R, Q)
    Y = V * diag @ V.T - R
    g0 = -cof(V * S @ V.T)
    g1 = -cof(Y)
    g2 = g0 + cof(np.eye(76))
    gap = e0 + S @ l - l.sum() + 0.5 * (q * q).sum()
    lm = S @ l + 0.25 * (abs(d).sum(1) ** 2).sum()
    delta = (w - w0) @ bt(w0) + w @ bt(w - w0)
    H = T + (K @ delta @ K.transpose(0, 1, 3, 2)).sum(1)
    e2 = 0.25 * (q0 + ((T + H) * delta).sum())
    vals = np.array([lm, 0.5 * norm(R) ** 2, gap, l[61], e2])
    J = [db(w, q, g0) + 0.5 * F * abs(d).sum(1, keepdims=True), db(w, q, g1), db(w, q, g2, q[:, None, :]), db(w, q, -cof(np.outer(V[:, 61], V[:, 61]))), np.concatenate([H @ w, np.zeros_like(d[:, -1:, :])], axis=1)]
    return (vals, np.stack(J), (w, q, l, V, Q, diag, S, H))

def hess(s, m):
    """Apply the Hessian of the Lagrangian on the selected sign face."""
    w, q, l, V, Q, diag, S, H = s
    a, b, c, d = m
    Z = (1 + b) * S - b + a * diag
    Z[61] += c
    R = Q.T * l @ Q - V * l @ V.T
    g = -cof(V * Z @ V.T - a * R)
    diag2 = (Z[:, None] - Z[None, :]) / (l[:, None] - l[None, :] + np.eye(76))

    def apply(t):
        dw, dq = wq(t)
        dx = -mat(dw @ q[:, :, None] + w @ dq[:, :, None])
        X = V.T @ dx @ V
        dr = Q.T * X.diagonal() @ Q - dx
        dy = V @ (diag2 * X) @ V.T + a * (V * np.sum(Q @ dr * Q, axis=1) @ V.T - dr)
        out = db(w, q, -cof(dy), b * dq[:, None, :]) + db(dw, dq, g) + 0.5 * F * np.sum(t * F, axis=1, keepdims=True)
        jac = dw @ bt(w)
        y = (K @ (jac + bt(jac)) @ K.transpose(0, 1, 3, 2)).sum(1)
        out[:, :-1] += d * (y @ w + H @ dw)
        return out
    return apply

def precond(s, m, active, rho):
    """Independent blocks for each 45-vector. Invert on the active face."""
    w, q, l, V, Q, diag, S, H = s
    a, b, c, d = m
    precond = np.zeros((9, 128, 45, 45))
    for i in range(9):
        T = w[i].T @ K[i, i] @ w[i] * d + a * np.outer(q[i], q[i]) + np.eye(45) * 2.0
        for j in range(128):
            if j == 127:
                T = w[i].T @ K[i, i] @ w[i] * a + np.eye(45) * 0.3
            idx = np.ix_(active[i, j], active[i, j])
            precond[i, j][idx] = np.linalg.inv((T + np.diag(rho[i, j]))[idx])
    return lambda x: (precond @ x[:, :, :, None])[:, :, :, 0]

def cycle(d, n, mu=1e-07, add=0):
    """One projected Newton solve, sign-safe step, and nonlinear correction."""
    start = time.time()
    v, J, s = state(d)
    active = abs(D) > 1e-08
    J[:, ~active] = 0
    g = J[0]
    Q = J[1:].reshape(4, -1)
    M = np.linalg.solve(Q @ Q.T, Q)
    m = -M @ g.ravel()
    rho = mu / np.maximum(abs(d), 1e-08) ** 2 + add

    def proj(y):
        y[~active] = 0
        return y - (M @ y.ravel() @ Q).reshape(y.shape)
    A = hess(s, m)
    pc = precond(s, m, active, rho)
    r = -proj(g)
    z = proj(pc(r))
    u = r * 0
    rr = (r * z).sum()
    gg = -r.copy()
    print('initial', v[0], norm(r), m, mu, flush=True)
    for i in range(n):
        h = proj(A(z) + rho * z)
        cur = (z * h).sum()
        if cur < 0:
            print('indefinite', cur, i)
            break
        u += rr / cur * z
        r -= rr / cur * h
        pv = proj(pc(r))
        prv = rr
        rr = (r * pv).sum()
        z = pv + rr / prv * z
        if i % 50 == 0 or i == n - 1:
            print('step', i, 'norm', norm(u), 'r', norm(r), 'pred', 0.5 * (u * gg).sum(), 'limit', np.min(np.where(u * F < 0, abs(d) / (abs(u) + 1e-80), 1e+40)), time.time() - start, flush=True)
    limit = np.min(np.where(u * F < 0, abs(d) / (abs(u) + 1e-80), 1e+40))
    t = min(1, limit * 0.95)
    for j in range(15):
        dd = d + t * u
        for i in range(8):
            v2, J2, _ = state(dd)
            C = J2[1:].copy()
            C[:, abs(dd) < 0.0001] = 0
            C = C.reshape(4, -1)
            dd -= (np.linalg.solve(C @ C.T, v2[1:] - v0[1:]) @ C).reshape(dd.shape)
            if np.max(abs((v2 - v0)[1:] / np.array([1e-17, 1e-12, 1e-14, 1e-17]))) < 5:
                break
        v2 = state(dd)[0]
        print('try', j, 'alpha', t, 'diff', v2 - v0, flush=True)
        if v2[0] < v[0] and np.max(abs((v2 - v0)[1:] / np.array([1e-17, 1e-12, 1e-14, 1e-17]))) < 5 and (F * dd >= 0).all():
            return dd
        t *= 0.5
    return d
v0 = state(D)[0]
if __name__ == '__main__':
    import sys
    d = D.copy()
    for j in range(int(sys.argv[2])):
        d = cycle(d, 500, 1e-07, 0.0)
        np.savez_compressed(f'pr{j}.npz', **{**f, 'W': d[:, :-1, :].copy(), 'H2_I': d[:, -1, :].copy()})
