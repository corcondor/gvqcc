"""R34 constrained coefficient refit with a restricted Kronecker inverse."""
from physics import *
import hessian as F
f0 = evaluate(x0)[0]

def newton(x, nt=12):
    """Restore all nine constraints together using minimum-norm linear corrections."""
    for i in range(nt):
        f, t, c, J, info = evaluate(x)
        r, R = side(x)
        A = proj(np.concatenate([J, R]))
        B = norm(A, axis=1)
        q, u = np.linalg.qr((A / B[:, None]).T)
        dx = q @ np.linalg.solve(u.T, (target - np.r_[c, r]) / B)
        mu = np.linalg.solve(u, -q.T @ proj(t)[0]) / B
        if norm(dx) < 1e-14 and np.all(r[:4] < -5e-09) and (info['perm'] == 0):
            break
        if norm(dx) > 0.002:
            break
        x = exact(x + dx.reshape(x.shape))
    return (x, f, c, r, mu, t, J, R, q, info, norm(dx))
target = np.array([-2e-14, -1e-14, -2.3e-11, -5.5e-08, -2.7e-08, -1.35e-07, -2.5e-08, 0, 5.9e-09 - E0[61]])

def quality(x):
    y, fy, c, r, mu, t, J, R, q, info, nm = newton(x, 12)
    gain = (f0 - fy) * 5073030
    print('gain', gain, info, nm, flush=True)
    return (y, gain, bool(info['perm'] == 0 and max(c) < 0 and (max(r[:4]) < 0) and (nm < 1e-11)))

def snap(u):
    """Restore the desired first-order change of the contraction W a after both factors move."""
    b = exact(x0 + u.reshape(x0.shape))
    w = x0[:, :127]
    a = x0[:, 127]
    tar = (w @ b[:, 127, :, None] + b[:, :127] @ a[:, :, None] - w @ a[:, :, None])[:, :, 0]
    for j in range(4):
        err = tar - (b[:, :127] @ b[:, 127, :, None])[:, :, 0]
        dx = err[:, :, None] * b[:, None, 127, :] * free[:, :127] / np.maximum(1e-10, (b[:, None, 127, :] ** 2 * free[:, :127]).sum(2, keepdims=True))
        b[:, :127] += dx
        b = exact(b)
    return b
g = F.p(evaluate(x0)[1]).ravel()
from scipy.linalg import cho_factor, cho_solve, block_diag
w = x0[:, :127]
a = x0[:, 127]

def wood(ashift=0.005, bshift=0.0004, cshift=0.4):
    """Use a Schur complement for forbidden entries, a Woodbury update for W a, then constrain the tangent."""
    inv1 = np.linalg.inv(F.G + ashift * np.eye(127))
    inv2 = np.linalg.inv(F.Ga + bshift * np.eye(45)) / F.mu[1]
    ac = 1.0 / cshift
    mask = []
    G0 = []
    for k, (E, D) in enumerate(zip(inv1, inv2)):
        i, j = np.where(~free[k, :127])
        H = E[i[:, None], i] * D[j[:, None], j]
        K = cho_solve(cho_factor(H), np.eye(len(i)))
        mask.append((i, j, K))
        s = D @ a[k]
        T = E[:, i] * s[j]
        G = s @ a[k] * E + ac * w[k] @ w[k].T - T @ K @ T.T
        G0.append(G)
    M = block_diag(*G0)
    L = np.linalg.cholesky((M + M.T) * 0.5)
    q, U = np.linalg.eigh(L.T @ F.H @ L)
    print('wood Hessian', np.quantile(q, [0, 0.05, 0.25, 0.5, 0.9, 1]), flush=True)
    q = np.maximum(q, 0.0)
    U = np.linalg.solve(L.T, U)
    B = U * (q / (1 + q)) @ U.T

    def restricted(v):
        """Apply the per-block inverse restricted to the original nonzero W coefficients."""
        t = inv1 @ v[:, :127] @ inv2
        y = np.zeros_like(t)
        for k, (i, j, K) in enumerate(mask):
            y[k, i, j] = K @ t[k, i, j]
        r = np.empty_like(v)
        r[:, :127] = t - inv1 @ y @ inv2
        r[:, 127] = v[:, 127] * ac
        return r

    def begin(v):
        """Apply the spectral update in the 1,143-dimensional contraction coordinates."""
        t = restricted(v.reshape(x0.shape))
        d = (t[:, :127] @ a[:, :, None] + w @ t[:, 127, :, None]).ravel()
        z = (B @ d).reshape(9, 127, 1)
        y = np.empty_like(t)
        y[:, :127] = z * a[:, None]
        y[:, 127] = (z * w).sum(1)
        return (t - restricted(y)).ravel()
    A = np.concatenate((F.R.T, np.array([(free * (np.arange(45)[None, None, :] == j) * (np.arange(9)[:, None, None] == i)).ravel() for i, j in zip(*np.where(flat))])))
    U = np.stack([begin(v) for v in A])
    L = np.linalg.cholesky(A @ U.T)
    C = np.linalg.solve(L, U)

    def pre(v):
        out = begin(v) - C.T @ (C @ v)
        return F.p(out).ravel()
    return pre

def cgfit(pre, it, grad=g):
    """Compute an unconstrained sign trial in the original tangent space."""
    t0 = time.time()
    v = -grad.copy()
    y = np.zeros(sz)
    z = pre(v)
    p = z.copy()
    r = v @ z
    for i in range(1, it + 1):
        u = F.lin(p)
        denom = p @ u
        assert denom > 0
        step = r / denom
        y += step * p
        v -= step * u
        z = pre(v)
        s = v @ z
        p = p * (s / r) + z
        r = s
    return y

def fix(first, pre):
    """Freeze sign-crossing coefficients at zero and return the new constrained inverse."""
    changed = set()
    while True:
        y = first.copy()
        if changed:
            idx = sorted(changed)
            HH = []
            for j in idx:
                e = np.zeros(sz)
                e[j] = 1.0
                HH.append(pre(e))
            HH = np.stack(HH)
            L = np.linalg.cholesky(HH[:, idx])
            Q = np.linalg.solve(L, HH)
            dt = np.linalg.solve(L, (x0.ravel() + first)[idx])
            y -= dt @ Q
            y[idx] = -x0.ravel()[idx]
        Y = x0 + y.reshape(x0.shape)
        flips = Y * x0 < 0
        if not flips.any():
            break
        changed.update(np.flatnonzero(flips))
        if len(changed) > 100:
            raise RuntimeError
    if not changed:
        return (y, [], pre)

    def p(v):
        """Project to the nullspace of the normalized constraint rows."""
        return pre(v) - Q.T @ (Q @ v)
    return (y, idx, p)

def correction(first, pre, it=50, filename='fit'):
    """Correct the quadratic drift of W W.T while respecting the new zero constraints."""
    y, ids, p = fix(first, pre)
    print('frozen', ids, flush=True)
    free0 = free.copy()
    free.ravel()[ids] = False
    b = snap(y)
    free[:] = free0
    dy = y.reshape(x0.shape)[:, :127]
    d = b[:, :127] - w
    e = d - dy
    U = d @ d.transpose(0, 2, 1)
    U += e @ w.transpose(0, 2, 1) + w @ e.transpose(0, 2, 1)
    grad = np.zeros(x0.shape)
    grad[:, :127] = F.mu[1] * (JJ @ e + (blocks @ U[None] @ KK).sum(1) @ w)
    r = -g - F.lin(y) - F.p(grad).ravel()
    print('before', norm(g), norm(F.lin(y)), norm(grad), norm(r), flush=True)
    d = p(r)
    t = r @ d
    best = 0
    for k in range(it + 1):
        if k in (0, 10, 50, 100, 150, 200, 300, 400, it):
            if ids:
                y[ids] = -x0.ravel()[ids]
            z, idx, _ = fix(y, pre)
            free.ravel()[ids + idx] = False
            b, gain, ok = quality(snap(z))
            assert np.count_nonzero(b[~free]) == 0
            free[:] = free0
            print(k, 'flips', (b * x0 < 0).sum(), 'gain', gain, flush=True)
            if ok and gain > best:
                best = gain
                save(b, filename + str(k))
            if k == it:
                break
        u = F.lin(d)
        step = t / (d @ u)
        y += step * d
        r -= step * u
        z = p(r)
        s = r @ z
        d = z + d * (s / t)
        t = s
if __name__ == '__main__':
    pre = wood()
    d = cgfit(pre, int(sys.argv[1]))
    correction(d * float(sys.argv[2]), pre, int(sys.argv[3]), 'fit')
