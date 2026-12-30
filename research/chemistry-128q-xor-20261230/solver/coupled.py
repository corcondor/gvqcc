from solver import *
def coupled(shift=0.008, ridge=0.001, cshift=0.4):
    """Use a Schur complement for forbidden entries, a Woodbury update for W a, then constrain the tangent."""
    d=1+shift
    G=F.G+ridge*np.eye(127)
    Dinv=np.linalg.inv(w.transpose(0,2,1)@G@w)
    P=w@Dinv
    inv1=(np.linalg.inv(G)+(P@w.transpose(0,2,1))/(d*d-1))/d
    inv2=Dinv/F.mu[1]
    coeff=-1/((d*d-1)*F.mu[1])
    def unconstrained(v):
        return inv1@v@inv2+coeff*(P@v.transpose(0,2,1)@P)
    ac = 1.0 / cshift
    mask = []
    G0 = []
    for k, (E, D) in enumerate(zip(inv1, inv2)):
        i, j = np.where(~free[k, :127])
        H = E[i[:, None], i] * D[j[:, None], j]
        Z = P[k][i[:,None],j]
        H += coeff*Z*Z.T
        K = cho_solve(cho_factor(H), np.eye(len(i)))
        mask.append((i, j, K))
        s = D @ a[k]
        T = E[:, i] * s[j]
        q = P[k]@a[k]
        T += coeff*P[k][:,j]*q[i]
        G = s @ a[k] * E + coeff*np.outer(q,q) + ac * w[k] @ w[k].T - T @ K @ T.T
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
        t = unconstrained(v[:,:127])
        y = np.zeros_like(t)
        for k, (i, j, K) in enumerate(mask):
            y[k, i, j] = K @ t[k, i, j]
        r = np.empty_like(v)
        r[:, :127] = t - unconstrained(y)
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

