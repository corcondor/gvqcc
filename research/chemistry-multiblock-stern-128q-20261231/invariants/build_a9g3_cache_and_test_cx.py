import sys, io, zipfile, subprocess, time
import numpy as np

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\verifiers\dfthcsos')
import verify
from scoreinfra import dfthc_math as m

t0 = time.perf_counter()
scratch = r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch'
sub_path = scratch + r'\a9g3_submission.npz'
cache_path = scratch + r'\a9g3_fast_cache.npz'

a = verify.load_inputs(sub_path)
z = np.load(sub_path)
w_a9g3 = a.w        # (9, 127, 45)
W_a9g3 = a.W        # (9, 45)
angle_words = np.load(scratch + r'\a9_angle_words.npy')
edges = z['tree_edges']

v = m.reconstruct_u_vectors(angle_words / 64.0, edges)
v /= np.linalg.norm(v, axis=1, keepdims=True)
u_flat = v[76:].copy()
u_flat /= np.linalg.norm(u_flat, axis=1, keepdims=True)

ii, jj = np.tril_indices(76)
s = np.where(ii == jj, 1.0, np.sqrt(2.0))
D_all = (u_flat[:, ii] * u_flat[:, jj] * s[None, :]).T  # (2926, 1143)
F = (a.ref['tei'][ii[:, None], jj[:, None], ii, jj]
     + 0.5 * ((ii == jj)[:, None] * a.S[ii, jj] + (ii == jj) * a.S[ii, jj][:, None])) * s[:, None] * s
target = float(np.sum(F * F))

# Fast Gram M_all = (u_a . u_b)^2 directly! (0.01s instead of 2926x1143 matmul!)
G_uv = u_flat @ u_flat.T
M_all = G_uv * G_uv  # Exact! Check max diff vs D_all.T @ D_all
# Fast K_all = D_all.T @ F @ D_all using F = (F_sym) -> (D_all.T @ F) @ D_all
# Use float64 matmul: FD = F @ D_all is (2926, 2926) @ (2926, 1143)
t1 = time.perf_counter()
FD = F @ D_all
K_all = D_all.T @ FD
print(f"Built M_all, K_all in {time.perf_counter()-t1:.2f}s, M_err={np.max(np.abs(M_all - D_all.T @ D_all)):.2e}", flush=True)
np.savez(cache_path, M_all=M_all, K_all=K_all, target=target, w_a9g3=w_a9g3, W_a9g3=W_a9g3)

def build_HT_from_perm(perm_1143):
    # Exact Cholesky-based construction (no 2926 matrices!)
    idx = perm_1143.reshape(9, 127)
    R_inv = np.empty((9, 127, 127), dtype=np.float64)
    R_list = np.empty((9, 127, 127), dtype=np.float64)
    for r in range(9):
        Mr = M_all[np.ix_(idx[r], idx[r])]
        # Cholesky: Mr = L L^T -> R = L^T (upper triangular) so Q = D R^{-1} has Q^T Q = I!
        L = np.linalg.cholesky(Mr)
        R_list[r] = L.T
        R_inv[r] = np.linalg.inv(L).T  # R^{-1} = L^{-T}
    # H[r, s] = R_r^{-T} M[idx[r], idx[s]] R_s^{-1}
    H = np.empty((9, 9, 127, 127), dtype=np.float64)
    T = np.empty((9, 127, 127), dtype=np.float64)
    for r in range(9):
        Rt = R_inv[r].T
        T[r] = Rt @ K_all[np.ix_(idx[r], idx[r])] @ R_inv[r]
        for s_idx in range(r, 9):
            Hrs = Rt @ M_all[np.ix_(idx[r], idx[s_idx])] @ R_inv[s_idx]
            H[r, s_idx] = Hrs
            if s_idx != r:
                H[s_idx, r] = Hrs.T
    return H, T, R_list

def solve_c_anderson(H, T, c, steps=120, X_init=None, damp=0.4, depth=8):
    Ht = H.transpose(0, 1, 3, 2).copy()
    def grad(X):
        return ((H @ X[None]) @ Ht).sum(1) - T
    def f_err(X):
        return float(np.sqrt(max(0.0, (X * (grad(X) - T)).sum() + target)))
    def proj(X):
        l, V = np.linalg.eigh(X)
        Y = V[:, :, -c:] * np.sqrt(np.maximum(l[:, -c:], 0.0))[:, None, :]
        return Y @ Y.transpose(0, 2, 1)
    if X_init is None:
        # Spectral-norm safe init: start from T / 9 projected
        X = proj(T / 3.0)
    else:
        X = proj(X_init)
    # Estimate step size: in rank.py, grad(X) uses step=1.0 because ||H_op|| ~ 2.5? Wait: check rank.py!
    # In rank.py: Y = proj(X - G, c); B = gram(Y); d = B - X; X = X + 0.4 * d!
    best = f_err(X)
    hist = []
    for step in range(steps):
        G = grad(X)
        B = proj(X - G)
        d = B - X
        err = f_err(B)
        if err < best:
            best = err
        if np.linalg.norm(d) < 1e-10:
            break
        hist.append((B, d))
        if len(hist) > depth:
            hist.pop(0)
        X = X + damp * d
        if step < 3:
            continue
        Dm = np.stack([r.ravel() for _, r in hist])
        Km = Dm @ Dm.T
        trK = np.trace(Km)
        if trK > 0:
            try:
                w = np.linalg.solve(Km + np.eye(len(Km)) * trK * 1e-11, np.ones(len(Km)))
                w /= w.sum()
                if abs(w).max() < 80:
                    trial = sum(xi * b for xi, (b, _) in zip(w, hist))
                    if np.linalg.norm(trial - X) < 0.08:
                        X = trial
            except np.linalg.LinAlgError:
                pass
    return best

# 1. Verify exact match on identity perm for C=45 and C=44!
H0, T0, R0 = build_HT_from_perm(np.arange(1143))
A0 = np.einsum('rij,rjc->ric', R0, w_a9g3)
B0 = A0 @ A0.transpose(0, 2, 1)
e45_id = solve_c_anderson(H0, T0, 45, steps=1, X_init=B0)
e44_id = solve_c_anderson(H0, T0, 44, steps=120, X_init=B0)
print(f"Identity verify: C=45={e45_id*1e3:.6f} mHa, C=44 (120 iters)={e44_id*1e3:.6f} mHa", flush=True)

# 2. Test B=105/group (sel=10 bits!) with PROPER damped Anderson solver!
print("\n=== TEST B (FIXED SOLVER): (R=9, B=105, sel=10 bits!) ===", flush=True)
keep_idx = []
for r in range(9):
    row_energy = np.sum(w_a9g3[r] ** 2, axis=1)
    top105 = np.sort(np.argsort(row_energy)[-105:])
    keep_idx.append(top105)
R105 = np.empty((9, 105, 105))
R105_inv = np.empty((9, 105, 105))
for r in range(9):
    gidx = r * 127 + keep_idx[r]
    L = np.linalg.cholesky(M_all[np.ix_(gidx, gidx)])
    R105[r] = L.T
    R105_inv[r] = np.linalg.inv(L).T
H105 = np.empty((9, 9, 105, 105))
T105 = np.empty((9, 105, 105))
for r in range(9):
    gidx_r = r * 127 + keep_idx[r]
    T105[r] = R105_inv[r].T @ K_all[np.ix_(gidx_r, gidx_r)] @ R105_inv[r]
    for s_idx in range(r, 9):
        gidx_s = s_idx * 127 + keep_idx[s_idx]
        Hrs = R105_inv[r].T @ M_all[np.ix_(gidx_r, gidx_s)] @ R105_inv[s_idx]
        H105[r, s_idx] = Hrs
        if s_idx != r:
            H105[s_idx, r] = Hrs.T
A105 = np.einsum('rij,rjc->ric', R105, np.stack([w_a9g3[r][keep_idx[r]] for r in range(9)]))
B105_init = A105 @ A105.transpose(0, 2, 1)
for c_test in [105, 50, 45]:
    ec = solve_c_anderson(H105, T105, c_test, steps=120, X_init=B105_init)
    print(f"  B=105/group, C={c_test:3d}: e2 = {ec*1e3:.4f} mHa", flush=True)

# 3. Test ZERO-PAID-GATE G_{8,9} CX permutations with PROPER damped Anderson solver!
print("\n=== TEST C (FIXED SOLVER): Zero-Paid-Gate CX(a8,aj)/CX(a9,aj) Permutations for C=44 ===", flush=True)
addrs = np.arange(76, 1219)
def test_cx(label, fn):
    pa = fn(addrs)
    assert np.all((pa >= 76) & (pa < 1219)) and len(np.unique(pa)) == 1143
    perm = pa - 76
    g_old = (addrs - 76) // 127
    g_new = perm // 127
    n_chg = int(np.sum(g_old != g_new))
    Hp, Tp, Rp = build_HT_from_perm(perm)
    # Warm start: carry over w_a9g3 rows that stayed in the same group!
    w_warm = np.zeros_like(w_a9g3)
    for new_pos in range(1143):
        old_pos = perm[new_pos]
        if new_pos // 127 == old_pos // 127:
            w_warm[new_pos // 127, new_pos % 127] = w_a9g3[old_pos // 127, old_pos % 127]
    Ap = np.einsum('rij,rjc->ric', Rp, w_warm)
    Bp = Ap @ Ap.transpose(0, 2, 1)
    e44 = solve_c_anderson(Hp, Tp, 44, steps=120, X_init=Bp if n_chg < 200 else None)
    print(f"  {label:18s}: chg={n_chg:4d}/1143  C=44 e2 = {e44*1e3:.4f} mHa (vs id {e44_id*1e3:.4f})", flush=True)

for j in range(6):
    test_cx(f"CX(a8,a{j})", lambda a, j=j: a ^ (((a>>8)&1)<<j))
    test_cx(f"CX(a9,a{j})", lambda a, j=j: a ^ (((a>>9)&1)<<j))
test_cx("CX(a8,a0)+CX(a9,a0)", lambda a: a ^ (((a>>8)&1)<<0) ^ (((a>>9)&1)<<0))
test_cx("CX(a8,a1)+CX(a9,a0)", lambda a: a ^ (((a>>8)&1)<<1) ^ (((a>>9)&1)<<0))
test_cx("CX(a8,a0)+CX(a9,a1)", lambda a: a ^ (((a>>8)&1)<<0) ^ (((a>>9)&1)<<1))
print(f"Total time: {time.perf_counter()-t0:.1f}s", flush=True)
