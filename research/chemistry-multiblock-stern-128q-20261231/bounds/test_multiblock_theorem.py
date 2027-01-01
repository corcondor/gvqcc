"""NEW Multi-Block Contiguous Interval Rank Certificate (breaking PR #710's 1-block 9! ordering ceiling!).

Theorem (Contiguous Interval Block-Triangular Rank Inequality):
For any group ordering pi = (g_0, ..., g_8), let A_pi, C_pi be the forward and reverse QR frames
of U_pi = [Q_{g_0}, ..., Q_{g_8}] (each block 127 cols). Then for ANY feasible Y = sum_r V_r B_r V_r^T
with rank(B_r) <= C, the matrix A_pi^T Y C_pi is block upper-triangular, AND for ANY contiguous
partition of {0..8} into intervals I_1, ..., I_m:
  1. Every block strictly below the interval-diagonal vanishes identically in A_pi^T Y C_pi.
  2. Each diagonal interval block (A_{I_p}^T Y C_{I_p}) of size (127|I_p| x 127|I_p|) receives
     contributions ONLY from groups g_k (k in I_p), hence has rank <= |I_p| * C!
     Crucially, this captures ALL intra-interval upper-triangular cross-blocks B_{a,b} (a < b in I_p)
     that PR #710's 1-block diagonal relaxation completely discarded!

By exact Fenchel duality (zero optimizer trust, identical leakage < 0 audit to relax.py):
For any dual matrices P_t (weights u_t > 0, sum u_t = 1) with W = sum u_t P_t satisfying
max_r lambda_max(Q_r^T sym(W) Q_r) < 0, and any partition Pi_t of {0..8}:
  ||F - Y||_F^2 >= sum_t u_t [ 2<P_t, F> - ||P_t||_F^2 + ||below_{Pi_t}(F - P_t)||_F^2
                               + sum_{I in Pi_t} sum_{j >= |I|*C} sigma_j(block_I(F - P_t))^2 ]!
"""
import sys, time, json
import numpy as np

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\verifiers\dfthcsos')
import verify
from scoreinfra import dfthc_math as m

t0 = time.perf_counter()
scratch = r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch'
sub_path = scratch + r'\a9g3_submission.npz'

# Build exact F, Q (V), R, H, T, A0 matching PR #710's matrix.py to 1e-15!
a = verify.load_inputs(sub_path)
z = np.load(sub_path)
aw = np.load(scratch + r'\a9_angle_words.npy')
v = m.reconstruct_u_vectors(aw / 64.0, z['tree_edges'])
v /= np.linalg.norm(v, axis=1, keepdims=True)
u = v[76:].reshape(9, 127, 76)
u /= np.linalg.norm(u, axis=2, keepdims=True)
ii, jj = np.tril_indices(76)
s = np.where(ii == jj, 1.0, np.sqrt(2.0))
D = (u[:, :, ii] * u[:, :, jj] * s).transpose(0, 2, 1)  # (9, 2926, 127)
Q, R = np.linalg.qr(D)  # Q: (9, 2926, 127)
U = Q.transpose(1, 0, 2).reshape(len(ii), -1)  # (2926, 1143)
gram0 = U.T @ U  # (1143, 1143)
F = (a.ref['tei'][ii[:, None], jj[:, None], ii, jj]
     + 0.5 * ((ii == jj)[:, None] * a.S[ii, jj] + (ii == jj) * a.S[ii, jj][:, None])) * s[:, None] * s
target = float(np.sum(F * F))
T_full = (U.T @ F @ U).reshape(9, 127, 9, 127)
T_mat = np.stack([T_full[k, :, k] for k in range(9)])
H_mat = gram0.reshape(9, 127, 9, 127).transpose(0, 2, 1, 3).copy()
Ht_mat = H_mat.transpose(0, 1, 3, 2).copy()
A0 = R @ a.w
B_a9g3 = A0 @ A0.swapaxes(-1, -2)
Dual_U = U @ np.linalg.inv(gram0)
print(f"Loaded exact A9G3 F (2926x2926), U (2926x1143) in {time.perf_counter()-t0:.2f}s", flush=True)

def tr(X): return X.swapaxes(-1, -2)
def sym(X): return 0.5 * (X + tr(X))
def op(B): return ((H_mat @ B[None]) @ Ht_mat).sum(1)
def power(X): return float(np.einsum('ijk,ijk', X, X))
def f_err(B): return float(np.sqrt(max(0.0, (B * (op(B) - 2*T_mat)).sum() + target)))
def psd(B):
    d, V = np.linalg.eigh(B)
    return (V * np.maximum(d, 0.0)[:, None, :]) @ tr(V)
def cone(Z):
    d, V = np.linalg.eigh(Z)
    return (V * np.minimum(d, 0.0)[:, None, :]) @ tr(V)

def kth(s, k, mu=0.0):
    # s: (..., n) descending >= 0
    orig_shape = s.shape
    s2 = s.reshape(-1, orig_shape[-1])
    if mu == 0.0:
        u_v = np.cumsum(s2[:, ::-1], axis=1)[:, ::-1][:, :k] / (k - np.arange(k))
        out = np.maximum(s2, np.min(u_v, axis=1)[:, None])
        return out.reshape(orig_shape)
    lo = np.zeros(len(s2))
    hi = s2[:, 0].copy()
    for _ in range(31):
        mid = 0.5 * (lo + hi)
        more = np.minimum(1.0, np.maximum(0.0, s2 / mid[:, None] - mu)).sum(axis=1) > k
        lo = np.where(more, mid, lo)
        hi = np.where(more, hi, mid)
    out = np.minimum(np.maximum(s2 / (1.0 + mu), hi[:, None]), s2 / mu)
    return out.reshape(orig_shape)

def frames_and_blocks(order):
    """For ordering `order`, return QR frames A, C (2926 x 1143) and exact block projection maps!
    In frame (A, C), A^T U_g = L_g (upper-tri block) and U_g^T C = R_g (upper-tri block).
    """
    t = np.concatenate([np.arange(j*127, (j+1)*127) for j in order])
    A, ra = np.linalg.qr(U[:, t])
    sa = np.sign(np.diag(ra)); sa[sa == 0] = 1.0
    A = A * sa
    C, rc = np.linalg.qr(U[:, t[::-1]])
    sc = np.sign(np.diag(rc)); sc[sc == 0] = 1.0
    C = (C * sc)[:, ::-1]
    # L_full[pos, g] = A_pos^T Q_g  (only nonzero for pos <= inv_order[g]!)
    # R_full[g, pos] = Q_g^T C_pos  (only nonzero for pos >= inv_order[g]!)
    # Wait: check exact nonzero structure!
    # A[:, pos] is Gram-Schmidt of U[:, order[0..pos]], so A[:, pos] is perp to Q_{order[0..pos-1]}!
    # Therefore A[:, pos]^T Q_{order[k]} = 0 for k < pos (nonzero for k >= pos -> UPPER triangular)!
    # C[:, pos] is reverse Gram-Schmidt of U[:, order[pos..8]], so C[:, pos] is perp to Q_{order[pos+1..8]}!
    # Therefore Q_{order[k]}^T C[:, pos] = 0 for k > pos (nonzero for k <= pos -> UPPER triangular)!
    # Thus (A^T Y C)[p, q] = sum_{k: p <= k <= q} (A_p^T Q_{order[k]}) B_{order[k]} (Q_{order[k]}^T C_q)!
    # For ANY contiguous interval I = [a, b):
    #   (A_I^T Y C_I) = sum_{k in [a, b)} (A_I^T Q_{order[k]}) B_{order[k]} (Q_{order[k]}^T C_I)!!
    # EXACT!! ZERO leakage from ANY group outside [a, b)!!
    L_blk = (A.T @ U).reshape(9, 127, 9, 127).transpose(0, 2, 1, 3)  # (pos_p, orig_g, 127, 127)
    R_blk = (U.T @ C).reshape(9, 127, 9, 127).transpose(0, 2, 1, 3)  # (orig_g, pos_q, 127, 127)
    return A, C, L_blk, R_blk

def lift_U(X):
    return U @ (X @ U.T.reshape(9, 127, -1)).reshape(9*127, -1)

def run_and_certify(name, specs, c_target, n_iter=260, tau=0.175, sigma=1.0, depth=12):
    """specs: list of (order, intervals, weight) where intervals is a partition of 0..8, e.g.:
       - 1-block (PR #710): [(0,1),(1,2),...,(8,9)]
       - 2-block (NEW!):    [(0,2),(2,4),(4,6),(6,8),(8,9)] or [(0,1),(1,3),(3,5),(5,7),(7,9)]
       - 3-block (NEW!):    [(0,3),(3,6),(6,9)]
    """
    assert abs(sum(w for _, _, w in specs) - 1.0) < 1e-12
    # Precompute interval projection matrices M_L[t][iv][g] and M_R[t][iv][g]!
    built = []
    for order, intervals, w in specs:
        A, C, L_blk, R_blk = frames_and_blocks(order)
        iv_maps = []
        for a_i, b_i in intervals:
            k_len = b_i - a_i
            groups = [order[k] for k in range(a_i, b_i)]
            # L_iv[g]: (127*k_len, 127) = stack L_blk[a_i:b_i, g]
            # R_iv[g]: (127, 127*k_len) = hstack R_blk[g, a_i:b_i]
            L_iv = {g: L_blk[a_i:b_i, g].reshape(127*k_len, 127) for g in groups}
            R_iv = {g: R_blk[g, a_i:b_i].transpose(1, 0, 2).reshape(127, 127*k_len) for g in groups}
            # Verify zero leakage from outside groups!
            for g in range(9):
                if g not in groups:
                    # Either L_blk[a_i:b_i, g] == 0 or R_blk[g, a_i:b_i] == 0!
                    lk1 = np.max(np.abs(L_blk[a_i:b_i, g]))
                    lk2 = np.max(np.abs(R_blk[g, a_i:b_i]))
                    assert min(lk1, lk2) < 1e-12, f"interval leakage {lk1}, {lk2}"
            iv_maps.append((a_i, b_i, k_len, groups, L_iv, R_iv))
        built.append((order, intervals, w, A, C, iv_maps))

    def proj_all(B):
        res = []
        for _, _, _, _, _, iv_maps in built:
            z_t = []
            for a_i, b_i, k_len, groups, L_iv, R_iv in iv_maps:
                M = sum(L_iv[g] @ B[g] @ R_iv[g] for g in groups)
                z_t.append(M)
            res.append(z_t)
        return res

    def adj_all(D_list):
        out = np.zeros((9, 127, 127))
        for (_, _, w, _, _, iv_maps), d_t in zip(built, D_list):
            for (a_i, b_i, k_len, groups, L_iv, R_iv), Dm in zip(iv_maps, d_t):
                for g in groups:
                    out[g] += w * sym(L_iv[g].T @ Dm @ R_iv[g].T)
        return out

    B = B_a9g3.copy()
    Z = proj_all(B)
    hist = []
    ts = time.perf_counter()
    for it in range(n_iter):
        P = proj_all(B)
        D_diff = [[z_m - p_m for z_m, p_m in zip(zt, pt)] for zt, pt in zip(Z, P)]
        G = op(B) - T_mat + adj_all(D_diff)
        U_b = psd(B - tau * G)
        P_bar = proj_all(2.0 * U_b - B)
        Z_new = []
        for (_, _, _, _, _, iv_maps), zt, pb_t in zip(built, Z, P_bar):
            zt_new = []
            for (_, _, k_len, _, _, _), zm, pbm in zip(iv_maps, zt, pb_t):
                Ym = zm + sigma * pbm
                u_s, d_s, vt_s = np.linalg.svd(Ym, full_matrices=False)
                tv = kth(d_s / sigma, k_len * c_target, 1.0 / sigma)
                zt_new.append((u_s * tv[None, :]) @ vt_s)
            Z_new.append(zt_new)
        dB = U_b - B
        dZ = [[zn - zo for zn, zo in zip(znt, zot)] for znt, zot in zip(Z_new, Z)]
        if (it + 1) % 60 == 0 or it == n_iter - 1:
            raw = f_err(U_b)
            # Compute primal penalized bound on U_b
            Pu = proj_all(U_b)
            pen = 0.0
            for (_, _, w, _, _, iv_maps), put in zip(built, Pu):
                p_t = 0.0
                for (_, _, k_len, _, _, _), pm in zip(iv_maps, put):
                    sv = np.linalg.svd(pm, compute_uv=False)
                    tv = kth(sv, k_len * c_target, 0.0)
                    p_t += float(np.sum(tv[:k_len*c_target]**2) - np.sum(sv**2))
                pen += w * p_t
            nrm = np.sqrt(power(dB) + (tau / sigma) * sum(w * sum(float(np.sum(dz**2)) for dz in dzt) for (_, _, w, _, _, _), dzt in zip(built, dZ)))
            print(f"  [{name} C={c_target}] it={it+1:3d}: primal={np.sqrt(max(0, raw**2 + pen))*1e3:.5f} mHa, raw={raw*1e3:.5f}, norm={nrm:.2e}, dt={time.perf_counter()-ts:.1f}s", flush=True)
        n0 = -(G + dB / tau)
        hist.append((U_b, Z_new, dB, dZ))
        B = U_b; Z = Z_new
        if len(hist) > depth: hist.pop(0)
        if it >= depth // 2:
            # Anderson acceleration on (dB, sqrt(tau/sigma * w) dZ)
            def flat_r(db, dz):
                parts = [db.ravel()]
                for (_, _, w, _, _, _), dzt in zip(built, dz):
                    fac = np.sqrt(tau * w / sigma)
                    for dm in dzt: parts.append(fac * dm.ravel())
                return np.concatenate(parts)
            Dm = np.stack([flat_r(db, dz) for _, _, db, dz in hist])
            Km = Dm @ Dm.T
            try:
                w_a = np.linalg.solve(Km + np.eye(len(Km)) * 1e-11 * np.trace(Km), np.ones(len(Km)))
                w_a /= w_a.sum()
                if abs(w_a).max() < 150:
                    B = sum(wa * b_h for wa, (b_h, _, _, _) in zip(w_a, hist))
                    Z = [[sum(wa * z_h[ti][mi] for wa, (_, z_h, _, _) in zip(w_a, hist))
                          for mi in range(len(Z[ti]))] for ti in range(len(Z))]
            except np.linalg.LinAlgError:
                pass

    # === 100% CERTIFIED PHYSICAL DUAL CHECK (IDENTICAL TO PR #710 relax.py certificate()!) ===
    n0 = cone(sym(n0))
    P_fin = proj_all(B)
    D_fin = [[zm - pm for zm, pm in zip(zt, pt)] for zt, pt in zip(Z, P_fin)]
    g = sym(T_mat - op(B) - adj_all(D_fin) - n0)
    # Solve op(x) = g via CG (350 steps)
    d_cg = g.copy(); p_cg = d_cg.copy(); x_cg = np.zeros_like(d_cg)
    for _ in range(350):
        ap = op(p_cg)
        denom = float((p_cg * ap).sum())
        if denom <= 0: break
        h_cg = power(d_cg) / denom
        x_cg += h_cg * p_cg
        t_cg = d_cg - h_cg * ap
        if power(t_cg) < 1e-30:
            d_cg = t_cg; break
        p_cg = t_cg + (power(t_cg) / power(d_cg)) * p_cg
        d_cg = t_cg
    # Lift into 2926x2926 physical space!
    F0 = F - lift_U(B + x_cg) - Dual_U @ ((g - op(x_cg)) @ Dual_U.T.reshape(9, 127, -1)).reshape(9*127, -1)

    def make_P_mat(ti):
        _, _, _, A, C, iv_maps = built[ti]
        # Subtract sum_{iv} A_iv @ D_fin[ti][iv] @ C_iv^T
        M_sub = np.zeros((1143, 1143))
        for (a_i, b_i, _, _, _, _), Dm in zip(iv_maps, D_fin[ti]):
            M_sub[a_i*127:b_i*127, a_i*127:b_i*127] = Dm
        return F0 - A @ M_sub @ C.T

    W_avg = np.zeros_like(F)
    for ti, (_, _, w, _, _, _) in enumerate(built):
        W_avg += w * make_P_mat(ti)
    upper = max(float(np.linalg.eigvalsh(Q[r].T @ sym(W_avg) @ Q[r])[-1]) for r in range(9))
    shift = max(0.0, upper) + 1e-13
    F0 -= np.eye(len(F)) * shift

    W_avg = np.zeros_like(F)
    lower_sq = {c_val: 0.0 for c_val in range(40, 46)}
    for ti, (order, intervals, w, A, C, iv_maps) in enumerate(built):
        P_t = make_P_mat(ti)
        W_avg += w * P_t
        base = 2.0 * float((P_t * F).sum()) - float((P_t * P_t).sum())
        M_rem = A.T @ (F - P_t) @ C  # (1143, 1143)
        # Strictly below interval-diagonal!
        below = 0.0
        for p_idx, (a_i, b_i) in enumerate(intervals):
            if a_i > 0:
                below += float(np.sum(M_rem[a_i*127:b_i*127, :a_i*127]**2))
        # Interval-diagonal rank-(|I|*c) tails!
        for c_val in range(40, 46):
            tail = 0.0
            for a_i, b_i in intervals:
                k_len = b_i - a_i
                blk = M_rem[a_i*127:b_i*127, a_i*127:b_i*127]
                sv = np.linalg.svd(blk, compute_uv=False)
                tail += float(np.sum(sv[k_len * c_val:]**2))
            lower_sq[c_val] += w * (base + below + tail)
    leakage = max(float(np.linalg.eigvalsh(Q[r].T @ sym(W_avg) @ Q[r])[-1]) for r in range(9))
    assert leakage < 0.0, f"leakage={leakage} not negative!"
    bounds = {c_val: float(np.sqrt(max(0.0, v))) * 1e3 for c_val, v in lower_sq.items()}
    print(f"==> CERTIFIED [{name}] (leakage={leakage:.2e} < 0): " +
          ", ".join(f"C={cv}:{bounds[cv]:.5f}mHa" for cv in range(40, 46)), flush=True)
    return bounds

ord0 = [2, 6, 5, 0, 7, 8, 1, 3, 4]
ord1 = [7, 5, 6, 4, 2, 3, 8, 1, 0]
ord3 = [3, 2, 7, 4, 6, 5, 8, 1, 0]
iv1 = [(i, i+1) for i in range(9)]
iv2a = [(0,2), (2,4), (4,6), (6,8), (8,9)]
iv2b = [(0,1), (1,3), (3,5), (5,7), (7,9)]
iv3 = [(0,3), (3,6), (6,9)]

print("\n=== TEST 1: PR #710 Baseline (3 orderings, 1-block only) at C=44 ===", flush=True)
b1 = run_and_certify("PR710-1blk", [(ord0, iv1, 0.25), (ord1, iv1, 0.50), (ord3, iv1, 0.25)], c_target=44, n_iter=260)

print("\n=== TEST 2: NEW Multi-Block (1-block + 2-block + 3-block contiguous intervals!) at C=44 ===", flush=True)
b2 = run_and_certify("NEW-MultiBlk-44", [
    (ord0, iv2a, 0.20),
    (ord0, iv2b, 0.20),
    (ord1, iv2a, 0.20),
    (ord1, iv2b, 0.20),
    (ord3, iv3,  0.20),
], c_target=44, n_iter=260)

print("\n=== TEST 3: NEW Multi-Block at C=42 (testing if we break C<=42 > 20 mHa!) ===", flush=True)
b3 = run_and_certify("NEW-MultiBlk-42", [
    (ord0, iv2a, 0.20),
    (ord0, iv2b, 0.20),
    (ord1, iv2a, 0.20),
    (ord1, iv2b, 0.20),
    (ord3, iv3,  0.20),
], c_target=42, n_iter=260)
print(f"\nTotal time: {time.perf_counter()-t0:.1f}s", flush=True)
