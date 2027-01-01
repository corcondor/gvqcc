"""7-Ordering Contiguous Multi-Block (2-block 254x254) Certified Lower Bounds for C=44 and C=42.
Tests whether our NEW Contiguous Multi-Block Interval Inequality:
  1. Strictly beats PR #710's proven ALL-9! (362,880) 1-block ordering ceiling (19.222518 mHa) at C=44!
  2. Pushes C=42 strictly above PR #710's 7-ordering 1-block bound (19.62297 mHa) toward/above 20.0 mHa!

Parallelizes per-term 254x254 SVDs across threads (with OPENBLAS_NUM_THREADS=1) for ~4x speedup.
All final bounds are 100% self-certified with physical 2926x2926 QR frames and assert leakage < 0.
"""
import sys, time, json
from concurrent.futures import ThreadPoolExecutor
import numpy as np

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\verifiers\dfthcsos')
import verify
from scoreinfra import dfthc_math as m

t0 = time.perf_counter()
scratch = r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch'
sub_path = scratch + r'\a9g3_submission.npz'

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
Q, R = np.linalg.qr(D)
U = Q.transpose(1, 0, 2).reshape(len(ii), -1)  # (2926, 1143)
gram0 = U.T @ U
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
print(f"Loaded exact A9G3 F, U in {time.perf_counter()-t0:.2f}s", flush=True)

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

def kth(s_arr, k, mu=0.0):
    orig_shape = s_arr.shape
    s2 = s_arr.reshape(-1, orig_shape[-1])
    if mu == 0.0:
        u_v = np.cumsum(s2[:, ::-1], axis=1)[:, ::-1][:, :k] / (k - np.arange(k))
        return np.maximum(s2, np.min(u_v, axis=1)[:, None]).reshape(orig_shape)
    lo = np.zeros(len(s2))
    hi = s2[:, 0].copy()
    for _ in range(31):
        mid = 0.5 * (lo + hi)
        more = np.minimum(1.0, np.maximum(0.0, s2 / mid[:, None] - mu)).sum(axis=1) > k
        lo = np.where(more, mid, lo)
        hi = np.where(more, hi, mid)
    return np.minimum(np.maximum(s2 / (1.0 + mu), hi[:, None]), s2 / mu).reshape(orig_shape)

def frames_and_blocks(order):
    t = np.concatenate([np.arange(j*127, (j+1)*127) for j in order])
    A, ra = np.linalg.qr(U[:, t])
    sa = np.sign(np.diag(ra)); sa[sa == 0] = 1.0
    A = A * sa
    C, rc = np.linalg.qr(U[:, t[::-1]])
    sc = np.sign(np.diag(rc)); sc[sc == 0] = 1.0
    C = (C * sc)[:, ::-1]
    L_blk = (A.T @ U).reshape(9, 127, 9, 127).transpose(0, 2, 1, 3)
    R_blk = (U.T @ C).reshape(9, 127, 9, 127).transpose(0, 2, 1, 3)
    return A, C, L_blk, R_blk

def lift_U(X):
    return U @ (X @ U.T.reshape(9, 127, -1)).reshape(9*127, -1)

def run_and_certify(name, specs, c_target, n_iter=360, tau=0.178, sigma=1.0, depth=8):
    assert abs(sum(w for _, _, w in specs) - 1.0) < 1e-12
    # Cache QR frames by ordering tuple!
    frame_cache = {}
    built = []
    for order, intervals, w in specs:
        key = tuple(order)
        if key not in frame_cache:
            frame_cache[key] = frames_and_blocks(order)
        A, C, L_blk, R_blk = frame_cache[key]
        iv_maps = []
        for a_i, b_i in intervals:
            k_len = b_i - a_i
            groups = [order[k] for k in range(a_i, b_i)]
            L_iv = {g: L_blk[a_i:b_i, g].reshape(127*k_len, 127) for g in groups}
            R_iv = {g: R_blk[g, a_i:b_i].transpose(1, 0, 2).reshape(127, 127*k_len) for g in groups}
            iv_maps.append((a_i, b_i, k_len, groups, L_iv, R_iv))
        built.append((order, intervals, w, A, C, iv_maps))

    def proj_term(args):
        iv_maps, B = args
        return [sum(L_iv[g] @ B[g] @ R_iv[g] for g in groups) for _, _, _, groups, L_iv, R_iv in iv_maps]

    def svd_term(args):
        iv_maps, zt, pbt = args
        out = []
        for (_, _, k_len, _, _, _), zm, pbm in zip(iv_maps, zt, pbt):
            Ym = zm + sigma * pbm
            u_s, d_s, vt_s = np.linalg.svd(Ym, full_matrices=False)
            tv = kth(d_s / sigma, k_len * c_target, 1.0 / sigma)
            out.append((u_s * tv[None, :]) @ vt_s)
        return out

    pool = ThreadPoolExecutor(max_workers=min(len(built), 12))
    try:
        def proj_all(B):
            return list(pool.map(proj_term, [(b[5], B) for b in built]))

        def adj_all(D_list):
            def adj_term(args):
                w, iv_maps, dt = args
                acc = np.zeros((9, 127, 127))
                for (_, _, _, groups, L_iv, R_iv), Dm in zip(iv_maps, dt):
                    for g in groups:
                        acc[g] += w * sym(L_iv[g].T @ Dm @ R_iv[g].T)
                return acc
            return sum(pool.map(adj_term, [(b[2], b[5], dt) for b, dt in zip(built, D_list)]))

        B = B_a9g3.copy()
        Z = proj_all(B)
        hist = []
        ts = time.perf_counter()
        for it in range(n_iter):
            P = proj_all(B)
            D_diff = [[zm - pm for zm, pm in zip(zt, pt)] for zt, pt in zip(Z, P)]
            G = op(B) - T_mat + adj_all(D_diff)
            U_b = psd(B - tau * G)
            P_bar = proj_all(2.0 * U_b - B)
            Z_new = list(pool.map(svd_term, [(b[5], zt, pbt) for b, zt, pbt in zip(built, Z, P_bar)]))
            dB = U_b - B
            dZ = [[zn - zo for zn, zo in zip(znt, zot)] for znt, zot in zip(Z_new, Z)]
            if (it + 1) % 90 == 0 or it == n_iter - 1:
                raw = f_err(U_b)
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
                nh = len(hist)
                Km = np.zeros((nh, nh), dtype=np.float64)
                facs = [tau * w / sigma for _, _, w, _, _, _ in built]
                for i_h in range(nh):
                    db_i, dz_i = hist[i_h][2], hist[i_h][3]
                    for j_h in range(i_h, nh):
                        db_j, dz_j = hist[j_h][2], hist[j_h][3]
                        val = float(np.einsum('ijk,ijk', db_i, db_j))
                        for ti_f, fac in enumerate(facs):
                            for mi_f in range(len(dz_i[ti_f])):
                                val += fac * float(np.sum(dz_i[ti_f][mi_f] * dz_j[ti_f][mi_f]))
                        Km[i_h, j_h] = Km[j_h, i_h] = val
                try:
                    w_a = np.linalg.solve(Km + np.eye(nh) * 1e-11 * np.trace(Km), np.ones(nh))
                    w_a /= w_a.sum()
                    if abs(w_a).max() < 150:
                        B = sum(wa * b_h for wa, (b_h, _, _, _) in zip(w_a, hist))
                        Z = [[sum(wa * z_h[ti][mi] for wa, (_, z_h, _, _) in zip(w_a, hist))
                              for mi in range(len(Z[ti]))] for ti in range(len(Z))]
                except np.linalg.LinAlgError:
                    pass

        # 100% CERTIFIED PHYSICAL DUAL AUDIT (identical to relax.py certificate!)
        n0 = cone(sym(n0))
        P_fin = proj_all(B)
        D_fin = [[zm - pm for zm, pm in zip(zt, pt)] for zt, pt in zip(Z, P_fin)]
        g = sym(T_mat - op(B) - adj_all(D_fin) - n0)
    finally:
        pool.shutdown()

    d_cg = g.copy(); p_cg = d_cg.copy(); x_cg = np.zeros_like(d_cg)
    for _ in range(420):
        ap = op(p_cg)
        denom = float((p_cg * ap).sum())
        if denom <= 0: break
        h_cg = power(d_cg) / denom
        x_cg += h_cg * p_cg
        t_cg = d_cg - h_cg * ap
        if power(t_cg) < 1e-31:
            d_cg = t_cg; break
        p_cg = t_cg + (power(t_cg) / power(d_cg)) * p_cg
        d_cg = t_cg
    F0 = F - lift_U(B + x_cg) - Dual_U @ ((g - op(x_cg)) @ Dual_U.T.reshape(9, 127, -1)).reshape(9*127, -1)

    def make_P_mat(ti):
        _, _, _, A, C, iv_maps = built[ti]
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
        M_rem = A.T @ (F - P_t) @ C
        below = 0.0
        for a_i, b_i in intervals:
            if a_i > 0:
                below += float(np.sum(M_rem[a_i*127:b_i*127, :a_i*127]**2))
        for c_val in range(40, 46):
            tail = 0.0
            for a_i, b_i in intervals:
                k_len = b_i - a_i
                sv = np.linalg.svd(M_rem[a_i*127:b_i*127, a_i*127:b_i*127], compute_uv=False)
                tail += float(np.sum(sv[k_len * c_val:]**2))
            lower_sq[c_val] += w * (base + below + tail)
    leakage = max(float(np.linalg.eigvalsh(Q[r].T @ sym(W_avg) @ Q[r])[-1]) for r in range(9))
    assert leakage < 0.0, f"leakage={leakage}"
    bounds = {c_val: float(np.sqrt(max(0.0, v))) * 1e3 for c_val, v in lower_sq.items()}
    print(f"==> CERTIFIED [{name}] (leakage={leakage:.2e} < 0): " +
          ", ".join(f"C={cv}:{bounds[cv]:.5f}mHa" for cv in range(40, 46)), flush=True)
    with open(scratch + f'\\cert_{name}.json', 'w') as f_out:
        json.dump(dict(name=name, c_target=c_target, leakage=leakage, bounds_mHa=bounds), f_out, indent=2)
    return bounds

# 7 complementary orderings from PR #710 relax.py + both staggered 2-block partitions!
ords_7 = [
    [2, 6, 5, 0, 7, 8, 1, 3, 4],
    [7, 5, 6, 4, 2, 3, 8, 1, 0],
    [7, 2, 0, 3, 8, 4, 1, 6, 5],
    [3, 2, 7, 4, 6, 5, 8, 1, 0],
    [5, 6, 2, 8, 7, 1, 0, 3, 4],
    [3, 2, 7, 5, 8, 0, 4, 1, 6],
    [4, 3, 0, 6, 8, 1, 5, 2, 7],
]
iv2a = [(0,2), (2,4), (4,6), (6,8), (8,9)]
iv2b = [(0,1), (1,3), (3,5), (5,7), (7,9)]

# 14 terms (7 orderings x 2 staggered 2-block partitions, uniform weight 1/14)
specs_14 = []
for o in ords_7:
    specs_14.append((o, iv2a, 1.0 / 14.0))
    specs_14.append((o, iv2b, 1.0 / 14.0))

print("\n=== RUN A: 7-Ordering 2-Block Staggered Multi-Block Certificate at C=44 (target: > 19.2225 mHa!) ===", flush=True)
run_and_certify("7ord_2blk_C44", specs_14, c_target=44, n_iter=360)

print("\n=== RUN B: 7-Ordering 2-Block Staggered Multi-Block Certificate at C=42 (target: > 19.623 -> 20.0 mHa!) ===", flush=True)
run_and_certify("7ord_2blk_C42", specs_14, c_target=42, n_iter=360)
print(f"\nAll done in {time.perf_counter()-t0:.1f}s", flush=True)
