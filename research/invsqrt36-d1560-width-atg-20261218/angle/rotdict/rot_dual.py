"""Exact closure of rotation REWIRING by LP duality.
For each configuration (A: all 33 planes; S_j: plane j removed; D2: planes 16 and 25 removed) solve the angle LP to
the exact all-input optimum m* and take its dual certificate: lambda_x >= 0 (sum 1) and sign s_x on the binding
inputs with sum_x lambda_x s_x b_j(x) = 0 for every kept plane j.  For ANY additional plane c (any wire value at any
point of the circuit), the reduced cost rho(c) = sum_x lambda_x s_x c(x).  If rho(c) = 0 the same certificate stays
feasible for the enlarged LP, so adding c (with any angle, all other angles refit) gives EXACTLY m* again - c is
useless as an extra or replacement rotation.  Only planes with rho != 0 can help; those get the full LP.
Usage: python -X utf8 -I angle/rotdict/rot_dual.py
"""
import sys, os, json, time, math, hashlib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from scipy.optimize import linprog
from scipy import sparse
from heavy import heavy

KMB = 'C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
B0 = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/binding'
OUT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/rotdict'
th = np.load(B0 + '/th.npy'); P = np.load(B0 + '/rot_planes.npy')
z = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/linearity/angle_basis.npz', allow_pickle=True)
tg, tl = S.targets()
err0 = (th - tg).view(np.int64).astype(np.float64); del th
tol = tl.astype(np.float64)
M = 1 << 128
ang = np.array([((int(a) - M) if int(a) >= M // 2 else int(a)) / 2 ** 64 for a in z['col_n_angle']])
NR = P.shape[0]
order = [int(j) for j in np.argsort(np.abs(ang))]
CONFIGS = {'A': []}
for j in order[:6]:
    CONFIGS['S%d' % j] = [j]
CONFIGS['D2'] = [order[0], order[1]]
bits = [S.unpack(P[j]) for j in range(NR)]


def lp_opt(removed):
    kept = [j for j in range(NR) if j not in removed]
    e0 = err0.copy()
    for j in removed:
        e0 -= ang[j] * bits[j]
    xs = np.argsort(tol - np.abs(e0))[:6000]
    for it in range(60):
        Bm = np.stack([bits[j][xs] for j in kept], axis=1).astype(np.float64)
        n = len(xs)
        A = sparse.vstack([sparse.hstack([sparse.csr_matrix(Bm), np.ones((n, 1))]),
                           sparse.hstack([sparse.csr_matrix(-Bm), np.ones((n, 1))])], format='csr')
        rhs = np.concatenate([tol[xs] - e0[xs], tol[xs] + e0[xs]])
        c = np.zeros(len(kept) + 1); c[-1] = -1.0
        r = linprog(c, A_ub=A, b_ub=rhs, bounds=[(-4e12, 4e12)] * len(kept) + [(None, None)], method='highs')
        assert r.success, r.message
        d = r.x[:-1]; m_sub = -r.fun
        acc = e0.copy()
        for i, j in enumerate(kept):
            acc += d[i] * bits[j]
        sl = tol - np.abs(acc)
        viol = np.flatnonzero(sl < m_sub - 1.0)
        if len(viol) == 0:
            lam = -np.asarray(r.ineqlin.marginals)
            sup = np.flatnonzero(lam > 1e-12)
            xi = np.concatenate([xs, xs])[sup]; sg = np.where(sup < n, 1.0, -1.0); lv = lam[sup]
            # certificate checks: sum lambda = 1, orthogonal to every kept plane, all |bounds| inactive
            chk = [abs(float(np.sum(lv * sg * bits[j][xi]))) for j in kept]
            return dict(m=float(m_sub), xi=xi.tolist(), sg=sg.tolist(), lam=lv.tolist(), sum_lam=float(lv.sum()),
                        max_orth=max(chk), n_set=int(n), max_abs_angle=float(np.abs(d).max()))
        xs = np.union1d(xs, viol[np.argsort(sl[viol])[:6000]])
    raise RuntimeError('no convergence')


with heavy('rotdual'):
    t0 = time.time()
    cert = {}
    for name, rem in CONFIGS.items():
        cert[name] = lp_opt(rem)
        cc = cert[name]
        print('%-4s m* %.6f  support %d  sum_lam %.12f  max|orth| %.2e  max|delta angle| %.3g  %.0fs' % (
            name, cc['m'], len(cc['xi']), cc['sum_lam'], cc['max_orth'], cc['max_abs_angle'], time.time() - t0), flush=True)
    U = np.array(sorted(set(x for cc in cert.values() for x in cc['xi'])), dtype=np.int64)
    pos = {int(x): i for i, x in enumerate(U)}
    wU = U >> 6; bU = (U & 63).astype(np.uint64)
    del bits
    C = S.load(KMB)
    depth = np.zeros(len(C.ops), dtype=np.int32); d = 0
    for i, o in enumerate(C.ops):
        if o[1] == 'PUSH_CONDITION': d += 1
        elif o[1] == 'POP_CONDITION': d -= 1
        depth[i] = d
    rng = np.random.default_rng(1218)
    fpw = np.unique(np.concatenate([np.arange(16), rng.choice(S.W - 1, 240, replace=False)]))
    branches = {'zero': None, 'ones': S.rand_outcomes(C, seed=0, p=1.0), 's7': S.rand_outcomes(C, seed=7)}
    FP = {}; VAL = {}
    for bname, outc in branches.items():
        F = {}

        def hook(k, qs, Q, F=F, bname=bname):
            for q in qs:
                F[(k, q)] = hashlib.blake2b(Q[q][fpw].tobytes(), digest_size=8).digest()
                if bname == 'zero':
                    VAL[(k, q)] = ((Q[q][wU] >> bU) & np.uint64(1)).astype(np.uint8)
        if bname == 'zero':
            Q0 = S.x_planes(C.nq, C.xreg)
            for q in C.xreg:
                F[(-1, q)] = hashlib.blake2b(Q0[q][fpw].tobytes(), digest_size=8).digest()
                VAL[(-1, q)] = ((Q0[q][wU] >> bU) & np.uint64(1)).astype(np.uint8)
            del Q0
        S.replay(C, outc, hook=hook)
        FP[bname] = F
        print('branch %s replayed, %d positions, %.0fs' % (bname, len(F), time.time() - t0), flush=True)
    det = [key for key, f in FP['zero'].items() if FP['ones'].get(key) == f and FP['s7'].get(key) == f
           and (key[0] < 0 or (depth[key[0]] == 0 and C.ops[key[0]][4] < 0))]
    uniq = {}
    for key in sorted(det):
        uniq.setdefault(FP['zero'][key], key)
    print('deterministic top-level positions %d, distinct planes %d' % (len(det), len(uniq)))
    summary = {}
    for name, cc in cert.items():
        idx = np.array([pos[x] for x in cc['xi']]); w = np.array(cc['lam']) * np.array(cc['sg'])
        nz = []
        for f, key in uniq.items():
            rho = float(np.dot(w, VAL[key][idx]))
            if abs(rho) > 1e-9:
                nz.append((abs(rho), key[0], key[1]))
        nz.sort(reverse=True)
        summary[name] = dict(m_star=cc['m'], removed=CONFIGS[name], support=len(cc['xi']), n_planes=len(uniq),
                             n_rho_nonzero=len(nz), rho_nonzero=[dict(rho=t[0], op=t[1], q=t[2]) for t in nz[:300]])
        print('%-4s m* %.1f: planes with nonzero reduced cost %d of %d  top %s' % (
            name, cc['m'], len(nz), len(uniq), [(round(t[0], 4), t[1], t[2]) for t in nz[:5]]), flush=True)
    json.dump(dict(cert=cert, summary=summary, sec=round(time.time() - t0, 1)), open(OUT + '/rot_dual.json', 'w'))
print('done')
