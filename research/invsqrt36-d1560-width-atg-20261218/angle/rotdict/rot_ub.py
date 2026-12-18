"""Rigorous closure of single-plane rotation rewiring by SUBSET RELAXATION.
For every configuration (A: add a 34th rotation; S_j: replace rotation j; D2: replace rotations 16 and 25 by one)
and every deterministic wire value c in the circuit, solve the angle LP (all kept angles + the new angle free)
on a subset X_s of inputs: support of the configuration's own dual certificate + the NCRIT inputs with the smallest
slack at its optimum.  An LP over a subset can only be LARGER than over all inputs, so UB(c) < need closes c exactly.
Planes with zero reduced cost (rot_dual.json) are already closed (optimum unchanged) and are skipped.
needs: S_j: > 58,803,291 (beat the current margin with 33 rotations); D2: >= 18.2M (32 rotations); A: >= 172M.
Warm-started HiGHS (scipy's bundled _Highs): the config LP is solved once, then each plane is one added column,
re-solved from the previous basis, and deleted again.
Usage: python -X utf8 -I angle/rotdict/rot_ub.py
"""
import sys, os, json, time, hashlib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from scipy.optimize import linprog
from scipy import sparse
from heavy import heavy
from scipy.optimize._highspy import _core as hc

KMB = 'C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
B0 = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/binding'
OUT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/rotdict'
NCRIT = 3000
D = json.load(open(OUT + '/rot_dual.json'))
th = np.load(B0 + '/th.npy'); P = np.load(B0 + '/rot_planes.npy')
z = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/linearity/angle_basis.npz', allow_pickle=True)
tg, tl = S.targets()
err0 = (th - tg).view(np.int64).astype(np.float64); del th
tol = tl.astype(np.float64)
M = 1 << 128
ang = np.array([((int(a) - M) if int(a) >= M // 2 else int(a)) / 2 ** 64 for a in z['col_n_angle']])
NR = P.shape[0]
need = {k: 58803291.0 for k in D['summary']}; need['A'] = 172e6; need['D2'] = 18.2e6
bits = [S.unpack(P[j]) for j in range(NR)]

with heavy('rotub'):
    t0 = time.time()
    sub = {}
    for name, sm in D['summary'].items():
        removed = sm['removed']; kept = [j for j in range(NR) if j not in removed]
        e0 = err0.copy()
        for j in removed:
            e0 -= ang[j] * bits[j]
        # slack at the configuration's optimum: refit on its own certificate support is not enough, so re-solve on the
        # 6000 most critical inputs (same procedure as rot_dual) and take the NCRIT smallest-slack inputs over ALL x.
        xs = np.argsort(tol - np.abs(e0))[:6000]
        for it in range(60):
            Bm = np.stack([bits[j][xs] for j in kept], axis=1).astype(np.float64); n = len(xs)
            A = sparse.vstack([sparse.hstack([sparse.csr_matrix(Bm), np.ones((n, 1))]),
                               sparse.hstack([sparse.csr_matrix(-Bm), np.ones((n, 1))])], format='csr')
            r = linprog(np.r_[np.zeros(len(kept)), -1.0], A_ub=A, b_ub=np.r_[tol[xs] - e0[xs], tol[xs] + e0[xs]],
                        bounds=[(-4e12, 4e12)] * len(kept) + [(None, None)], method='highs')
            d = r.x[:-1]; m_sub = -r.fun
            acc = e0.copy()
            for i, j in enumerate(kept):
                acc += d[i] * bits[j]
            sl = tol - np.abs(acc)
            viol = np.flatnonzero(sl < m_sub - 1.0)
            if len(viol) == 0:
                break
            xs = np.union1d(xs, viol[np.argsort(sl[viol])[:6000]])
        crit = np.argpartition(sl, NCRIT)[:NCRIT]
        xsub = np.union1d(crit, np.array(D['cert'][name]['xi'], dtype=np.int64))
        sub[name] = dict(xsub=xsub, kept=kept, e=e0[xsub], t=tol[xsub],
                         K=np.stack([bits[j][xsub] for j in kept], axis=1).astype(np.float64), m_check=float(m_sub))
        print('%-4s subset %d inputs, optimum %.1f (cert %.1f)  %.0fs' % (name, len(xsub), m_sub, D['cert'][name]['m'], time.time() - t0), flush=True)
    del bits
    U = np.array(sorted(set(int(x) for s in sub.values() for x in s['xsub'])), dtype=np.int64)
    pos = {int(x): i for i, x in enumerate(U)}
    for s in sub.values():
        s['idx'] = np.array([pos[int(x)] for x in s['xsub']])
    wU = U >> 6; bU = (U & 63).astype(np.uint64)
    C = S.load(KMB)
    depth = np.zeros(len(C.ops), dtype=np.int32); dd = 0
    for i, o in enumerate(C.ops):
        if o[1] == 'PUSH_CONDITION': dd += 1
        elif o[1] == 'POP_CONDITION': dd -= 1
        depth[i] = dd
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
                    VAL[(k, q)] = np.packbits(((Q[q][wU] >> bU) & np.uint64(1)).astype(np.uint8))
        if bname == 'zero':
            Q0 = S.x_planes(C.nq, C.xreg)
            for q in C.xreg:
                F[(-1, q)] = hashlib.blake2b(Q0[q][fpw].tobytes(), digest_size=8).digest()
                VAL[(-1, q)] = np.packbits(((Q0[q][wU] >> bU) & np.uint64(1)).astype(np.uint8))
            del Q0
        S.replay(C, outc, hook=hook)
        FP[bname] = F
        print('branch %s replayed  %.0fs' % (bname, time.time() - t0), flush=True)
    det = [key for key, f in FP['zero'].items() if FP['ones'].get(key) == f and FP['s7'].get(key) == f
           and (key[0] < 0 or (depth[key[0]] == 0 and C.ops[key[0]][4] < 0))]
    uniq = {}
    for key in sorted(det):
        uniq.setdefault(FP['zero'][key], key)
    keys = list(uniq.values())
    print('distinct deterministic planes:', len(keys), flush=True)
    result = {}
    for name, s in sub.items():
        cert = D['cert'][name]
        w = np.array(cert['lam']) * np.array(cert['sg'])
        cidx = np.array([pos[int(x)] for x in cert['xi']])
        n = len(s['xsub']); kept = s['kept']; nk = len(kept)
        h = hc._Highs(); h.setOptionValue('output_flag', False); INF = h.getInfinity()
        lp = hc.HighsLp(); lp.num_col_ = nk + 1; lp.num_row_ = 2 * n
        lp.col_cost_ = np.r_[np.zeros(nk), -1.0]; lp.col_lower_ = np.r_[np.full(nk, -4e12), -INF]; lp.col_upper_ = np.r_[np.full(nk, 4e12), INF]
        lp.row_lower_ = np.full(2 * n, -INF); lp.row_upper_ = np.r_[s['t'] - s['e'], s['t'] + s['e']]
        Am = sparse.vstack([sparse.hstack([sparse.csr_matrix(s['K']), np.ones((n, 1))]),
                            sparse.hstack([sparse.csr_matrix(-s['K']), np.ones((n, 1))])], format='csc')
        Am.sort_indices()
        mat = hc.HighsSparseMatrix(); mat.format_ = hc.MatrixFormat.kColwise
        mat.start_ = Am.indptr.astype(np.int32); mat.index_ = Am.indices.astype(np.int32); mat.value_ = Am.data.astype(np.float64)
        mat.num_col_ = nk + 1; mat.num_row_ = 2 * n
        lp.a_matrix_ = mat
        h.passModel(lp); h.run()
        base = -h.getObjectiveValue()
        print('   %s base subset LP %.1f (status %s)' % (name, base, h.getModelStatus()), flush=True)
        cache = {}
        over = []; n_zero_rc = 0; n_lp = 0; best = (-1e30, None)
        for key in keys:
            v = np.unpackbits(VAL[key])[:len(U)]
            if abs(float(np.dot(w, v[cidx]))) <= 1e-9:
                n_zero_rc += 1; continue
            col = v[s['idx']].astype(np.float64)
            hk = col.tobytes()
            if hk in cache:
                ub = cache[hk]
            else:
                on = np.flatnonzero(col > 0.5).astype(np.int32)
                idx_rows = np.r_[on, on + n].astype(np.int32); vals = np.r_[np.ones(len(on)), -np.ones(len(on))]
                h.addCol(0.0, -4e12, 4e12, len(idx_rows), idx_rows, vals)
                h.run()
                st = h.getModelStatus()
                ub = -h.getObjectiveValue() if st == hc.HighsModelStatus.kOptimal else float('inf')
                h.deleteCols(1, np.array([nk + 1], dtype=np.int32))
                cache[hk] = ub; n_lp += 1
            if ub > best[0]:
                best = (ub, key)
            if ub >= need[name]:
                over.append((ub, key[0], key[1]))
        over.sort(reverse=True)
        result[name] = dict(need=need[name], m_star=cert['m'], n_planes=len(keys), n_zero_reduced_cost=n_zero_rc, n_lp=n_lp,
                            best_ub=best[0], best_pos=list(best[1]) if best[1] else None, n_over_need=len(over),
                            over=[dict(ub=t[0], op=t[1], q=t[2]) for t in over[:200]])
        print('%-4s need %.4g: zero-rc %d, LPs %d, best UB %.4g at %s, planes with UB >= need: %d  %.0fs' % (
            name, need[name], n_zero_rc, n_lp, best[0], best[1], len(over), time.time() - t0), flush=True)
        json.dump(dict(ncrit=NCRIT, result=result), open(OUT + '/rot_ub.json', 'w'), indent=1)
print('done')
