# lp1.py -- angle refit (LP, cutting planes) for root-tail variants of the parent (ANALYSIS ONLY, not a candidate).
# For a variant, the zero-branch phase is theta(x) = sum_z n_z b_z(x) + fixed(x); all executed Z_POW angles n_z are
# re-optimised (continuous shift d_z, units 2^-64 turn) to maximise min_x (tol(x) - |err(x)|).
# Variants are emulated exactly as in sens2.py: root wires r14..r26 overwritten before op 2783 and the difference
# XORed back at mirror op 16176 (where the same wires hold the same root planes), so the mirror stays the parent's.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy
from scipy.optimize import linprog

PARENT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb'
OUT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/'
K0, K2 = 2783, 16176
ROOTW = [('r14', 5, 1), ('r15', 6, 1), ('r16', 11, 1), ('r17', 2, 1), ('r18', 19, 1), ('r19', 4, 1), ('r20', 3, 1),
         ('r21', 0, 1), ('r22', 32, 1), ('r23', 22, 1), ('r24', 31, 1), ('r25', 25, 1), ('r26', 29, 1)]
RW = {int(nm[1:]): (q, c) for nm, q, c in ROOTW}


def run(C, edit=None, edit2=None):
    Q = S.x_planes(C.nq, C.xreg)
    B = np.zeros(C.nb + 8, dtype=bool)
    sign = np.zeros(S.W, dtype=np.uint64); sign_const = 0
    cur = True; stack = []; zpow = []
    for k in range(len(C.ops)):
        ln, name, a, bb, cond, n = C.ops[k]
        if edit is not None and k == K0: edit(Q)
        if edit2 is not None and k == K2: edit2(Q)
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        if not (cur and (cond < 0 or B[cond])):
            continue
        if name == 'X': Q[a[0]] ^= S.ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
        elif name == 'CCZ': sign ^= Q[a[0]] & Q[a[1]] & Q[a[2]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name == 'Z': sign ^= Q[a[0]]
        elif name == 'CZ': sign ^= Q[a[0]] & Q[a[1]]
        elif name == 'NEG': sign_const ^= 1
        elif name in ('HMR', 'R'):
            Q[a[0]] = 0
            if name == 'HMR': B[bb[0]] = False
        elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
        elif name == 'BIT_STORE0': B[bb[0]] = False
        elif name == 'BIT_STORE1': B[bb[0]] = True
        elif name == 'Z_POW': zpow.append((k, a[0], n, Q[a[0]].copy()))
        else: raise RuntimeError(name)
    return dict(Q_end=Q, sign=sign, sign_const=sign_const, zpow=zpow)


def refit(err0, planes, tol, mask, iters=40, batch=3000, verbose=True):
    """maximise m s.t. |err0 + P d| <= tol - m on all masked x.  planes: list of uint8 arrays.  Returns (m, d, err)."""
    idx_all = np.nonzero(mask)[0]
    nz = len(planes)
    e0 = err0.astype(np.float64); tl = tol.astype(np.float64)
    marg = tl - np.abs(e0)
    act = list(idx_all[np.argsort(marg[idx_all])[:batch]])
    d = np.zeros(nz); best = None
    for it in range(iters):
        A = np.array(act)
        Pm = np.stack([planes[z][A].astype(np.float64) for z in range(nz)], axis=1)
        # variables: d (nz), m ; minimise -m
        # e0 + P d <= tl - m   ->  P d + m <= tl - e0
        # -(e0 + P d) <= tl - m -> -P d + m <= tl + e0
        Aub = np.vstack([np.hstack([Pm, np.ones((len(A), 1))]), np.hstack([-Pm, np.ones((len(A), 1))])])
        bub = np.concatenate([tl[A] - e0[A], tl[A] + e0[A]])
        sc = 1e9
        res = linprog(np.r_[np.zeros(nz), -1.0], A_ub=Aub, b_ub=bub / sc, bounds=[(None, None)] * (nz + 1), method='highs')
        if res.status != 0:
            print('LP status', res.status, res.message); break
        d = res.x[:nz] * sc; m_lp = res.x[nz] * sc
        err = e0.copy()
        for z in range(nz):
            if d[z] != 0: err += d[z] * planes[z]
        mfull = tl - np.abs(err)
        mm = float(mfull[idx_all].min())
        if verbose: print('  iter %d: active %d, LP m %.4e, full-domain m %.4e' % (it, len(act), m_lp, mm), flush=True)
        best = (mm, d.copy(), err)
        if mm >= m_lp - max(1.0, 1e-6 * abs(m_lp)):
            break
        viol = idx_all[np.argsort(mfull[idx_all])[:batch]]
        s = set(act); new = [i for i in viol if i not in s]
        if not new: break
        act.extend(new)
    return best


def main():
    variants = sys.argv[1:] or ['parent', 'exact_root', 'r26_0']
    out = {}
    t0 = time.time()
    with heavy('fwd_isqrt lp1'):
        C = S.load(PARENT)
        tg, tl = S.targets()
        xs = np.arange(1, S.NX + 1, dtype=np.int64)
        e = np.floor(np.log2(xs.astype(np.float64))).astype(np.int64)
        e = np.where((1 << (e + 1)) <= xs, e + 1, e); e = np.where((1 << e) > xs, e - 1, e)
        k = 10 - e // 2
        N = xs << (2 * k)
        M = N << 30
        r = np.floor(np.sqrt(M.astype(np.float64))).astype(np.int64)
        r = np.where(r * r > M, r - 1, r); r = np.where((r + 1) * (r + 1) <= M, r + 1, r)
        small = xs <= 3
        got = np.load(OUT + 'got_root_2783.npy')
        dd = got - r
        roots = {'parent': None, 'exact_root': r, 'r26_0': got & ~np.int64(1), 'r26_1': got | np.int64(1),
                 'clip2': r + np.clip(dd, -1, 1), 'fix_neg': np.where(dd < 0, r, got), 'fix_pos': np.where(dd > 0, r, got)}

        def setroot(newroot):
            def f(Q):
                for j in range(14, 27):
                    q, c = RW[j]
                    b = ((newroot >> (26 - j)) & 1).astype(np.uint8)
                    old = S.unpack(Q[q])
                    b = np.where(small, old ^ c, b).astype(np.uint8)
                    Q[q] = S.pack(b ^ c)
            return f

        def fixroot(newroot):
            def f(Q):
                for j in range(14, 27):
                    q, c = RW[j]
                    dl = (((newroot ^ got) >> (26 - j)) & 1).astype(np.uint8)
                    Q[q] ^= S.pack(np.where(small, 0, dl).astype(np.uint8))
            return f

        for nm in variants:
            nr = roots[nm]
            rv = run(C) if nr is None else run(C, edit=setroot(nr), edit2=fixroot(nr))
            th = S.theta(rv); er = S.error(th)
            xr = np.ones(S.NX, dtype=bool)
            for i, q in enumerate(C.xreg):
                xr &= (S.unpack(rv['Q_end'][q]) == ((xs >> i) & 1).astype(np.uint8))
            planes = [S.unpack(pl) for (_, _, _, pl) in rv['zpow']]
            zops = [kk for (kk, _, _, _) in rv['zpow']]
            del rv
            m0 = float((tl.astype(np.float64) - np.abs(er.astype(np.float64)))[xr].min())
            print(nm, 'Z_POW executed', len(planes), 'x restored', int(xr.sum()), 'unrefit min margin (restored x) %.6e' % m0, flush=True)
            best = refit(er, planes, tl, xr)
            mm, d, err = best
            res = dict(n_zpow=len(planes), zpow_ops=zops, n_not_restored=int((~xr).sum()), unrefit_min_margin=m0,
                       refit_min_margin=mm, refit_vs_parent=mm / 58803291.0, max_abs_shift=float(np.abs(d).max()))
            out[nm] = res
            print(nm, json.dumps({k_: v for k_, v in res.items() if k_ != 'zpow_ops'}), flush=True)
            del planes, err
    json.dump(out, open(OUT + 'lp1_%s.json' % '_'.join(variants), 'w'), indent=1)
    print('%.1fs' % (time.time() - t0))


main()
