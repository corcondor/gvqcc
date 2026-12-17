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



import copy
FROOT = [('r2', 1, 0), ('r3', 14, 0), ('r4', 15, 0), ('r5', 18, 0), ('r6', 34, 0), ('r7', 16, 0), ('r8', 35, 0), ('r9', 8, 0),
         ('r10', 20, 1), ('r11', 12, 1), ('r12', 33, 1), ('r13', 10, 1)] + ROOTW


def fwd_run(C, Q, a, b, skip=()):
    """bit-sliced forward ops a..b (zero branch; conditional ops skipped; HMR -> 0); ops in skip are deleted"""
    Q = Q.copy(); cur = True; stack = []
    for k in range(a, b):
        ln, name, qa, bb, cond, n = C.ops[k]
        if name == 'PUSH_CONDITION': stack.append(cur); cur = False; continue
        if name == 'POP_CONDITION': cur = stack.pop(); continue
        if not cur or cond >= 0 or k in skip: continue
        if name == 'X': Q[qa[0]] ^= S.ALL
        elif name == 'CX': Q[qa[1]] ^= Q[qa[0]]
        elif name == 'CCX': Q[qa[2]] ^= Q[qa[0]] & Q[qa[1]]
        elif name == 'CSWAP':
            d = (Q[qa[1]] ^ Q[qa[2]]) & Q[qa[0]]; Q[qa[1]] ^= d; Q[qa[2]] ^= d
        elif name == 'SWAP':
            t = Q[qa[0]].copy(); Q[qa[0]] = Q[qa[1]]; Q[qa[1]] = t
        elif name in ('HMR', 'R'): Q[qa[0]] = 0
        elif name in ('Z', 'CZ', 'CCZ', 'Z_POW', 'NEG', 'BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1'): pass
        else: raise RuntimeError(name)
    return Q


def main():
    dels = [int(a) for a in sys.argv[1:]]
    out = {}
    t0 = time.time()
    with heavy('fwd_isqrt lp2'):
        C = S.load(PARENT)
        tg, tl = S.targets()
        xs = np.arange(1, S.NX + 1, dtype=np.int64)
        small = xs <= 3
        got = np.load(OUT + 'got_root_2783.npy')
        r0 = S.replay(C, outcomes=None, snap_ops=[1789, 2783])
        Q1789 = r0['snaps'][1789]; Q2783 = r0['snaps'][2783]
        del r0
        Qchk = fwd_run(C, Q1789, 1789, 2783)
        assert np.array_equal(Qchk, Q2783), 'forward re-run mismatch'
        def rootof(Q):
            v = np.full(S.NX, 1 << 25, dtype=np.int64)
            for nm, q, c in FROOT:
                v |= ((S.unpack(Q[q]) ^ c).astype(np.int64) << (26 - int(nm[1:])))
            return v
        assert np.array_equal(np.where(small, got, rootof(Q2783)), got)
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
        for kd in dels:
            Qv = fwd_run(C, Q1789, 1789, 2783, skip={kd})
            nr = rootof(Qv)
            nonroot_dirty = [q for q in range(C.nq) if q not in [w for _, w, _ in FROOT] and not np.array_equal(Qv[q], Q2783[q])]
            dd = (nr - got)[~small]
            rv = run(C, edit=setroot(nr), edit2=fixroot(nr))
            th = S.theta(rv); er = S.error(th)
            xr = np.ones(S.NX, dtype=bool)
            for i, q in enumerate(C.xreg):
                xr &= (S.unpack(rv['Q_end'][q]) == ((xs >> i) & 1).astype(np.uint8))
            planes = [S.unpack(pl) for (_, _, _, pl) in rv['zpow']]
            del rv
            mm, d, err = refit(er, planes, tl, xr, verbose=False)
            res = dict(op=kd, opname=C.lines[C.ops[kd][0]].strip() if isinstance(C.ops[kd][0], int) and C.ops[kd][0] < len(C.lines) else str(C.ops[kd][1:3]),
                       n_root_changed=int((dd != 0).sum()), root_diff_range=[int(dd.min()), int(dd.max())], nonroot_dirty=nonroot_dirty,
                       n_not_restored=int((~xr).sum()), refit_min_margin=mm, refit_vs_parent=mm / 58803291.0)
            out[kd] = res
            print(json.dumps(res), flush=True)
            del planes, err
    json.dump(out, open(OUT + 'lp2_%s.json' % ('_'.join(map(str, dels[:3])) + ('_n%d' % len(dels))), 'w'), indent=1)
    print('%.1fs' % (time.time() - t0))


main()
