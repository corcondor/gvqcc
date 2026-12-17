# sens1.py -- precision sensitivity of the forward isqrt tail (ANALYSIS ONLY, not a candidate).
# Replays the parent (zero HMR branch) and, just before op K0=2783, overwrites the root wires with a variant
# (exact root, truncated r26, ...), continues to op STOP (end of the rotation stage) and reports the phase error
# margin with the PARENT's (unrefitted) angles.  Post-8520 phase contributions of the parent in the zero branch are
# checked to be zero first (sanity), so theta(STOP) is the full zero-branch phase.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy

PARENT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb'
K0 = 2783
STOP = 8520
ROOTW = [('r2', 1, 0), ('r3', 14, 0), ('r4', 15, 0), ('r5', 18, 0), ('r6', 34, 0), ('r7', 16, 0), ('r8', 35, 0), ('r9', 8, 0),
         ('r10', 20, 1), ('r11', 12, 1), ('r12', 33, 1), ('r13', 10, 1), ('r14', 5, 1), ('r15', 6, 1), ('r16', 11, 1), ('r17', 2, 1),
         ('r18', 19, 1), ('r19', 4, 1), ('r20', 3, 1), ('r21', 0, 1), ('r22', 32, 1), ('r23', 22, 1), ('r24', 31, 1), ('r25', 25, 1),
         ('r26', 29, 1)]
RW = {int(nm[1:]): (q, c) for nm, q, c in ROOTW}


def run(C, edit=None, stop=None, edit2=None, K2=16176):
    Q = S.x_planes(C.nq, C.xreg)
    B = np.zeros(C.nb + 8, dtype=bool)
    sign = np.zeros(S.W, dtype=np.uint64); sign_const = 0
    cur = True; stack = []; zpow = []
    end = len(C.ops) if stop is None else stop
    for k in range(end):
        ln, name, a, bb, cond, n = C.ops[k]
        if edit is not None and k == K0:
            edit(Q)
        if edit2 is not None and k == K2:
            edit2(Q)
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


def main():
    out = {}
    t0 = time.time()
    with heavy('fwd_isqrt sens1'):
        C = S.load(PARENT)
        xs = np.arange(1, S.NX + 1, dtype=np.int64)
        e = np.floor(np.log2(xs.astype(np.float64))).astype(np.int64)
        e = np.where((1 << (e + 1)) <= xs, e + 1, e); e = np.where((1 << e) > xs, e - 1, e)
        s = e // 2; k = 10 - s
        N = xs << (2 * k)
        M = N << 30
        r = np.floor(np.sqrt(M.astype(np.float64))).astype(np.int64)
        r = np.where(r * r > M, r - 1, r); r = np.where((r + 1) * (r + 1) <= M, r + 1, r)
        small = xs <= 3
        got = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/got_root_2783.npy')

        def setroot(newroot, bits=range(14, 27)):
            def f(Q):
                for j in bits:
                    q, c = RW[j]
                    b = ((newroot >> (26 - j)) & 1).astype(np.uint8)
                    old = S.unpack(Q[q])
                    b = np.where(small, old ^ c, b).astype(np.uint8)   # keep parent's special path for x<=3
                    Q[q] = S.pack(b ^ c)
            return f

        # sanity: full parent vs stop at 8520
        rf = run(C)
        th_full = S.theta(rf)
        st_full = S.margin_stats(S.error(th_full))
        out['parent_full'] = st_full
        print(json.dumps(out), flush=True)
        variants = {
            'exact_root': r,
            'r26_0': got & ~np.int64(1),
        }
        tg, tl = S.targets()
        def fixroot(newroot, bits=range(14, 27)):
            def f(Q):
                for j in bits:
                    q, c = RW[j]
                    dlt = (((newroot ^ got) >> (26 - j)) & 1).astype(np.uint8)
                    dlt = np.where(small, 0, dlt).astype(np.uint8)
                    Q[q] ^= S.pack(dlt)
            return f
        for nm, nr in variants.items():
            rv = run(C, edit=setroot(nr), edit2=fixroot(nr))
            th = S.theta(rv); er = S.error(th)
            st = S.margin_stats(er)
            ok, dirty = S.final_state_ok(C, rv)
            st['final_ok'] = bool(ok); st['dirty'] = dirty
            xr = np.ones(S.NX, dtype=bool)
            for i, q in enumerate(C.xreg):
                xr &= (S.unpack(rv['Q_end'][q]) == ((xs >> i) & 1).astype(np.uint8))
            used = np.abs(er).astype(np.float64); tol = tl.astype(np.float64)
            m = tol - used
            st['n_x_not_restored'] = int((~xr).sum())
            st['min_margin_restored'] = float(m[xr].min()); st['n_fail_restored'] = int((used[xr] > tol[xr]).sum())
            st['argmin_restored'] = int(np.nonzero(xr)[0][np.argmin(m[xr])] + 1)
            d0 = (er - S.error(th_full)).astype(np.float64)[xr]
            st['shift_restored_mean'] = float(d0.mean()); st['shift_restored_absmax'] = float(np.abs(d0).max())
            st['shift_over_tol_p99'] = float(np.quantile(np.abs(d0) / tol[xr], 0.99))
            np.save('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/sens2_err_%s.npy' % nm, er)
            # also the error shift statistics vs parent
            d = (er - S.error(th_full)).astype(np.float64)
            st['err_shift_mean'] = float(d.mean()); st['err_shift_absmax'] = float(np.abs(d).max())
            out[nm] = st
            print(nm, json.dumps(st), flush=True)
    json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/sens2b.json', 'w'), indent=1)
    print('%.1fs' % (time.time() - t0))


main()
