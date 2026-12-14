# "Dead digit" test: force one wire to 0 during the rotation stage (simulating that its arithmetic row is removed),
# recompute all 33 rotation features and refit the angles by LP.  Positive margin => that wire's producing row could
# be deleted (forward + mirror) if nothing else consumes it.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
from scipy.optimize import linprog
C = S.load('parent.kmb'); ops = C.ops
tg, tl = S.targets()
T0, T1 = 7436, 8520
tol = tl.astype(np.float64)
def stage(Q):
    """run ops T0..T1 (zero outcomes) on a copy; return list of (k, plane) for general rotations and the sign plane + const"""
    Q = Q.copy(); B = {}; sign = np.zeros(S.W, np.uint64); sc = 0; cur = True; stack = []
    rots = []
    for k in range(T0, T1):
        ln, name, a, bb, cond, n = ops[k]
        if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and B.get(cond, False); continue
        if name == 'POP_CONDITION': cur = stack.pop(); continue
        if not (cur and (cond < 0 or B.get(cond, False))): continue
        if name == 'X': Q[a[0]] ^= S.ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
        elif name == 'CCZ': sign ^= Q[a[0]] & Q[a[1]] & Q[a[2]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP': Q[[a[0], a[1]]] = Q[[a[1], a[0]]]
        elif name == 'Z': sign ^= Q[a[0]]
        elif name == 'CZ': sign ^= Q[a[0]] & Q[a[1]]
        elif name == 'NEG': sc ^= 1
        elif name in ('HMR', 'R'):
            Q[a[0]] = 0
            if name == 'HMR': B[bb[0]] = False
        elif name == 'BIT_INVERT': B[bb[0]] = not B.get(bb[0], False)
        elif name == 'BIT_STORE0': B[bb[0]] = False
        elif name == 'BIT_STORE1': B[bb[0]] = True
        elif name == 'Z_POW': rots.append((k, n, Q[a[0]].copy()))
    return rots, sign, sc, Q
with heavy('zerowire'):
    r = S.replay(C, snap_ops=[T0, T1])
    th = S.theta(r); err = S.error(th)
    Q0 = r['snaps'][T0]; Q1 = r['snaps'][T1]
    del r
rots0, sign0, sc0, Qend = stage(Q0)
assert all(np.array_equal(Qend[q], Q1[q]) for q in range(C.nq))
gen = [i for i, (k, n, pl) in enumerate(rots0) if Fraction(n, 1 << 127) % Fraction(1, 4) != 0]
assert len(gen) == 33 and len(rots0) == 33
TH = np.array([(rots0[i][1] % (1 << 128)) / float(1 << 64) for i in gen])
F0 = np.stack([S.unpack(rots0[i][2]).astype(np.uint8) for i in gen])
e0 = err.astype(np.float64)
def wrap(v): return (v + 2.0 ** 63) % (2.0 ** 64) - 2.0 ** 63
def lp(e_start, F):
    m = tol - np.abs(e_start)
    act = set(np.argsort(m)[:5000].tolist())
    best = None
    for it in range(40):
        idx = np.array(sorted(act))
        A = F[:, idx].T.astype(np.float64)
        ones = np.ones((len(idx), 1))
        Aub = np.vstack([np.hstack([A, ones]), np.hstack([-A, ones])])
        bub = np.concatenate([tol[idx] - e_start[idx], tol[idx] + e_start[idx]])
        c = np.zeros(F.shape[0] + 1); c[-1] = -1
        res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(-2e18, 2e18)] * F.shape[0] + [(None, None)], method='highs')
        if res.status != 0: return None
        d = res.x[:-1]; ts = res.x[-1]
        e1 = e_start + np.einsum('k,kx->x', d, F, dtype=np.float64)
        m1 = tol - np.abs(e1)
        worst = np.argsort(m1)[:4000]
        new = [int(i) for i in worst if int(i) not in act and m1[i] < ts - 1]
        best = (ts, float(m1.min()))
        if not new: break
        act |= set(new)
    return best
print('sanity (no change):', lp(e0, F0))
res = {}
for w in range(C.nq):
    Qm = Q0.copy(); Qm[w] = 0
    rots, sign, sc, _ = stage(Qm)
    Fm = np.stack([S.unpack(rots[i][2]).astype(np.uint8) for i in gen])
    # start error: same angles, new features, new sign
    ds = (S.unpack(sign).astype(np.float64) - S.unpack(sign0).astype(np.float64)) * 2.0 ** 63 + (sc - sc0) * 2.0 ** 63
    e_start = wrap(e0 + ((Fm.astype(np.float64) - F0.astype(np.float64)).T @ TH) + ds)
    b = lp(e_start, Fm)
    nchg = int((Fm != F0).any(axis=1).sum())
    res[w] = dict(features_changed=nchg, lp=b)
    print('q%-2d forced 0: features changed %2d  LP min margin %s' % (w, nchg, 'infeasible' if b is None else '%.4e' % b[1]), flush=True)
json.dump({str(k): v for k, v in res.items()}, open('lp/zerowire.json', 'w'), indent=1)
