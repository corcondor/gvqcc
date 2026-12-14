# Rigorous drop-one-rotation test on the 1,420.5 parent: remove rotation j, re-optimise the remaining 32 angles and a
# free global constant by max-min-margin LP over all 3,133,452 inputs (cutting planes).  Positive margin would mean
# rotation j can go (about -7.2 paid-eq, minus the margin loss).  (The 12/12 ledger proved this for parent f5d4cad3;
# this re-checks it on the current parent.)
import sys, json, time, math
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tools')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
from scipy.optimize import linprog

C = S.load('parent.kmb')
tg, tl = S.targets(); tol = tl.astype(np.float64)
with heavy('droprot'):
    r = S.replay(C)
    rot = [i for i, (k, q, n, pl) in enumerate(r['zpow']) if Fraction(n, 1 << 127) % Fraction(1, 4) != 0]
    F = np.stack([S.unpack(r['zpow'][i][3]).astype(np.uint8) for i in rot])
    ops_of = [r['zpow'][i][0] for i in rot]
    e_full = S.error(S.theta(r)).astype(np.float64)
    m0 = tol - np.abs(e_full)
    print('parent min margin %.6g' % m0.min(), flush=True)
    E0 = {}
    for jj, i in enumerate(rot):
        rj = dict(r); rj['zpow'] = [z for t, z in enumerate(r['zpow']) if t != i]
        E0[jj] = S.error(S.theta(rj)).astype(np.float32)
    del r
nR = len(rot); SC = 1e6; ONES = np.ones(S.NX, np.uint8)
out = []
order = np.argsort(m0)
for jj in range(nR):
    e0 = E0[jj].astype(np.float64)
    keep = [k for k in range(nR) if k != jj]
    m_drop = tol - np.abs(e0)
    act = set(order[:3000].tolist()) | set(np.argsort(m_drop)[:3000].tolist())
    best = None; t0 = time.time()
    for it in range(30):
        idx = np.array(sorted(act))
        A = np.hstack([F[keep][:, idx].T.astype(np.float64), np.ones((len(idx), 1))])
        Aub = np.vstack([np.hstack([A, np.ones((len(idx), 1))]), np.hstack([-A, np.ones((len(idx), 1))])])
        bub = np.concatenate([tol[idx] - e0[idx], tol[idx] + e0[idx]]) / SC
        nv = len(keep) + 1
        cvec = np.zeros(nv + 1); cvec[-1] = -1
        bounds = [(-1e13 / SC, 1e13 / SC)] * nv + [(None, 2e12 / SC)]
        res = linprog(cvec, A_ub=Aub, b_ub=bub, bounds=bounds, method='highs')
        if res.status != 0:
            print('rot op %d: LP status %d' % (ops_of[jj], res.status), flush=True); break
        d = res.x[:len(keep)] * SC; c0 = res.x[len(keep)] * SC; tstar = res.x[-1] * SC
        e1 = e0 + c0
        for t, k in enumerate(keep):
            if d[t] != 0.0: e1 += d[t] * F[k]
        m1 = tol - np.abs(e1)
        worst = np.argsort(m1)[:3000]
        new = [int(i) for i in worst if int(i) not in act and m1[i] < tstar - 1]
        best = (tstar, float(m1.min()))
        if tstar < 0 or not new: break     # subset LP optimum bounds the full optimum from above
        act |= set(new)
    print('drop rot op %d: LP t* %.4g, true min margin %.4g  (%.0fs)' % (ops_of[jj], best[0], best[1], time.time() - t0), flush=True)
    out.append(dict(op=ops_of[jj], lp=best[0], true_min=best[1]))
json.dump(out, open('lp/droprot_result.json', 'w'), indent=1)
print('DONE: feasible drops', [o['op'] for o in out if o['true_min'] > 0])
