# LP over the 33 angles plus a FREE global phase constant: upper bound on margin gain from an offset.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
from scipy.optimize import linprog
C = S.load('parent.kmb')
tg, tl = S.targets()
with heavy('constlp'):
    r = S.replay(C)
    err = S.error(S.theta(r))
    rot = [S.unpack(pl).astype(np.uint8) for (k, q, n, pl) in r['zpow'] if Fraction(n, 1 << 127) % Fraction(1, 4) != 0]
    del r
F = np.vstack(rot + [np.ones(S.NX, np.uint8)])   # last row = constant feature
tol = tl.astype(np.float64); e0 = err.astype(np.float64)
def lp(F):
    m0 = tol - np.abs(e0)
    act = set(np.argsort(m0)[:5000].tolist()); best = None
    for it in range(40):
        idx = np.array(sorted(act)); A = F[:, idx].T.astype(np.float64); ones = np.ones((len(idx), 1))
        Aub = np.vstack([np.hstack([A, ones]), np.hstack([-A, ones])])
        bub = np.concatenate([tol[idx] - e0[idx], tol[idx] + e0[idx]])
        c = np.zeros(F.shape[0] + 1); c[-1] = -1
        res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(-2e12, 2e12)] * F.shape[0] + [(None, None)], method='highs')
        d = res.x[:-1]; ts = res.x[-1]
        e1 = e0 + np.einsum('k,kx->x', d, F, dtype=np.float64); m1 = tol - np.abs(e1)
        worst = np.argsort(m1)[:4000]; new = [int(i) for i in worst if int(i) not in act and m1[i] < ts - 1]
        best = (float(m1.min()), d)
        if not new: break
        act |= set(new)
    return best
m_noc, _ = lp(F[:-1])
m_c, d = lp(F)
print('LP without constant %.4e  with free constant %.4e  (x%.4f)  constant shift %.3e ticks' % (m_noc, m_c, m_c / m_noc, d[-1]))
