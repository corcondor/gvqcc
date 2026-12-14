# Is the parent's angle vector max-min-margin optimal?  LP over the 33 general rotation angles (others fixed).
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
from scipy.optimize import linprog
C = S.load('parent.kmb'); ops = C.ops
tg, tl = S.targets()
with heavy('marginlp'):
    r = S.replay(C)
    th = S.theta(r); err = S.error(th)
    rot = []
    for (k, q, n, pl) in r['zpow']:
        fr = Fraction(n, 1 << 127)
        if fr % Fraction(1, 4) != 0:
            rot.append((k, n, S.unpack(pl).astype(np.uint8)))
    del r
print('general rotations', len(rot), [k for k, _, _ in rot])
F = np.stack([f for _, _, f in rot])          # 33 x NX uint8
tol = tl.astype(np.float64)
e0 = err.astype(np.float64)
m0 = tol - np.abs(e0)
order = np.argsort(m0)
print('parent margins: min %.0f at x=%d; 10 smallest:' % (m0[order[0]], order[0] + 1))
for i in order[:10]:
    print('   x=%d margin %.0f ratio %.5f tol %.0f' % (i + 1, m0[i], abs(e0[i]) / tol[i], tol[i]))
# distribution of margins
for q in (1e8, 2e8, 4e8, 8e8):
    print('   #x with margin < %.0e : %d' % (q, int((m0 < q).sum())))
np.save('lp/m0.npy', m0)
nR = len(rot)
act = set(order[:4000].tolist())
best = None
for it in range(30):
    idx = np.array(sorted(act))
    A = F[:, idx].T.astype(np.float64)            # rows x vars
    # variables: d (nR), t ; maximize t -> minimize -t
    # e0 + A d <= tol - t  ->  A d + t <= tol - e0
    # -(e0 + A d) <= tol - t -> -A d + t <= tol + e0
    ones = np.ones((len(idx), 1))
    Aub = np.vstack([np.hstack([A, ones]), np.hstack([-A, ones])])
    bub = np.concatenate([tol[idx] - e0[idx], tol[idx] + e0[idx]])
    c = np.zeros(nR + 1); c[-1] = -1
    bounds = [(-2e12, 2e12)] * nR + [(None, None)]
    t0 = time.time()
    res = linprog(c, A_ub=Aub, b_ub=bub, bounds=bounds, method='highs')
    d = res.x[:nR]; tstar = res.x[-1]
    e1 = e0 + (F.T.astype(np.float64) @ d) if False else e0 + np.einsum('k,kx->x', d, F, dtype=np.float64)
    m1 = tol - np.abs(e1)
    worst = np.argsort(m1)[:3000]
    new = [int(i) for i in worst if int(i) not in act and m1[i] < tstar - 1]
    print('it %d: active %d  LP t*=%.0f  true min margin %.0f (x=%d)  new %d  %.1fs' % (it, len(idx), tstar, m1.min(), int(np.argmin(m1)) + 1, len(new), time.time() - t0), flush=True)
    best = (d, tstar, float(m1.min()))
    if not new:
        break
    act |= set(new[:3000])
d, tstar, mtrue = best
json.dump(dict(rot_ops=[k for k, _, _ in rot], delta_ticks=d.tolist(), lp_t=tstar, true_min_margin=mtrue, parent_min_margin=float(m0.min())), open('lp/marginlp_result.json', 'w'))
print('RESULT parent min margin %.0f -> LP %.0f  (x%.3f, log2 gain %.3f)' % (m0.min(), mtrue, mtrue / m0.min(), np.log2(mtrue / m0.min())))
