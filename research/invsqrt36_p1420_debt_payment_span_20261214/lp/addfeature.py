# Would ONE extra rotation feature raise the LP margin enough to pay for itself?
# break-even: linear feature (rotation only) needs margin x2.9; product feature (1 CCX + rotation) needs x3.4.
import sys, json, time, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
from scipy.optimize import linprog
C = S.load('parent.kmb'); ops = C.ops
tg, tl = S.targets()
tol = tl.astype(np.float64)
TA, TB = 7470, 8443
with heavy('addfeature'):
    r = S.replay(C, snap_ops=[TA, TB])
    err = S.error(S.theta(r))
    rot = [(k, n, S.unpack(pl).astype(np.uint8)) for (k, q, n, pl) in r['zpow'] if Fraction(n, 1 << 127) % Fraction(1, 4) != 0]
    QA = r['snaps'][TA]; QB = r['snaps'][TB]
    del r
F0 = np.stack([f for _, _, f in rot]); e0 = err.astype(np.float64)
lastmask = np.uint64((1 << (S.NX - 64 * (S.W - 1))) - 1)
def nz(pl): return bool(pl[:-1].any()) or bool(pl[-1] & lastmask)
def lp(F, e_start):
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
        best = float(m1.min())
        if not new: break
        act |= set(new)
    return best
base = lp(F0, e0)
print('base LP margin %.4e' % base, flush=True)
cands = []
for tag, Q in (('A', QA), ('B', QB)):
    live = [q for q in range(C.nq) if nz(Q[q])]
    for q in live:
        cands.append(('%s:q%d' % (tag, q), 'lin', Q[q]))
    for s in (13, 17, 28, 14):
        if s not in live: continue
        for q in live:
            if q != s:
                cands.append(('%s:q%d&q%d' % (tag, s, q), 'prod', Q[s] & Q[q]))
print('candidates', len(cands), flush=True)
out = []
t0 = time.time()
for i, (nm, kind, pl) in enumerate(cands):
    f = S.unpack(pl).astype(np.uint8)
    if not f.any() or f.all(): continue
    F = np.vstack([F0, f[None, :]])
    m = lp(F, e0)
    if m is None: continue
    gain = m / base
    need = 2.9 if kind == 'lin' else 3.4
    out.append((gain, nm, kind))
    if gain > 1.15:
        print('  %-14s %s margin %.4e  x%.3f (break-even x%.1f)  %.0fs' % (nm, kind, m, gain, need, time.time() - t0), flush=True)
out.sort(reverse=True)
print('top 15:', out[:15])
json.dump(out, open('lp/addfeature.json', 'w'))
