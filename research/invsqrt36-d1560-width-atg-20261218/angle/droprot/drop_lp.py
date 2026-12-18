"""Can the smallest rotation(s) be REMOVED (saving 7.15 TE each) if the other angles are refit?
new_err(x) = err0(x) - a_k*b_k(x) + sum_{j kept} d_j b_j(x);  maximize m s.t. |new_err| <= tol - m, all x.
Active-set LP (exact optimum over all 3,133,452 inputs at convergence).  Break-even margins from the official
cost formula: 32 rotations need m >= ~18.2M, 31 rotations need m >= ~5.6M (current 33-rotation m = 58,803,291)."""
import sys, os, json, time, math
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from scipy.optimize import linprog
from scipy import sparse
from heavy import heavy
B0 = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/binding'
OUT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/droprot'
th = np.load(B0 + '/th.npy'); slack = np.load(B0 + '/slack.npy'); P = np.load(B0 + '/rot_planes.npy')
z = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/linearity/angle_basis.npz', allow_pickle=True)
tg, tl = S.targets()
err0 = (th - tg).view(np.int64).astype(np.float64)
tol = tl.astype(np.float64)
NR = P.shape[0]
M = 1 << 128
ang = []
for a in z['col_n_angle']:
    a = int(a); s = a - M if a >= M // 2 else a
    ang.append(s / 2 ** 64)
ang = np.array(ang)
# rot_planes order == angle_basis order?  check by matching the bit counts is not enough; verify exactly:
Bz = z['B']
same = all(np.array_equal(Bz[j], P[j]) for j in range(NR))
print('rot_planes rows == angle_basis rows:', same)
bits = np.stack([np.unpackbits(P[j].view(np.uint8), bitorder='little')[:S.NX] for j in range(NR)]).astype(np.float64)

def te_rot(n, m):
    eps = math.pi * m / 2 ** 64 / n
    return n * (0.56 * math.log2(1 / eps) + 5.3) / 4

def solve_set(e0, keep, xs, bound=1e13):
    xs = np.asarray(xs); Bm = bits[keep][:, xs].T; e = e0[xs]; t = tol[xs]; n = len(xs)
    A = sparse.vstack([sparse.hstack([sparse.csr_matrix(Bm), np.ones((n, 1))]),
                       sparse.hstack([sparse.csr_matrix(-Bm), np.ones((n, 1))])], format='csr')
    rhs = np.concatenate([t - e, t + e])
    c = np.zeros(len(keep) + 1); c[-1] = -1.0
    r = linprog(c, A_ub=A, b_ub=rhs, bounds=[(-bound, bound)] * len(keep) + [(None, None)], method='highs')
    return r

def full_opt(drop):
    keep = [j for j in range(NR) if j not in drop]
    e0 = err0.copy()
    for k in drop: e0 -= ang[k] * bits[k]
    sl0 = tol - np.abs(e0)
    xs = np.argsort(sl0)[:4000]
    for it in range(40):
        r = solve_set(e0, keep, xs)
        if not r.success: return dict(status='lp-fail', msg=r.message)
        d = r.x[:-1]; m_sub = -r.fun
        acc = e0 + d @ bits[keep]
        sl = tol - np.abs(acc)
        m_all = float(sl.min())
        viol = np.flatnonzero(sl < m_sub - 1.0)
        print('   drop %s it %d: |set| %d  LP m %.6g  true min slack %.6g  violators %d' % (drop, it, len(xs), m_sub, m_all, len(viol)), flush=True)
        if len(viol) == 0:
            return dict(status='optimal', m=m_sub, m_true=m_all, n_set=int(len(xs)), d=d.tolist())
        add = viol[np.argsort(sl[viol])[:4000]]
        xs = np.union1d(xs, add)
    return dict(status='no-converge', m=m_sub, m_true=m_all)

res = {}
with heavy('droprot'):
    cur = te_rot(33, 58803291)
    print('current rotation TE %.3f' % cur)
    order = np.argsort(np.abs(ang))
    print('smallest |angle| rotations:', [(int(j), round(float(ang[j]) / 6.21138291e8, 3)) for j in order[:4]])
    for drop in ([int(order[0])], [int(order[1])], [int(order[0]), int(order[1])]):
        t0 = time.time(); r = full_opt(drop)
        if r.get('m') is not None and r['m'] > 0:
            n = NR - len(drop); r['te_rot'] = te_rot(n, r['m']); r['delta_TE'] = r['te_rot'] - cur; r['delta_cost'] = 36 * r['delta_TE']
        r['sec'] = round(time.time() - t0, 1)
        res[str(drop)] = {k: v for k, v in r.items() if k != 'd'}
        print('DROP', drop, res[str(drop)], flush=True)
json.dump(res, open(OUT + '/drop_lp.json', 'w'), indent=1)
