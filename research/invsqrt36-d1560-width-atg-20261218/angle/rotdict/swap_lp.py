"""Exact refit for a rotation REWIRING: remove some of the 33 rotations, add Z_POWs on other wire values, refit ALL
angles (active-set LP, exact optimum over all 3,133,452 inputs at convergence).
  new_err(x) = err0(x) - sum_{j removed} a_j b_j(x) + sum_{j kept} d_j b_j(x) + sum_{c added} t_c c(x)
  maximize m  s.t. |new_err(x)| <= tol(x) - m
Usage: python -X utf8 -I angle/rotdict/swap_lp.py '<json spec>' [tag]
  spec = {"remove": [j, ...], "add": [[op_k, qubit], ...]}   (op_k = -1 means the input register value)
Writes angle/rotdict/swap_<tag>.json with m*, all new angles (integer 2^-64-turn units) and the predicted cost.
"""
import sys, os, json, time, math
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from scipy.optimize import linprog
from scipy import sparse
from heavy import heavy

KMB = 'C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
B0 = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/binding'
OUT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/rotdict'
spec = json.loads(sys.argv[1]); tag = sys.argv[2] if len(sys.argv) > 2 else 'x'
removed = [int(j) for j in spec.get('remove', [])]
adds = [(int(k), int(q)) for k, q in spec.get('add', [])]

th = np.load(B0 + '/th.npy'); P = np.load(B0 + '/rot_planes.npy')
z = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/linearity/angle_basis.npz', allow_pickle=True)
tg, tl = S.targets()
err0 = (th - tg).view(np.int64).astype(np.float64); del th
tol = tl.astype(np.float64)
M = 1 << 128
nang = [int(a) for a in z['col_n_angle']]
ang = np.array([((a - M) if a >= M // 2 else a) / 2 ** 64 for a in nang])
NR = P.shape[0]
kept = [j for j in range(NR) if j not in removed]


def te_rot(n, m):
    eps = math.pi * m / 2 ** 64 / n
    return n * (0.56 * math.log2(1 / eps) + 5.3) / 4


with heavy('swaplp'):
    t0 = time.time()
    planes = [S.unpack(P[j]) for j in kept]
    names = ['rot%d' % j for j in kept]
    if adds:
        C = S.load(KMB)
        want = {}
        for k, q in adds:
            want.setdefault(k, []).append(q)
        got = {}
        if -1 in want:
            Q0 = S.x_planes(C.nq, C.xreg)
            for q in want[-1]:
                got[(-1, q)] = Q0[q].copy()
            del Q0

        def hook(k, qs, Q):
            if k in want:
                for q in want[k]:
                    if q in qs:
                        got[(k, q)] = Q[q].copy()
        S.replay(C, None, hook=hook)
        for k, q in adds:
            assert (k, q) in got, 'position not executed / qubit not modified there: %s' % ((k, q),)
            planes.append(S.unpack(got[(k, q)]))
            names.append('add_k%d_q%d' % (k, q))
    nv = len(planes)
    e0 = err0.copy()
    for j in removed:
        e0 -= ang[j] * S.unpack(P[j]).astype(np.float64)

    def acc_of(v):
        a = e0.copy()
        for i in range(nv):
            if v[i] != 0.0:
                a += v[i] * planes[i]
        return a

    def solve_set(xs, bound=4e12):
        xs = np.asarray(xs)
        Bm = np.stack([pl[xs] for pl in planes], axis=1).astype(np.float64)
        e = e0[xs]; t = tol[xs]; n = len(xs)
        A = sparse.vstack([sparse.hstack([sparse.csr_matrix(Bm), np.ones((n, 1))]),
                           sparse.hstack([sparse.csr_matrix(-Bm), np.ones((n, 1))])], format='csr')
        rhs = np.concatenate([t - e, t + e])
        c = np.zeros(nv + 1); c[-1] = -1.0
        return linprog(c, A_ub=A, b_ub=rhs, bounds=[(-bound, bound)] * nv + [(None, None)], method='highs')

    sl0 = tol - np.abs(e0)
    xs = np.argsort(sl0)[:6000]
    res = dict(spec=spec, names=names)
    for it in range(60):
        r = solve_set(xs)
        if not r.success:
            res.update(status='lp-fail', msg=str(r.message)); break
        v = r.x[:-1]; m_sub = -r.fun
        acc = acc_of(v); sl = tol - np.abs(acc)
        viol = np.flatnonzero(sl < m_sub - 1.0)
        print('  it %d |set| %d  LP m %.6g  true min slack %.6g  violators %d  %.0fs' % (it, len(xs), m_sub, sl.min(), len(viol), time.time() - t0), flush=True)
        if len(viol) == 0:
            # integer angles: round the deltas / new angles to whole 2^-64-turn units and re-measure exactly
            vi = np.round(v)
            acc_i = acc_of(vi); m_int = float((tol - np.abs(acc_i)).min())
            n_rot = NR - len(removed) + len(adds)
            res.update(status='optimal', m_lp=float(m_sub), m_int=m_int, n_set=int(len(xs)), n_rot=n_rot,
                       values=[int(t) for t in vi],
                       te_rot_new=te_rot(n_rot, m_int) if m_int > 0 else None, te_rot_old=te_rot(33, 58803291))
            if m_int > 0:
                res['delta_cost'] = 36 * (res['te_rot_new'] - res['te_rot_old'])
            break
        add = viol[np.argsort(sl[viol])[:6000]]
        xs = np.union1d(xs, add)
    else:
        res.update(status='no-converge', m_lp=float(m_sub))
    res['sec'] = round(time.time() - t0, 1)
    json.dump(res, open(OUT + '/swap_%s.json' % tag, 'w'), indent=1)
    print({k: v for k, v in res.items() if k not in ('values', 'names')})
