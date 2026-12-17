# Exact screening of FORWARD arithmetic changes (all 3,133,452 inputs) without building the mirror:
#   err_mod(x) = e0(x) + P_mod(x) - P_par(x),  P = phase of ops [0, 8520) (forward + rotation stage, zero outcomes).
# Valid because the mirror (with zero outcomes) contributes only one x-only Z_POW (op 20622) and, once adapted to the
# modified forward, restores the same garbage -> the final phase changes exactly by P_mod - P_par.
# Then re-fit the 33 general angles (+ optionally a global constant) by max-min-margin LP (cutting planes).
import sys, time, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from fractions import Fraction
from scipy.optimize import linprog

PARENT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb'
CUT = 8520


class Circ:
    pass


def trunc(C, ops):
    c = Circ()
    c.ops = ops; c.nq = C.nq; c.nb = C.nb; c.xreg = C.xreg; c.path = C.path
    c.hmr = [k for k, o in enumerate(ops) if o[1] in ('HMR', 'R')]
    return c


def rot_planes(r):
    out = []
    for (k, q, n, pl) in r['zpow']:
        if Fraction(n, 1 << 127) % Fraction(1, 4) != 0:
            out.append((k, S.unpack(pl).astype(np.uint8)))
    return out


class Evaluator:
    def __init__(self):
        C = S.load(PARENT)
        self.C = C
        tg, tl = S.targets()
        self.tol = tl.astype(np.float64)
        r = S.replay(C)
        self.e0 = S.error(S.theta(r)).astype(np.int64)
        del r
        rp = S.replay(trunc(C, C.ops[:CUT]))
        self.P0 = S.theta(rp)
        rots = rot_planes(rp)
        self.rot_ops = [k for k, _ in rots]
        self.F0 = np.stack([f for _, f in rots])
        del rp
        m0 = self.tol - np.abs(self.e0.astype(np.float64))
        self.m0min = float(m0.min())

    def err_of(self, ops_mod):
        rp = S.replay(trunc(self.C, ops_mod[:CUT] if len(ops_mod) > CUT else ops_mod))
        Pm = S.theta(rp)
        rots = rot_planes(rp)
        Fm = np.stack([f for _, f in rots])
        del rp
        d = (Pm - self.P0).view(np.int64)
        return self.e0 + d, Fm, d

    def lp(self, err, F, const=True, iters=30, verbose=False):
        tol = self.tol
        e0 = err.astype(np.float64)
        nR = F.shape[0]
        m_start = tol - np.abs(e0)
        order = np.argsort(m_start)
        act = set(order[:4000].tolist())
        SC = 1e6
        best = None
        for it in range(iters):
            idx = np.array(sorted(act))
            A = F[:, idx].T.astype(np.float64)
            if const:
                A = np.hstack([A, np.ones((len(idx), 1))])
            nv = A.shape[1]
            ones = np.ones((len(idx), 1))
            Aub = np.vstack([np.hstack([A, ones]), np.hstack([-A, ones])])
            bub = np.concatenate([tol[idx] - e0[idx], tol[idx] + e0[idx]]) / SC
            cvec = np.zeros(nv + 1); cvec[-1] = -1
            bounds = [(-1e13 / SC, 1e13 / SC)] * nv + [(None, 2e12 / SC)]
            res = linprog(cvec, A_ub=Aub, b_ub=bub, bounds=bounds, method='highs')
            if res.status != 0:
                return dict(status=int(res.status), lp=None, true_min=None)
            dv = res.x[:nv] * SC; tstar = res.x[-1] * SC
            e1 = e0 + np.einsum('k,kx->x', dv[:nR], F, dtype=np.float64)
            if const:
                e1 += dv[nR]
            m1 = tol - np.abs(e1)
            worst = np.argsort(m1)[:3000]
            new = [int(i) for i in worst if int(i) not in act and m1[i] < tstar - 1]
            best = dict(status=0, lp=float(tstar), true_min=float(m1.min()), argmin=int(np.argmin(m1)) + 1, n_fail=int((m1 < 0).sum()), it=it)
            if verbose:
                print('    it %d active %d t*=%.4g true %.4g new %d' % (it, len(idx), tstar, m1.min(), len(new)), flush=True)
            if tstar < 0 or not new:
                break
            act |= set(new)
        return best


def paid_eq(margin, m0):
    """paid-equivalent change of the rotation term when min margin goes m0 -> margin (positive = more expensive)"""
    import math
    if margin is None or margin <= 0:
        return float('inf')
    return 33 * 0.56 * math.log2(m0 / margin) / 4
