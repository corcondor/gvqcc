# Oracle upper bound for "refit the 64-row coefficient table": how much could the min margin grow if every table row
# could shift the computed phase by its own free correction (on top of re-optimising the 33 rotation angles)?
#   variant A: one constant offset per row (in mantissa units, i.e. phase change ~ 2^-s)
#   variant B: offset + term proportional to the isqrt remainder h/(2r) per row (intercept + slope-like refit)
#   variant C: free offset per (row, exponent class) cell  (most generous: any per-cell bias removable)
# If even C gives ~x1.0, the table cannot buy margin and the lever is closed.
import sys, json, time, math
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tools')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
from scipy.optimize import linprog

C = S.load('parent.kmb')
tg, tl = S.targets()
with heavy('rowoffset_lp'):
    r = S.replay(C)
    th = S.theta(r); e0 = S.error(th).astype(np.float64)
    F = []
    for (k, q, n, pl) in r['zpow']:
        fr = Fraction(n, 1 << 127)
        if fr % Fraction(1, 4) != 0:
            F.append(S.unpack(pl).astype(np.uint8))
    del r
F = np.stack(F); nR = len(F)
tol = tl.astype(np.float64)
NX = S.NX; xs = np.arange(1, NX + 1, dtype=np.int64)
s = (np.floor(np.log2(xs) / 2)).astype(np.int64)
mm = xs << (2 * (10 - s))
rt = np.floor(np.sqrt(mm.astype(np.float64))).astype(np.int64)
rt -= (rt * rt > mm); rt += ((rt + 1) * (rt + 1) <= mm)
assert np.all(rt * rt <= mm) and np.all((rt + 1) * (rt + 1) > mm)
hh = mm - rt * rt
row = (rt >> 4) - 64                       # 0..63
u = np.ldexp(1.0, -(s - 4).astype(int))   # 2^-(s-4)
hr = hh / (2.0 * rt)                       # in [0, 1]
del mm
m0 = tol - np.abs(e0)
print('rotations', nR, 'parent min margin %.4g' % m0.min(), flush=True)

SC = 1e6
def solve(variant):
    if variant == 'A':
        cols = [('c', a) for a in range(64)]
    elif variant == 'B':
        cols = [('c', a) for a in range(64)] + [('d', a) for a in range(64)]
    else:
        cells = sorted(set(zip(row.tolist(), s.tolist())))
        cols = [('e', cs) for cs in cells]
    colidx = {c: i for i, c in enumerate(cols)}
    nX = len(cols)
    def extra_rows(idx):
        M = np.zeros((len(idx), nX))
        for j, i in enumerate(idx):
            a = int(row[i])
            if variant == 'A':
                M[j, colidx[('c', a)]] = u[i]
            elif variant == 'B':
                M[j, colidx[('c', a)]] = u[i]; M[j, colidx[('d', a)]] = u[i] * hr[i]
            else:
                M[j, colidx[('e', (a, int(s[i])))]] = u[i]
        return M
    def apply_all(z):
        if variant == 'A':
            return z[row] * u
        if variant == 'B':
            return z[row] * u + z[64 + row] * u * hr
        tab = np.zeros((64, 11))
        for (key, cs), i in colidx.items(): tab[cs[0], cs[1]] = z[i]
        return tab[row, s] * u
    order = np.argsort(m0)
    act = set(order[:6000].tolist())
    for a in range(64):                     # make every row present
        ia = np.flatnonzero(row == a)
        act |= set(ia[np.argsort(m0[ia])[:20]].tolist())
    best = None
    for it in range(40):
        idx = np.array(sorted(act))
        A = np.hstack([F[:, idx].T.astype(np.float64), extra_rows(idx)])
        ones = np.ones((len(idx), 1))
        Aub = np.vstack([np.hstack([A, ones]), np.hstack([-A, ones])])
        bub = np.concatenate([tol[idx] - e0[idx], tol[idx] + e0[idx]]) / SC
        nv = nR + nX
        cvec = np.zeros(nv + 1); cvec[-1] = -1
        bounds = [(-2e12 / SC, 2e12 / SC)] * nR + [(-1e13 / SC, 1e13 / SC)] * nX + [(None, 2e12 / SC)]
        t0 = time.time()
        res = linprog(cvec, A_ub=Aub, b_ub=bub, bounds=bounds, method='highs')
        if res.status != 0:
            print(variant, 'LP status', res.status, res.message); return None
        dth = res.x[:nR] * SC; z = res.x[nR:nv] * SC; tstar = res.x[-1] * SC
        e1 = e0 + apply_all(z)
        for kk in range(nR):
            if dth[kk] != 0.0: e1 += dth[kk] * F[kk]
        m1 = tol - np.abs(e1)
        worst = np.argsort(m1)[:4000]
        new = [int(i) for i in worst if int(i) not in act and m1[i] < tstar - 1]
        print('  %s it %d: active %d  LP t*=%.4g  true min %.4g  new %d  %.1fs' % (variant, it, len(idx), tstar, m1.min(), len(new), time.time() - t0), flush=True)
        best = (tstar, float(m1.min()))
        if not new: break
        act |= set(new)
    return best

out = {}
for v in (sys.argv[1].split(',') if len(sys.argv) > 1 else ('A', 'B', 'C')):
    b = solve(v)
    if b:
        out[v] = dict(lp=b[0], true_min=b[1], gain=b[1] / m0.min())
        print('VARIANT %s: min margin %.4g -> %.4g  (x%.3f, saves %.2f paid-eq)' % (v, m0.min(), b[1], b[1] / m0.min(), 33 * 0.56 * math.log2(max(b[1], 1) / m0.min()) / 4), flush=True)
json.dump(out, open('lp/rowoffset_result_%s.json' % ('_'.join(out) or 'none'), 'w'), indent=1)
