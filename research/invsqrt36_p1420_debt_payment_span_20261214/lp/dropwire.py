# Which rotation features depend on which wire at the start of the rotation stage (taint analysis), and what is the
# LP-optimal margin if every feature depending on that wire is dropped (its digit would then be dead arithmetic)?
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
from scipy.optimize import linprog
C = S.load('parent.kmb'); ops = C.ops
tg, tl = S.targets()
T0 = 7436
taint = {q: {q} for q in range(C.nq)}
rot_taint = {}
for k in range(T0, 8520):
    ln, name, a, bb, cond, n = ops[k]
    if name == 'CX': taint[a[1]] = taint[a[1]] | taint[a[0]]
    elif name == 'CCX': taint[a[2]] = taint[a[2]] | taint[a[0]] | taint[a[1]]
    elif name == 'CSWAP':
        u = taint[a[0]] | taint[a[1]] | taint[a[2]]; taint[a[1]] = u; taint[a[2]] = set(u)
    elif name == 'SWAP': taint[a[0]], taint[a[1]] = taint[a[1]], taint[a[0]]
    elif name in ('HMR', 'R'): taint[a[0]] = set()
    elif name == 'Z_POW':
        fr = Fraction(n, 1 << 127)
        if fr % Fraction(1, 4) != 0:
            rot_taint[k] = set(taint[a[0]])
print('rotations', len(rot_taint))
with heavy('dropwire'):
    r = S.replay(C)
    th = S.theta(r); err = S.error(th)
    rot = [(k, n, S.unpack(pl).astype(np.uint8)) for (k, q, n, pl) in r['zpow'] if k in rot_taint]
    del r
F = np.stack([f for _, _, f in rot]); keys = [k for k, _, _ in rot]
tol = tl.astype(np.float64); e0 = err.astype(np.float64)
# error without the 33 rotations' contributions (we refit all remaining angles from scratch)
contrib = np.zeros(S.NX)
for (k, n, f) in rot:
    t = (n % (1 << 128)) / float(1 << 64)      # half-turn units*2^-127 -> turn ticks 2^-64 : n/2^127 half-turn = n/2^128 turn = n/2^64 ticks
    contrib += f * t
base = e0 - contrib      # error with all 33 rotations removed (angles 0); then e = base + F^T theta (mod 2^64 ticks)
def wrap(v):
    return (v + 2.0 ** 63) % (2.0 ** 64) - 2.0 ** 63
def lp(sel):
    """max-min margin with only features `sel` (indices) free; start from parent angles."""
    th0 = np.array([(rot[i][1] % (1 << 128)) / float(1 << 64) for i in range(len(rot))])
    keep = np.array(sel)
    drop = np.array([i for i in range(len(rot)) if i not in set(sel)], int)
    e_start = wrap(e0 - (F[drop].T.astype(np.float64) @ th0[drop] if len(drop) else 0))
    m = tol - np.abs(e_start)
    act = set(np.argsort(m)[:5000].tolist())
    best = None
    for it in range(40):
        idx = np.array(sorted(act))
        A = F[keep][:, idx].T.astype(np.float64)
        ones = np.ones((len(idx), 1))
        Aub = np.vstack([np.hstack([A, ones]), np.hstack([-A, ones])])
        bub = np.concatenate([tol[idx] - e_start[idx], tol[idx] + e_start[idx]])
        c = np.zeros(len(keep) + 1); c[-1] = -1
        res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(-4e18, 4e18)] * len(keep) + [(None, None)], method='highs')
        if res.status != 0:
            return None
        d = res.x[:-1]; ts = res.x[-1]
        e1 = e_start + np.einsum('k,kx->x', d, F[keep], dtype=np.float64)
        m1 = tol - np.abs(e1)
        worst = np.argsort(m1)[:4000]
        new = [int(i) for i in worst if int(i) not in act and m1[i] < ts - 1]
        best = (ts, float(m1.min()))
        if not new: break
        act |= set(new)
    return best
wires = sorted({w for s in rot_taint.values() for w in s})
res = {}
t0 = time.time()
for w in wires:
    dep = [i for i, k in enumerate(keys) if w in rot_taint[k]]
    keep = [i for i in range(len(keys)) if i not in dep]
    b = lp(keep)
    res[w] = dict(n_dep=len(dep), dep_ops=[keys[i] for i in dep], lp=b)
    print('wire q%-2d  features depending on it: %2d  -> LP min margin %s   (%.0fs)' % (w, len(dep), 'infeasible' if b is None else '%.3e' % b[1], time.time() - t0), flush=True)
json.dump({str(k): v for k, v in res.items()}, open('lp/dropwire.json', 'w'), indent=1)
