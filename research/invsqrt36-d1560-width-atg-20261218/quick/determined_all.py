"""Rebuildability of EVERY parked value-instance (890): is it a function of the other 35 wires at its rebuild point?
Then: the cheapest cover of all capacity-0 stretches by rebuildable values (lower bounds: affine 0, quadratic 1,
otherwise 2; 3 where proven non-cubic), or a proof that no rebuildable cover exists for this schedule."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy
HERE = os.path.dirname(os.path.abspath(__file__))
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
R = json.load(open(os.path.join(HERE, 'evict_cover.json')))
LT = json.load(open(os.path.join(HERE, 'lifetimes_d1560.json')))
# executed ops (zero branch) to map each rebuild point t -> last executed op before t
ex = []
S.replay(C, outcomes=None, hook=lambda k, qs, Q: ex.append(k))
ex = np.array(ex)
by_prev = {}
for i, d in enumerate(R):
    t = d['next_touch']
    j = np.searchsorted(ex, t) - 1          # last executed op strictly before t
    by_prev.setdefault(int(ex[j]), []).append(i)
res = [None] * len(R)
t0 = time.time()
def hook(k, qs, Q):
    if k not in by_prev: return
    U = [S.unpack(Q[q]) for q in range(C.nq)]
    full = np.zeros(S.NX, dtype=np.uint64)
    for j in range(36): full |= U[j].astype(np.uint64) << np.uint64(j)
    for i in by_prev[k]:
        q = R[i]['q']
        key = full & ~np.uint64(1 << q)
        v = U[q]
        order = np.argsort(key, kind='stable'); ks = key[order]; vs = v[order]
        same = ks[1:] == ks[:-1]
        res[i] = int((same & (vs[1:] != vs[:-1])).sum())
with heavy('determined-all'):
    S.replay(C, outcomes=None, hook=hook)
print('checked', sum(r is not None for r in res), 'of', len(R), 'in %.0fs' % (time.time() - t0), flush=True)
for d, r in zip(R, res): d['clash'] = r; d['rebuildable'] = (r == 0)
json.dump(R, open(os.path.join(HERE, 'evict_cover_det.json'), 'w'), indent=1)
st = [r['first'] for r in LT['stretches']]; idx = {s: i for i, s in enumerate(st)}; ns = len(st)
noncubic = {(28, 9085), (28, 13205), (24, 18232), (29, 18214), (34, 17690), (28, 48263)}
ivs = []
for d in R:
    if not d['rebuildable']: continue
    ii = sorted(idx[s] for s in d['stretches'])
    lb = 0 if d['cls'] == 0 else (1 if d['cls'] == 1 else (3 if (d['q'], d['next_touch']) in noncubic else 2))
    ivs.append((ii[0], ii[-1], lb, d['q'], d['last_touch'], d['next_touch']))
cov = [False] * ns
for a, b, *_ in ivs:
    for i in range(a, b + 1): cov[i] = True
unc = [i for i in range(ns) if not cov[i]]
print('rebuildable instances:', len(ivs), ' stretches with NO rebuildable parked value:', len(unc))
grp = []
for i in unc:
    if grp and i == grp[-1][1] + 1: grp[-1][1] = i
    else: grp.append([i, i])
for a, b in grp[:30]:
    print('   stretches %d..%d  ops %d..%d' % (a, b, LT['stretches'][a]['first'], LT['stretches'][b]['last']))
if not unc:
    INF = 10 ** 9; best = [INF] * (ns + 1); best[0] = 0
    for k in range(1, ns + 1):
        for a, b, lb, *_ in ivs:
            if a <= k - 1 <= b and best[a] + lb < best[k]: best[k] = best[a] + lb
    print('lower bound on extra paid with rebuildable evictions only:', best[ns])
