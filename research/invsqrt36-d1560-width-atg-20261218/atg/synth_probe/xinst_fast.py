"""Optimistic lower bound for the eviction cover INCLUDING the x-register parked values that evict_cover.py skipped.
x-register instance cost lower bound: 0 if its value is in the affine span of the other 35 wires on the projection
(x<=4096 + 192 random words, lead's seed; a hit is NOT proof, so 0 is optimistic), else 1 (a miss is exact).
x-register instances are NOT tested for determinedness here (optimistic: all assumed rebuildable).
Scratch instances: only those the lead proved rebuildable (quick/evict_cover_det.json), LB 1/2/3 by class.
If this optimistic bound is >= 46.4 paid the stretch-level evict-at-next-use strategy is closed for 35 wires."""
import sys, os, json
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy
P = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/'
OUT = os.path.dirname(os.path.abspath(__file__))
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
LT = json.load(open(P + 'quick/lifetimes_d1560.json'))
SC = json.load(open(P + 'quick/evict_cover_det.json'))
inst = {}
for r in LT['stretches']:
    for p in r['parked']:
        if not p['x'] or p['next_touch'] is None: continue
        d = inst.setdefault((p['q'], p['last_touch']), dict(q=p['q'], last_touch=p['last_touch'], next_touch=p['next_touch'], stretches=[]))
        d['stretches'].append(r['first'])
X = list(inst.values())
ex = []
S.replay(C, outcomes=None, hook=lambda k, qs, Q: ex.append(k))
ex = np.array(ex)
by_prev = {}
for i, d in enumerate(X):
    j = int(np.searchsorted(ex, d['next_touch'])) - 1
    by_prev.setdefault(int(ex[j]), []).append(i)
W = S.W
rng = np.random.default_rng(20261218)
words = np.unique(np.concatenate([np.arange(64), rng.choice(np.arange(64, W - 1), 192, replace=False)]))
ONES = (1 << (len(words) * 64)) - 1
def in_span(vecs, target):
    piv = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; break
    t = target
    while t:
        h = t.bit_length() - 1
        if h in piv: t ^= piv[h]
        else: return False
    return True
def hook(k, qs, Q):
    if k not in by_prev: return
    proj = [int.from_bytes(Q[j][words].tobytes(), 'little') for j in range(C.nq)]
    for i in by_prev[k]:
        q = X[i]['q']
        X[i]['affine_hit'] = in_span([ONES] + [proj[j] for j in range(C.nq) if j != q], proj[q])
with heavy('synth-xfast'):
    S.replay(C, outcomes=None, hook=hook)
print('x-register instances: %d, affine hits on projection: %d' % (len(X), sum(d['affine_hit'] for d in X)), flush=True)
json.dump(X, open(os.path.join(OUT, 'xinst_affine.json'), 'w'), indent=0)
st = [s['first'] for s in LT['stretches']]; idx = {s: i for i, s in enumerate(st)}; ns = len(st)
noncubic = {(28, 9085), (28, 13205), (24, 18232), (29, 18214), (34, 17690), (28, 48263)}
rows = []
for d in SC:
    if not d.get('rebuildable'): continue
    lb = {0: 0, 1: 1}.get(d['cls'], 3 if (d['q'], d['next_touch']) in noncubic else 2)
    ii = sorted(idx[s] for s in d['stretches'])
    rows.append(dict(kind='s', q=d['q'], lt=d['last_touch'], nt=d['next_touch'], a=ii[0], b=ii[-1], lb=lb))
for d in X:
    ii = sorted(idx[s] for s in d['stretches'])
    rows.append(dict(kind='x', q=d['q'], lt=d['last_touch'], nt=d['next_touch'], a=ii[0], b=ii[-1], lb=0 if d['affine_hit'] else 1))
cov = set()
for r in rows: cov.update(range(r['a'], r['b'] + 1))
skip = set(i for i in range(ns) if i not in cov)
print('stretches with no candidate at all (scratch rebuildable or any x-register):', [st[i] for i in sorted(skip)], flush=True)
def dp(allowed):
    INF = 10 ** 9; best = [INF] * (ns + 1); best[0] = 0; arg = [None] * (ns + 1)
    for k in range(1, ns + 1):
        if k - 1 in skip and best[k - 1] < best[k]: best[k] = best[k - 1]; arg[k] = (k - 1, None)
        for r in rows:
            if allowed(r) and r['a'] <= k - 1 <= r['b'] and best[r['a']] + r['lb'] < best[k]:
                best[k] = best[r['a']] + r['lb']; arg[k] = (r['a'], r)
    sel = []; k = ns
    while k > 0 and arg[k] is not None:
        j, r = arg[k]
        if r: sel.append(r)
        k = j
    return best[ns], sel[::-1]
for lab, allow in (('scratch rebuildable only', lambda r: r['kind'] == 's'),
                   ('scratch rebuildable + ALL x-register (x not tested for determinedness: optimistic)', lambda r: True)):
    v, sel = dp(allow)
    print('== %s: LB %.1f paid, %d evictions (%d x-register)' % (lab, v, len(sel), sum(r['kind'] == 'x' for r in sel)), flush=True)
    for r in sel:
        print('   %s q%-2d %5d..%5d covers %5d..%5d LB %d' % (r['kind'], r['q'], r['lt'], r['nt'], st[r['a']], st[r['b']], r['lb']), flush=True)
    if lab.startswith('scratch rebuildable +'):
        json.dump([dict(kind=r['kind'], q=r['q'], lt=r['lt'], nt=r['nt']) for r in sel], open(os.path.join(OUT, 'xfast_cover.json'), 'w'))
