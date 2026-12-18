"""Lazy exact version of the cover lower bound with x-register values.
Loop: DP over (lead-proved rebuildable scratch instances, LB 1/2/3) + (x-register instances not yet refuted, LB 1;
none is affine on the projection, a miss being exact); test the x-register instances the optimum uses for
determinedness at their rebuild point (exact, all inputs); drop refuted ones; repeat until the optimum uses only
verified instances.  Result = exact lower bound for stretch-level evict-at-next-use covers (reads ignored)."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy
P = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/'
OUT = os.path.dirname(os.path.abspath(__file__))
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
LT = json.load(open(P + 'quick/lifetimes_d1560.json'))
SC = json.load(open(P + 'quick/evict_cover_det.json'))
X = json.load(open(os.path.join(OUT, 'xinst_affine.json')))
st = [s['first'] for s in LT['stretches']]; idx = {s: i for i, s in enumerate(st)}; ns = len(st)
noncubic = {(28, 9085), (28, 13205), (24, 18232), (29, 18214), (34, 17690), (28, 48263)}
rows = []
for d in SC:
    if not d.get('rebuildable'): continue
    lb = {0: 0, 1: 1}.get(d['cls'], 3 if (d['q'], d['next_touch']) in noncubic else 2)
    ii = sorted(idx[s] for s in d['stretches'])
    rows.append(dict(kind='s', q=d['q'], lt=d['last_touch'], nt=d['next_touch'], a=ii[0], b=ii[-1], lb=lb, status='ok'))
for d in X:
    ii = sorted(idx[s] for s in d['stretches'])
    rows.append(dict(kind='x', q=d['q'], lt=d['last_touch'], nt=d['next_touch'], a=ii[0], b=ii[-1], lb=0 if d['affine_hit'] else 1, status='?'))
known_bad = {(13, 9084), (17, 9084), (13, 48263), (17, 48264)}     # from xwire_det.out (r_D = 2)
for r in rows:
    if r['kind'] == 'x' and (r['q'], r['nt']) in known_bad: r['status'] = 'bad'
def dp():
    usable = [r for r in rows if r['status'] != 'bad']
    cov = set()
    for r in usable: cov.update(range(r['a'], r['b'] + 1))
    skip = set(i for i in range(ns) if i not in cov)
    INF = 10 ** 9; best = [INF] * (ns + 1); best[0] = 0; arg = [None] * (ns + 1)
    for k in range(1, ns + 1):
        if k - 1 in skip and best[k - 1] < best[k]: best[k] = best[k - 1]; arg[k] = (k - 1, None)
        for r in usable:
            if r['a'] <= k - 1 <= r['b'] and best[r['a']] + r['lb'] < best[k]:
                best[k] = best[r['a']] + r['lb']; arg[k] = (r['a'], r)
    sel = []; k = ns
    while k > 0 and arg[k] is not None:
        j, r = arg[k]
        if r: sel.append(r)
        k = j
    return best[ns], sel[::-1], sorted(st[i] for i in skip)
def test(rs):
    pts = sorted(set(r['nt'] for r in rs))
    with heavy('synth-xiter'):
        snaps = S.replay(C, outcomes=None, snap_ops=tuple(pts))['snaps']
    for t in pts:
        Q = snaps.pop(t)
        full = np.zeros(S.NX, dtype=np.uint64)
        for j in range(C.nq): full |= S.unpack(Q[j]).astype(np.uint64) << np.uint64(j)
        for r in rs:
            if r['nt'] != t: continue
            nd = len(np.unique(full & ~np.uint64(1 << r['q'])))
            r['status'] = 'ok' if nd == S.NX else 'bad'; r['clash'] = int(S.NX - nd)
t0 = time.time(); it = 0
while True:
    it += 1
    v, sel, unc = dp()
    unk = [r for r in sel if r['status'] == '?']
    print('iter %d: LB %.1f, %d evictions, %d x-register untested in the optimum, uncovered %s (%.0fs)' % (it, v, len(sel), len(unk), unc, time.time() - t0), flush=True)
    if not unk or it > 60: break
    test(unk)
    print('   tested:', ' '.join('q%d@%d:%s/%d' % (r['q'], r['nt'], r['status'], r['clash']) for r in unk), flush=True)
print('== FINAL (exact for stretch-level, rebuild-at-next-use, reads ignored): LB %.1f paid, %d evictions, uncovered stretches %s' % (v, len(sel), unc), flush=True)
for r in sel:
    print('   %s q%-2d %5d..%5d covers %5d..%5d LB %d' % (r['kind'], r['q'], r['lt'], r['nt'], st[r['a']], st[r['b']], r['lb']), flush=True)
nt = sum(1 for r in rows if r['kind'] == 'x' and r['status'] != '?')
print('x-register instances tested: %d (ok %d, bad %d)' % (nt, sum(1 for r in rows if r['kind'] == 'x' and r['status'] == 'ok'), sum(1 for r in rows if r['kind'] == 'x' and r['status'] == 'bad')), flush=True)
json.dump([dict(kind=r['kind'], q=r['q'], lt=r['lt'], nt=r['nt'], lb=r['lb'], status=r['status'], clash=r.get('clash')) for r in rows if r['kind'] == 'x' and r['status'] != '?'], open(os.path.join(OUT, 'xinst_iter_tested.json'), 'w'), indent=0)
