"""Tighten xinst_iter.py: for x-register instances used by the optimum, also test 'quadratic in the other 35 wires'
on the projection (x<=4096 + 192 random words; a miss is exact) -> LB 2 if not quadratic.  Determinedness exact on
all inputs as before (reuses xinst_iter_tested.json)."""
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
done = {(d['q'], d['nt']): d for d in json.load(open(os.path.join(OUT, 'xinst_iter_tested.json')))}
st = [s['first'] for s in LT['stretches']]; idx = {s: i for i, s in enumerate(st)}; ns = len(st)
noncubic = {(28, 9085), (28, 13205), (24, 18232), (29, 18214), (34, 17690), (28, 48263)}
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
rows = []
for d in SC:
    if not d.get('rebuildable'): continue
    lb = {0: 0, 1: 1}.get(d['cls'], 3 if (d['q'], d['next_touch']) in noncubic else 2)
    ii = sorted(idx[s] for s in d['stretches'])
    rows.append(dict(kind='s', q=d['q'], lt=d['last_touch'], nt=d['next_touch'], a=ii[0], b=ii[-1], lb=lb, status='ok', cls=d['cls']))
known_bad = {(13, 9084), (17, 9084), (13, 48263), (17, 48264)}
for d in X:
    ii = sorted(idx[s] for s in d['stretches'])
    key = (d['q'], d['next_touch'])
    stt = 'bad' if key in known_bad else (done[key]['status'] if key in done else '?')
    rows.append(dict(kind='x', q=d['q'], lt=d['last_touch'], nt=d['next_touch'], a=ii[0], b=ii[-1], lb=1, status=stt, cls='?'))
import re as _re
_opn = {}
for _l in open(P + 'ops_d1560.txt', encoding='utf8'):
    _m = _re.match(r'(\d+)\t(\S+)(.*)', _l)
    if _m: _opn[int(_m.group(1))] = (_m.group(2), [int(x) for x in _re.findall(r'\bq(\d+)', _m.group(3))])
_nh = 0
for r in rows:
    nm, qs = _opn[r['nt']]
    r['end'] = nm if nm != 'CX' else ('CX-target' if qs[-1] == r['q'] else 'CX-control')
    if nm == 'HMR':
        # the circuit HMRs this value at nt, so it is determined there (else the HMR debt could not be repaid);
        # moving that HMR before the stretch frees the wire with no rebuild (diagonal reads ignored, as elsewhere)
        r['lb'] = 0; r['status'] = 'ok'; r['cls'] = 'drop'; _nh += 1
from collections import Counter as _C
print('instances by end op:', dict(_C(r['end'] for r in rows)), '; HMR-ended set to cost 0:', _nh, flush=True)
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
    with heavy('synth-xiter3'):
        snaps = S.replay(C, outcomes=None, snap_ops=tuple(pts))['snaps']
    for t in pts:
        Q = snaps.pop(t)
        full = None
        proj = [int.from_bytes(Q[j][words].tobytes(), 'little') for j in range(C.nq)]
        for r in rs:
            if r['nt'] != t: continue
            if r['status'] == '?':
                if full is None:
                    full = np.zeros(S.NX, dtype=np.uint64)
                    for j in range(C.nq): full |= S.unpack(Q[j]).astype(np.uint64) << np.uint64(j)
                nd = len(np.unique(full & ~np.uint64(1 << r['q'])))
                r['status'] = 'ok' if nd == S.NX else 'bad'; r['clash'] = int(S.NX - nd)
            if r['status'] == 'ok' and r['cls'] == '?':
                oth = [proj[j] for j in range(C.nq) if j != r['q']]
                prods = [oth[a] & oth[b] for a in range(len(oth)) for b in range(a + 1, len(oth))]
                r['cls'] = 1 if in_span([ONES] + oth + prods, proj[r['q']]) else 2
                r['lb'] = 1 if r['cls'] == 1 else 2
t0 = time.time(); it = 0
while True:
    it += 1
    v, sel, unc = dp()
    unk = [r for r in sel if r['kind'] == 'x' and (r['status'] == '?' or r['cls'] == '?')]
    print('iter %d: LB %.1f, %d evictions, %d x-register to test, uncovered %s (%.0fs)' % (it, v, len(sel), len(unk), unc, time.time() - t0), flush=True)
    if not unk or it > 80: break
    test(unk)
    print('   ', ' '.join('q%d@%d:%s/cls%s' % (r['q'], r['nt'], r['status'], r['cls']) for r in unk), flush=True)
print('== FINAL (HMR-ended spans free): LB %.1f paid, %d evictions, uncovered stretches %s' % (v, len(sel), unc), flush=True)
for r in sel:
    print('   %s q%-2d %5d..%5d covers %5d..%5d cls %s LB %d end %s' % (r['kind'], r['q'], r['lt'], r['nt'], st[r['a']], st[r['b']], r['cls'], r['lb'], r['end']), flush=True)
