"""Identify the long-parked flag values (q28 V1/V2/V3, q24, q25) as functions of x."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
WANT = {9085: [28, 13, 17, 14, 15], 13205: [28, 14], 18232: [24, 22], 48263: [28, 13, 9], 391: [25, 21], 17653: [28, 17]}
got = {}
state = [None]
def hook(k, qs, Q):
    for t, ws in WANT.items():
        if t not in got and k >= t:
            got[t] = {q: S.unpack(state[0][q]).copy() for q in ws}
    state[0] = [Q[q].copy() for q in range(C.nq)]
with heavy('identify-flags'):
    S.replay(C, outcomes=None, hook=hook)
x = np.arange(1, S.NX + 1, dtype=np.int64)
L = np.floor(np.log2(x)).astype(np.int64)          # leading-bit position 0..21
cands = {}
for k in range(1, 23): cands['[x<2^%d]' % k] = (x < (1 << k))
cands['L odd'] = (L & 1) == 1
cands['L even'] = (L & 1) == 0
for k in range(5): cands['bit%d of L' % k] = ((L >> k) & 1) == 1
for k in range(22): cands['x bit %d' % k] = ((x >> k) & 1) == 1
def describe(v):
    v = v.astype(bool)
    hits = [nm for nm, c in cands.items() if np.array_equal(v, c) or np.array_equal(v, ~c)]
    return dict(weight=int(v.sum()), hits=hits[:5])
for t, d in sorted(got.items()):
    for q, v in d.items():
        print('before op %5d  q%-2d' % (t, q), describe(v))
# how does V1 relate to L, as a table: fraction of 1 per leading-bit position
for t, q in ((9085, 28), (13205, 28), (48263, 28), (18232, 24), (391, 25)):
    v = got[t][q].astype(bool)
    tab = [round(float(v[L == l].mean()), 3) for l in range(22)]
    print('P[value=1 | L=l] before op %d q%d:' % (t, q), tab)
