"""At the recompute points, which wires hold functions of L = floor(log2 x) only (exponent registers)?
And is the range flag determined by those wires?"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
POINTS = [9085, 13205, 15895, 17000, 18214, 18232, 48263]
got = {}; state = [None]
def hook(k, qs, Q):
    for t in POINTS:
        if t not in got and k >= t:
            got[t] = np.stack([S.unpack(state[0][q]) for q in range(C.nq)]).astype(np.uint8)
    state[0] = [Q[q].copy() for q in range(C.nq)]
with heavy('exp-wires'):
    S.replay(C, outcomes=None, hook=hook)
x = np.arange(1, S.NX + 1, dtype=np.int64)
L = np.floor(np.log2(x)).astype(np.int64)
for t in POINTS:
    V = got[t]
    fnL = []
    for q in range(C.nq):
        v = V[q].astype(np.int64)
        mn = np.full(22, 2); mx = np.full(22, -1)
        np.minimum.at(mn, L, v); np.maximum.at(mx, L, v)
        if np.all(mn == mx):
            fnL.append((q, ''.join(str(int(b)) for b in mn)))
    print('before op %5d: wires that are functions of L only (value for L=0..21):' % t)
    for q, s in fnL: print('     q%-2d %s' % (q, s))
