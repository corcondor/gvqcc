# Scan conditional Toffoli-class phase fixes for pairs that share two control FUNCTIONS (as functions of x, at their own
# times).  Such pairs (-1)^{g1 A B C1} (-1)^{g2 A B C2} can be merged into one CCZ(A,B,g1C1+g2C2) costing P(g1 or g2).
import sys, json, hashlib, collections, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction as F
C = S.load('parent.kmb')
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
def h(v): return hashlib.blake2b(v.tobytes(), digest_size=10).hexdigest()
Q = S.x_planes(C.nq, C.xreg)
stackQ = []
info = {}
snap = {}
with heavy('fixpairs'):
    for k, (ln, name, a, bb, cond, n) in enumerate(C.ops):
        if name == 'PUSH_CONDITION': stackQ.append(Q.copy()); continue
        if name == 'POP_CONDITION': Q = stackQ.pop(); continue
        if k in ct and name in ('CCZ', 'CCX'):
            ctrl = a[:3] if name == 'CCZ' else a[:2]
            hs = []
            for q in ctrl:
                v = Q[q]; hs.append((h(v), h(v ^ S.ALL)))
            info[k] = (name, tuple(a), hs)
            snap[k] = {q: Q[q].copy() for q in range(C.nq)}
        if name == 'X': Q[a[0]] ^= S.ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name in ('HMR', 'R'): Q[a[0]] = 0
# pairs of CCZ fixes sharing two control functions (up to complement)
cz = [k for k in info if info[k][0] == 'CCZ']
print('conditional CCZ fixes:', len(cz), ' conditional CCX:', sum(1 for k in info if info[k][0] == 'CCX'))
def key(hp): return min(hp)
pairs = []
for k1, k2 in itertools.combinations(sorted(cz), 2):
    s1 = [key(x) for x in info[k1][2]]; s2 = [key(x) for x in info[k2][2]]
    common = set(s1) & set(s2)
    if len(common) >= 2:
        pairs.append((k1, k2, F(ct[k1]['p']), F(ct[k2]['p']), ct[k1]['anf'][:3], ct[k2]['anf'][:3]))
print('pairs sharing >=2 control functions:', len(pairs))
for p in pairs[:60]: print(p)
json.dump([[p[0], p[1]] for p in pairs], open('fixpairs.json', 'w'))
