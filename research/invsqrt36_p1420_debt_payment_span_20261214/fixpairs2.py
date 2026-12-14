# Generalized merge test: two conditional CCZ fixes share a 2-dim control SPACE span{A,B,1} (mod constants).
import sys, json, hashlib, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction as F
C = S.load('parent.kmb')
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
def h(v): return hashlib.blake2b(v.tobytes(), digest_size=10).hexdigest()
def hc(v): return min(h(v), h(v ^ S.ALL))
Q = S.x_planes(C.nq, C.xreg); stackQ = []; ctl = {}
with heavy('fixpairs2'):
    for k, (ln, name, a, bb, cond, n) in enumerate(C.ops):
        if name == 'PUSH_CONDITION': stackQ.append(Q.copy()); continue
        if name == 'POP_CONDITION': Q = stackQ.pop(); continue
        if k in ct and name in ('CCZ', 'CCX'):
            ctl[k] = (name, [Q[q].copy() for q in (a[:3] if name == 'CCZ' else a[:2])])
        if name == 'X': Q[a[0]] ^= S.ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name in ('HMR', 'R'): Q[a[0]] = 0
    # space signature for each pair of controls
    sig = {}
    for k, (nm, vs) in ctl.items():
        idxs = list(itertools.combinations(range(len(vs)), 2))
        sig[k] = {}
        for (i, j) in idxs:
            A, B = vs[i], vs[j]
            s = frozenset([hc(A), hc(B), hc(A ^ B)])
            sig[k][s] = (i, j)
ks = sorted(k for k in ctl if ctl[k][0] == 'CCZ')
found = []
for k1, k2 in itertools.combinations(ks, 2):
    com = set(sig[k1]) & set(sig[k2])
    if com: found.append((k1, k2, ct[k1]['p'], ct[k2]['p']))
print('CCZ pairs sharing a 2-dim control space (mod constants):', len(found))
for f in found: print(f, ct[f[0]]['anf'][:3], ct[f[1]]['anf'][:3])
# Also CCZ vs conditional CCX (a CCX target later erased acts like a phase product) -- report counts only
kx = sorted(k for k in ctl if ctl[k][0] == 'CCX')
fx = []
for k1 in ks:
    for k2 in kx:
        if set(sig[k1]) & set(sig[k2]): fx.append((k1, k2, ct[k1]['p'], ct[k2]['p']))
print('CCZ fix vs conditional CCX sharing a control space:', len(fx))
for f in fx[:40]: print(f)
