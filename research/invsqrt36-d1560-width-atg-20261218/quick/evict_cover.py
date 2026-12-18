"""Systematic 35-wire probe.  Every parked scratch value-instance (wire, last_touch) that spans at least one
capacity-0 stretch is classified by the paid needed to recompute it where it is next needed:
  class 0: affine in the other 35 wires (free, and needs no slot)
  class 1: quadratic in the other 35 wires -> cost = AND-count of a representation (upper bound), needs 1 free slot
  class 2: degree >= 3 (cost >= 2, needs ancillas)
Projection: all x<=4096 plus 192 random 64-input words (a 'not in span' answer is exact)."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy
HERE = os.path.dirname(os.path.abspath(__file__))
LT = json.load(open(os.path.join(HERE, 'lifetimes_d1560.json')))
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
W = S.W
rng = np.random.default_rng(20261218)
words = np.unique(np.concatenate([np.arange(64), rng.choice(np.arange(64, W - 1), 192, replace=False)]))
NW = len(words)           # 64-bit words per projected vector
# value-instances
inst = {}
for r in LT['stretches']:
    for p in r['parked']:
        if p['x'] or p['next_touch'] is None: continue
        key = (p['q'], p['last_touch'])
        d = inst.setdefault(key, dict(q=p['q'], last_touch=p['last_touch'], next_touch=p['next_touch'], stretches=[]))
        d['stretches'].append(r['first'])
want = sorted(set(d['next_touch'] for d in inst.values()))
print('value-instances:', len(inst), ' distinct recompute points:', len(want), flush=True)
snap = {}
state = [None]
wi = 0
def hook(k, qs, Q):
    global wi
    while wi < len(want) and k >= want[wi]:
        snap[want[wi]] = state[0]; wi += 1
    state[0] = np.stack([Q[q][words] for q in range(C.nq)])     # (36, NW) uint64
with heavy('evict-cover'):
    S.replay(C, outcomes=None, hook=hook)
ONES = np.full(NW, 0xFFFFFFFFFFFFFFFF, dtype=np.uint64)

def solve(rows, target):
    """GF(2): is target in rowspace(rows)?  rows: (m, NW) uint64.  Returns (in_span, coeffs or None)."""
    m = rows.shape[0]
    A = rows.copy()
    T = np.zeros((m, (m + 63) // 64), dtype=np.uint64)          # combination tracking
    for i in range(m): T[i, i // 64] |= np.uint64(1) << np.uint64(i % 64)
    t = target.copy(); tc = np.zeros((m + 63) // 64, dtype=np.uint64)
    used = np.zeros(m, dtype=bool)
    for w in range(NW):
        for b in range(63, -1, -1):
            bit = np.uint64(1) << np.uint64(b)
            col = (A[:, w] & bit) != 0
            cand = np.where(col & ~used)[0]
            if len(cand) == 0: continue
            p = cand[0]; used[p] = True
            others = np.where(col)[0]; others = others[others != p]
            if len(others):
                A[others] ^= A[p]; T[others] ^= T[p]
            if t[w] & bit:
                t ^= A[p]; tc ^= T[p]
    if t.any(): return False, None
    coeffs = [i for i in range(m) if (int(tc[i // 64]) >> (i % 64)) & 1]
    return True, coeffs

res = []
for key, d in sorted(inst.items(), key=lambda kv: kv[1]['next_touch']):
    P = snap[d['next_touch']]
    q = d['q']
    oth = [j for j in range(C.nq) if j != q]
    rows = np.vstack([ONES[None, :], P[oth]])
    aff, _ = solve(rows, P[q])
    cls, cost = (0, 0) if aff else (None, None)
    if not aff:
        pairs = [(i, j) for a, i in enumerate(oth) for j in oth[a + 1:]]
        prod = np.stack([P[i] & P[j] for i, j in pairs])
        ok, co = solve(np.vstack([rows, prod]), P[q])
        if ok:
            # AND-count upper bound = rank/2 of the alternating matrix of the quadratic part
            nlin = 1 + len(oth)
            Mx = np.zeros((36, 36), dtype=np.uint8)
            for c in co:
                if c >= nlin:
                    i, j = pairs[c - nlin]; Mx[i, j] ^= 1; Mx[j, i] ^= 1
            # GF(2) rank
            R = Mx.copy(); r = 0
            for col in range(36):
                piv = [i for i in range(r, 36) if R[i, col]]
                if not piv: continue
                R[[r, piv[0]]] = R[[piv[0], r]]
                for i in range(36):
                    if i != r and R[i, col]: R[i] ^= R[r]
                r += 1
            cls, cost = 1, r // 2
        else:
            cls, cost = 2, None
    # free slots among the others at the recompute point
    _, _ = None, None
    d.update(cls=cls, cost=cost)
    res.append(d)
    print('q%-2d value since op %6s  needed at op %6d  covers %3d stretches  class %d  cost %s' % (q, d['last_touch'], d['next_touch'], len(d['stretches']), cls, cost), flush=True)
json.dump(res, open(os.path.join(HERE, 'evict_cover.json'), 'w'), indent=1)
