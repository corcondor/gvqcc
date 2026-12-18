"""Is each key evicted value a CUBIC function of the other 35 wires where it is needed again?
Projection (x<=4096 + 192 random words = 16,384 lanes) vs 1+35+595+6545 = 7,176 monomials.
'not in span' is exact; 'in span' is a candidate (to be checked on all inputs)."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
W = S.W
rng = np.random.default_rng(20261218)
words = np.unique(np.concatenate([np.arange(64), rng.choice(np.arange(64, W - 1), 192, replace=False)]))
NW = len(words)
PROBES = [('S@9085', 28, 9085), ('S@13205', 28, 13205), ('q24@18232', 24, 18232), ('q29@18214', 29, 18214), ('q34@17690', 34, 17690), ('V3@48263', 28, 48263)]
want = sorted(set(p[2] for p in PROBES)); snap = {}; state = [None]; wi = [0]
def hook(k, qs, Q):
    while wi[0] < len(want) and k >= want[wi[0]]:
        snap[want[wi[0]]] = state[0]; wi[0] += 1
    state[0] = np.stack([Q[q][words] for q in range(C.nq)])
with heavy('cubic-probe'):
    S.replay(C, outcomes=None, hook=hook)
ONES = np.full(NW, 0xFFFFFFFFFFFFFFFF, dtype=np.uint64)
def in_span(rows, target):
    A = rows.copy(); t = target.copy(); m = A.shape[0]
    alive = np.ones(m, dtype=bool)
    for w in range(NW):
        colw = A[:, w]
        for b in range(63, -1, -1):
            bit = np.uint64(1) << np.uint64(b)
            has = (colw & bit) != 0
            cand = np.flatnonzero(has & alive)
            if cand.size == 0:
                if t[w] & bit: return False
                continue
            p = cand[0]; alive[p] = False
            oth = np.flatnonzero(has); oth = oth[oth != p]
            if oth.size: A[oth] ^= A[p]
            if t[w] & bit: t ^= A[p]
            colw = A[:, w]
    return not t.any()
out = {}
for lab, q, t in PROBES:
    t0 = time.time()
    P = snap[t]; oth = [j for j in range(36) if j != q]
    mons = [ONES] + [P[j] for j in oth]
    mons += [P[i] & P[j] for a, i in enumerate(oth) for j in oth[a + 1:]]
    mons += [P[i] & P[j] & P[k] for a, i in enumerate(oth) for b, j in enumerate(oth[a + 1:], a + 1) for k in oth[b + 1:]]
    rows = np.stack(mons)
    r = in_span(rows, P[q])
    out[lab] = dict(cubic=bool(r), n_monomials=len(mons), sec=round(time.time() - t0, 1))
    print(lab, out[lab], flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cubic_probe.json'), 'w'), indent=1)
