"""For each evicted value of the 5-eviction cover, at the op where it is next needed, test whether it is
affine / quadratic in the other 35 wires (projection on all x<=4096 + 192 random words; a 'not in span' answer is
exact, an 'in span' answer is re-checked on all inputs at the end).  Also report the free slots among the others."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
W = S.W
rng = np.random.default_rng(20261218)
words = np.unique(np.concatenate([np.arange(64), rng.choice(np.arange(64, W - 1), 192, replace=False)]))
nb = len(words) * 64
ONES = (1 << nb) - 1
# (label, wire, op where it is needed)  - state is taken just BEFORE that op
PROBES = [('q25@391', 25, 391), ('q28@9085', 28, 9085), ('q28@13205', 28, 13205), ('q24@18232', 24, 18232), ('q28@48263', 28, 48263),
          ('q28@9078(before)', 28, 9078), ('q28@13190', 28, 13190), ('q28@48200', 28, 48200)]
want = sorted(set(p[2] for p in PROBES))
snap = {}
prev = [None]
def proj(plane):
    return int.from_bytes(plane[words].tobytes(), 'little')
state = [None]
def hook(k, qs, Q):
    # called after op k executes; record state BEFORE each wanted op = state after the previous executed op
    for t in want:
        if t not in snap and k >= t:
            snap[t] = state[0]
    state[0] = [proj(Q[q]) for q in range(C.nq)]
with heavy('evict-probe'):
    # initial state
    S.replay(C, outcomes=None, hook=hook)
def span_test(vecs, target):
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
        else: return False, len(piv)
    return True, len(piv)
out = {}
for lab, q, t in PROBES:
    P = snap[t]
    v = P[q]
    others = [P[j] for j in range(C.nq) if j != q]
    aff, r_oth = span_test([ONES] + others, v)
    quad, r2 = (None, None)
    if not aff:
        prods = [others[i] & others[j] for i in range(len(others)) for j in range(i + 1, len(others))]
        quad, r2 = span_test([ONES] + others + prods, v)
    free_slots = 36 - r_oth          # among the 35 others + 1: rank deficiency -> slots freeable by CX
    out[lab] = dict(affine=aff, quadratic=quad, rank_others_plus1=r_oth, free_slots_among_others=free_slots, rank_deg2_space=r2)
    print(lab, out[lab], flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'evict_probe.json'), 'w'), indent=1)
