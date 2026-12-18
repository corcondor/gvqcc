"""Is each evicted value a FUNCTION of the other 35 wires at its rebuild point (over all 3,133,452 inputs)?
If not, no circuit can rebuild it there -> that eviction is impossible, not merely expensive."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
PROBES = [('q25@391', 25, 391), ('S@9085', 28, 9085), ('S@13205', 28, 13205), ('q34@17690', 34, 17690),
          ('q24@18232', 24, 18232), ('q29@18214', 29, 18214), ('V3@48263', 28, 48263)]
want = sorted(set(p[2] for p in PROBES)); got = {}; state = [None]
def hook(k, qs, Q):
    for lab, q, t in PROBES:
        if lab not in got and k >= t:
            key = np.zeros(S.NX, dtype=np.uint64)
            for j in range(36):
                if j != q: key |= S.unpack(state[0][j]).astype(np.uint64) << np.uint64(j)
            got[lab] = (key, S.unpack(state[0][q]).astype(np.uint8))
    state[0] = [Q[q].copy() for q in range(C.nq)]
with heavy('determined'):
    S.replay(C, outcomes=None, hook=hook)
out = {}
for lab, q, t in PROBES:
    key, v = got.pop(lab)
    order = np.argsort(key, kind='stable'); ks = key[order]; vs = v[order]
    same = ks[1:] == ks[:-1]
    clash = same & (vs[1:] != vs[:-1])
    n_states = int(1 + (~same).sum())
    out[lab] = dict(determined=bool(not clash.any()), n_clashing_pairs=int(clash.sum()), n_distinct_other_states=n_states)
    print(lab, out[lab], flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'determined_probe.json'), 'w'), indent=1)
