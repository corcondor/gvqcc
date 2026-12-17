# mirspan.py -- what do the mirror wires hold at op M (zero branch) in terms of the forward live planes at op K?
import sys, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy
K = int(sys.argv[1]); M = int(sys.argv[2])
rng = np.random.default_rng(3)
lanes = np.unique(np.concatenate([np.arange(3, 3000), rng.integers(3, S.NX, 9000)]))   # x >= 4
with heavy('fwd_isqrt mirspan'):
    C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb')
    r = S.replay(C, outcomes=None, snap_ops=[K, M])
    F = {q: S.unpack(r['snaps'][K][q])[lanes] for q in range(C.nq)}
    G = {q: S.unpack(r['snaps'][M][q])[lanes] for q in range(C.nq)}
xs = lanes + 1
basis_names = ['1'] + ['f%d' % q for q in range(C.nq) if F[q].any()] + ['x%d' % i for i in range(22)]
vecs = [np.ones(len(lanes), dtype=np.uint8)] + [F[q] for q in range(C.nq) if F[q].any()] + [((xs >> i) & 1).astype(np.uint8) for i in range(22)]
# gaussian elimination with tracking
Mx = np.array(vecs, dtype=np.uint8); n = len(vecs)
T = np.eye(n, dtype=np.uint8)
piv = []; r_ = 0
for c in range(Mx.shape[1]):
    rows = np.nonzero(Mx[r_:, c])[0]
    if len(rows) == 0: continue
    p = r_ + rows[0]
    Mx[[r_, p]] = Mx[[p, r_]]; T[[r_, p]] = T[[p, r_]]
    for i in np.nonzero(Mx[:, c])[0]:
        if i != r_: Mx[i] ^= Mx[r_]; T[i] ^= T[r_]
    piv.append(c); r_ += 1
    if r_ == n: break
def express(v):
    v = v.copy(); comb = np.zeros(n, dtype=np.uint8)
    for i, c in enumerate(piv):
        if v[c]: v ^= Mx[i]; comb ^= T[i]
    return (None if v.any() else [basis_names[j] for j in np.nonzero(comb)[0]])
out = {}
for q in range(C.nq):
    if not G[q].any(): continue
    e = express(G[q])
    out['q%d' % q] = e
    print('mirror q%d @%d =' % (q, M), e if e is not None else 'NOT in span(1, fwd live planes @%d, x bits)' % K)
json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/mirspan_%d_%d.json' % (K, M), 'w'))
