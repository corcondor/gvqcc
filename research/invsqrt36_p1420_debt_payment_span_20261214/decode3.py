import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
T = [2783, 2802]
with heavy('decode3'):
    r = S.replay(C, snap_ops=T)
x = np.arange(1, S.NX + 1, dtype=np.int64)
bl = np.floor(np.log2(x)).astype(np.int64) + 1
s = np.maximum(0, (22 - bl) // 2)
n = x << (2 * s)
V = np.floor(np.sqrt(n.astype(np.float64))).astype(np.int64)
V = np.where((V + 1) ** 2 <= n, V + 1, V); V = np.where(V ** 2 > n, V - 1, V)
rr = n - V * V
Df = V >> 3
for t in T:
    Qs = r['snaps'][t]
    live = [q for q in range(36) if Qs[q].any()]
    print('t', t, 'live', live)
Qs = r['snaps'][2783]
order = [26, 20, 12, 33, 10, 5, 6, 11, 2, 19, 4, 3, 0, 32, 22, 31, 25, 29, 24, 8]
bits = {q: S.unpack(Qs[q]).astype(np.int64) for q in order}
# print per-wire correlations with candidate quantities' bits
cands = {'n': n, 'V': V, 'r': rr, 'Df': Df, 'Vlo': V & 7}
for q in order:
    b = bits[q]
    hits = []
    for nm, val in cands.items():
        for k in range(0, 23):
            vb = (val >> k) & 1
            if np.array_equal(vb, b): hits.append('%s%d' % (nm, k))
            elif np.array_equal(vb ^ 1, b): hits.append('~%s%d' % (nm, k))
    print('q%d' % q, 'mean %.3f' % b.mean(), hits[:6])
