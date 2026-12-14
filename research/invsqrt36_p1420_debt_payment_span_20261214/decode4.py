import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
with heavy('decode4'):
    r = S.replay(C, snap_ops=[2783])
x = np.arange(1, S.NX + 1, dtype=np.int64)
bl = np.floor(np.log2(x)).astype(np.int64) + 1
s = np.maximum(0, (22 - bl) // 2)
n = x << (2 * s)
V = np.floor(np.sqrt(n.astype(np.float64))).astype(np.int64)
V = np.where((V + 1) ** 2 <= n, V + 1, V); V = np.where(V ** 2 > n, V - 1, V)
rr = n - V * V
Df = V >> 3
Qs = r['snaps'][2783]
order = [20, 12, 33, 10, 5, 6, 11, 2, 19, 4, 3, 0, 32, 22, 31, 25, 29]
val = np.zeros(S.NX, dtype=np.int64)
for q in order:
    val = (val << 1) | S.unpack(Qs[q]).astype(np.int64)
nb = len(order)
for signed in (False, True):
    v = val - ((val >> (nb - 1)) << nb) if signed else val
    feats = {'1': np.ones(S.NX), 'n': n, 'V': V, 'V2': V * V, 'r': rr, 'Df': Df, 'Df2': Df * Df, 'VDf': V * Df, 's': s, 'Vlo': V & 7, 'Vlo2': (V & 7) ** 2}
    A = np.stack([np.asarray(f, dtype=np.float64) for f in feats.values()], axis=1)
    coef, res, rk, sv = np.linalg.lstsq(A, v.astype(np.float64), rcond=None)
    pred = A @ coef
    err = v - pred
    print('signed' if signed else 'unsigned', 'resid std %.4g max %.4g' % (err.std(), np.abs(err).max()))
    print('   ', {k: round(c, 4) for k, c in zip(feats, coef)})
for i in [0, 1, 2, 3, 4, 100, 5000, 100000, 1000000, 2500000]:
    print(x[i], 's', s[i], 'n', n[i], 'V', V[i], 'r', rr[i], 'Df', Df[i], 'Vlo', V[i] & 7, 'reg', val[i], bin(val[i]))
