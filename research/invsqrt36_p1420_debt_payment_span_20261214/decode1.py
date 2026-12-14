import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
T = [2800, 3900, 4920, 6300, 7430]
with heavy('decode1'):
    r = S.replay(C, snap_ops=T)
x = np.arange(1, S.NX + 1, dtype=np.int64)
bl = np.floor(np.log2(x)).astype(np.int64) + 1
def wire(Qs, q):
    return S.unpack(Qs[q]).astype(np.int64)
def val(Qs, qs):          # qs[0] = LSB
    v = np.zeros(S.NX, dtype=np.int64)
    for i, q in enumerate(qs):
        v |= wire(Qs, q) << i
    return v
np.random.seed(1)
idx = np.random.choice(S.NX, 12, replace=False)
for t in T:
    Qs = r['snaps'][t]
    live = [q for q in range(36) if Qs[q].any()]
    print('t', t, 'live', live)
# divisor at 4920: bits q35 q16 q34 q18 q15 q14 q1 (LSB first) and remainder bits q6 q5 q10 q33 q12 q20 q8 q26 (+?)
Qs = r['snaps'][4920]
D = val(Qs, [35, 16, 34, 18, 15, 14, 1])
print('D range', D.min(), D.max(), 'distinct', len(np.unique(D)))
s = np.maximum(0, (22 - bl) // 2)
n = x << (2 * s)
print('n range', n.min(), n.max())
V = np.floor(np.sqrt(n.astype(np.float64))).astype(np.int64)
for sh in range(0, 9):
    m = (D == (V >> sh)).mean()
    if m > 0.01: print('D == V>>%d frac %.4f' % (sh, m))
for i in idx[:6]:
    print('x', x[i], 's', s[i], 'n', n[i], 'V', V[i], 'D', D[i], bin(D[i]))
