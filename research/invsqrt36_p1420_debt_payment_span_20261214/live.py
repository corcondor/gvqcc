# live.py -- exact per-op live set (wire nonzero for some x) on the zero-coin branch, written as a compact table.
import sys, json
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
N = len(C.ops)
live = np.zeros(C.nq, dtype=bool); live[C.xreg] = True
rows = np.zeros((N + 1, C.nq), dtype=bool)
rows[0] = live
k_last = [0]
def hook(k, qs, Q):
    for q in qs:
        live[q] = bool(Q[q].any())
with heavy('live table'):
    # replay with a hook recording state after every executed op; non-executed ops keep previous
    cur = {'k': 0}
    def hk(k, qs, Q):
        hook(k, qs, Q)
        rows[k + 1] = live
    r = S.replay(C, hook=hk)
    del r
# forward-fill rows for ops that did not execute a modifying op
for k in range(1, N + 1):
    if not rows[k].any():
        rows[k] = rows[k - 1]
np.save('live_rows.npy', rows)
nlive = rows.sum(1)
print('min live', nlive.min(), 'max', nlive.max())
# free-wire histogram per region of 500 ops
for a in range(0, N, 500):
    seg = nlive[a:a + 500]
    print('%6d  min %2d  mean %.1f  max %2d' % (a, seg.min(), seg.mean(), seg.max()))
