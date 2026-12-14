import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
# digit wires of the main division rows (targets of the last CCX of each row, in row order)
ops = [l.rstrip('\n').split('\t')[1] for l in open('ops.txt')]
rows_last = []
tof = [k for k, t in enumerate(ops) if t.split()[0] == 'CCX']
# a row ends with a CCX whose target is not one of the carry wires q21/q27
for k in tof:
    if 4900 <= k <= 6300:
        t = ops[k].split()
        if t[3] not in ('q21', 'q27'):
            rows_last.append((k, int(t[3][1:])))
print('main-division digit CCX:', len(rows_last), rows_last)
T = [6300, 7430]
with heavy('decode2'):
    r = S.replay(C, snap_ops=T)
x = np.arange(1, S.NX + 1, dtype=np.int64)
bl = np.floor(np.log2(x)).astype(np.int64) + 1
s = np.maximum(0, (22 - bl) // 2)
n = x << (2 * s)
Qs = r['snaps'][6300]
digs = [q for _, q in rows_last]
# the digit wires might be overwritten by later rows; read the latest occupant: use distinct wires in order of last write
order = []
for k, q in rows_last:
    if q in order: order.remove(q)
    order.append(q)
print('distinct digit wires in last-write order:', order)
bits = [S.unpack(Qs[q]).astype(np.int64) for q in order]
Qv = np.zeros(S.NX, dtype=np.int64)
for b in bits:
    Qv = (Qv << 1) | b
print('Qv range', Qv.min(), Qv.max())
ref = 1.0 / np.sqrt(n.astype(np.float64))
for K in range(30, 50):
    est = ref * 2.0 ** K
    rel = np.abs(Qv - est) / est
    if np.median(rel) < 0.02:
        print('K', K, 'median rel %.3e  max rel %.3e' % (np.median(rel), rel.max()))
lin = np.polyfit(ref, Qv.astype(np.float64), 1)
print('linear fit Qv ~ a*ref+b', lin)
np.save('Qv6300.npy', Qv)
