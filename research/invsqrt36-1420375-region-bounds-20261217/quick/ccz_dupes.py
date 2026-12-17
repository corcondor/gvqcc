# Are any two conditional CCZ phase payments in the late mirror (16900-17600) paying the SAME cubic function of x?
# If f_i == f_j (all x, every outcome vector), b_i f_i + b_j f_j = (b_i^b_j) f_j and one CCZ disappears.
import sys, itertools, collections
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
ops = C.ops
tgt = [k for k, o in enumerate(ops) if o[1] == 'CCZ' and 16900 <= k <= 17600]
tgt += [k for k, o in enumerate(ops) if o[1] == 'CCZ' and 20480 <= k <= 20620]
print('CCZ ops', tgt)
res = {}
with heavy('ccz dupes'):
    for vec in range(4):
        out = None if vec == 0 else S.rand_outcomes(C, seed=100 + vec)
        r = S.replay(C, outcomes=out, snap_ops=tgt)
        for k in tgt:
            a = ops[k][2]; Q = r['snaps'][k]
            f = Q[a[0]] & Q[a[1]] & Q[a[2]]
            res.setdefault(k, []).append(f.copy())
        del r
# compare pairs (equality on every vector, padding lanes masked)
vm = np.zeros(S.W * 64, dtype=bool); vm[:S.NX] = True; mask = S.pack(vm[:S.NX])
def eq(a, b): return bool(np.array_equal(a & mask, b & mask))
for i, j in itertools.combinations(tgt, 2):
    same = all(eq(res[i][v], res[j][v]) for v in range(4))
    zero_xor = [int(np.bitwise_count((res[i][v] ^ res[j][v]) & mask).sum()) for v in range(4)]
    if same or min(zero_xor) < 50:
        print('pair', i, j, ops[i][1:5], ops[j][1:5], 'identical' if same else 'differ on %s lanes' % zero_xor)
for k in tgt:
    dep = [int(np.bitwise_count((res[k][v] ^ res[k][0]) & mask).sum()) for v in range(4)]
    print(k, C.lines[ops[k][0]-1], 'ones=%d' % int(np.bitwise_count(res[k][0] & mask).sum()), 'outcome-dependence lanes', dep)
