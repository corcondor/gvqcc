import sys, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
with heavy('sbits'):
    r = S.replay(C, snap_ops=[8600, 19785])
x = np.arange(1, S.NX + 1, dtype=np.int64)
bl = np.floor(np.log2(x)).astype(np.int64) + 1
s = np.maximum(0, (22 - bl) // 2)
for t in (8600, 19785):
    Qs = r['snaps'][t]
    v = np.zeros(S.NX, dtype=np.int64)
    for i, q in enumerate((13, 17, 28)):
        v |= S.unpack(Qs[q]).astype(np.int64) << i
    print('t', t, 'joint (q13,q17,q28) values:', collections.Counter(v.tolist()))
    tab = collections.defaultdict(set)
    for sv, vv in zip(s[::97], v[::97]): tab[int(sv)].add(int(vv))
    print('  s -> (q13|q17<<1|q28<<2):', dict(sorted((k, sorted(vs)) for k, vs in tab.items())))
    for q in (9, 25, 29):
        b = S.unpack(Qs[q]).astype(np.int64)
        tab2 = collections.defaultdict(set)
        for sv, bb in zip(s[::97], b[::97]): tab2[int(sv)].add(int(bb))
        print('  q%d per s:' % q, dict(sorted((k, sorted(vs)) for k, vs in tab2.items())))
