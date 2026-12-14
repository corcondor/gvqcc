# Is wire w a FUNCTION of the other live wires at time t (exact over all x)?  If yes, report how many distinct
# states, and test whether w is affine/quadratic in them.
import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
T = [int(a) for a in sys.argv[1].split(',')]
W = [int(a) for a in sys.argv[2].split(',')]
with heavy('determ'):
    r = S.replay(C, snap_ops=T)
for t in T:
    Qs = r['snaps'][t]
    live = [q for q in range(36) if S.unpack(Qs[q]).any()]
    bits = {q: S.unpack(Qs[q]).astype(np.uint64) for q in live}
    for wq in W:
        if wq not in live:
            print('t', t, 'q%d not live' % wq); continue
        oth = [q for q in live if q != wq]
        key = np.zeros(S.NX, dtype=np.uint64)
        for i, q in enumerate(oth):
            key |= bits[q] << np.uint64(i)
        order = np.argsort(key, kind='stable')
        ks = key[order]; vs = bits[wq][order]
        same = ks[1:] == ks[:-1]
        conflict = int(((vs[1:] != vs[:-1]) & same).sum())
        print('t', t, 'q%d: function of other %d live wires? %s  (conflicting adjacent pairs %d, distinct states %d)' % (
            wq, len(oth), conflict == 0, conflict, int((~same).sum()) + 1))
    # joint: are (q13,q17,q28) jointly determined by the rest?
    js = [q for q in W if q in live]
    oth = [q for q in live if q not in js]
    key = np.zeros(S.NX, dtype=np.uint64)
    for i, q in enumerate(oth):
        key |= bits[q] << np.uint64(i)
    val = np.zeros(S.NX, dtype=np.uint64)
    for i, q in enumerate(js):
        val |= bits[q] << np.uint64(i)
    order = np.argsort(key, kind='stable'); ks = key[order]; vs = val[order]
    same = ks[1:] == ks[:-1]
    print('t', t, 'joint', js, 'determined by the other %d wires:' % len(oth), int(((vs[1:] != vs[:-1]) & same).sum()) == 0)
