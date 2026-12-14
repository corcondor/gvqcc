# Is a parked wire an affine (GF2) function of the other live wires at a given time?  Exact over all x.
import sys
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
T = [int(a) for a in sys.argv[1].split(',')]
W = [int(a) for a in sys.argv[2].split(',')]
with heavy('redund'):
    r = S.replay(C, snap_ops=T)
ones = np.ones(S.NX, dtype=np.uint8)
pk = np.packbits(ones, bitorder='little')
pad = np.zeros(S.W * 8, dtype=np.uint8); pad[:len(pk)] = pk
ALL = pad.view(np.uint64)
def in_span(vecs, target):
    # GF(2) elimination on packed uint64 rows (full domain incl. padding lanes masked out by ALL already)
    M = [v.copy() for v in vecs] + [ALL.copy()]
    basis = []      # list of (word, bit, vec)
    for v in M:
        for (w, b, bv) in basis:
            if (v[w] >> np.uint64(b)) & np.uint64(1):
                v ^= bv
        nz = np.nonzero(v)[0]
        if len(nz):
            w = int(nz[0]); vv = int(v[w]); b = (vv & -vv).bit_length() - 1
            basis.append((w, b, v))
    t = target.copy()
    for (w, b, bv) in basis:
        if (t[w] >> np.uint64(b)) & np.uint64(1):
            t ^= bv
    return not t.any(), len(basis)
for t in T:
    Qs = r['snaps'][t] & ALL
    live = [q for q in range(36) if Qs[q].any()]
    for wq in W:
        if wq not in live:
            print('t', t, 'q%d not live' % wq); continue
        others = [Qs[q] for q in live if q != wq]
        ok, rk = in_span(others, Qs[wq])
        print('t', t, 'q%d affine in other %d live wires: %s (rank %d)' % (wq, len(others), ok, rk))
    # also: are the parked wires jointly redundant? test q13 given others minus all parked
