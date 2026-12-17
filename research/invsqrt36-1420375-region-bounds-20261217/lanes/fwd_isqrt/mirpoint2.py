# mirpoint2.py -- locate the mirror window where the 25 forward root planes (at op 2783) are all present on some wires
import sys, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy
K = 2783
LO, HI = 8520, 20644
with heavy('fwd_isqrt mirpoint2'):
    C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb')
    r = S.replay(C, outcomes=None, snap_ops=[K])
    F = r['snaps'][K]
    live = [q for q in range(C.nq) if F[q].any()]
    keyset = {}
    for q in live:
        keyset[F[q][1000:1064].tobytes()] = ('w%d' % q, 0)
        keyset[(F[q][1000:1064] ^ S.ALL).tobytes()] = ('w%d' % q, 1)
    best = []
    def hook(k, qs, Q):
        if not (LO <= k < HI): return
        found = {}
        nz = 0
        for q in range(C.nq):
            if not Q[q].any(): continue
            nz += 1
            v = keyset.get(Q[q][1000:1064].tobytes())
            if v: found[v[0]] = (q, v[1])
        if len(found) >= 18:
            best.append((k + 1, len(found), nz, found))
    S.replay(C, outcomes=None, hook=hook)
print('live at 2783:', len(live), live)
print("mirror ops with >= 18 planes:", len(best)); import collections; print(collections.Counter(b[1] for b in best)); mx = max([b[1] for b in best] or [0]); bb = [b for b in best if b[1] == mx]; print("max", mx, "at", bb[0][0] if bb else None, "..", bb[-1][0] if bb else None, "count", len(bb)); print("missing at first max:", sorted(set("w%d" % q for q in live) - set(bb[0][3])) if bb else None)
for b in best[:3] + best[-3:]:
    print(b[0], 'found', b[1], 'nonzero wires', b[2])
if best:
    # report the full mapping for the last full match
    fulls = [b for b in best if b[1] == len(live)]
    print('full matches', len(fulls), [b[0] for b in fulls][:10], [b[0] for b in fulls][-10:])
    if fulls:
        b = fulls[0]
        print('mapping at', b[0], {k: v for k, v in sorted(b[3].items())})
        json.dump(dict(op=b[0], nonzero=b[2], mapping=b[3], all_full=[x[0] for x in fulls]), open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/mirpoint2.json', 'w'))
if best:
    mx = max(b[1] for b in best)
    bb = [b for b in best if b[1] == mx]
    json.dump(dict(first=bb[0][0], last=bb[-1][0], mapping_first=bb[0][3], mapping_last=bb[-1][3], ops=[b[0] for b in bb]),
              open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/mirpoint2.json', 'w'))
    print('first map', bb[0][0], dict(sorted(bb[0][3].items(), key=lambda t: int(t[0][1:]))))
    print('last map', bb[-1][0], dict(sorted(bb[-1][3].items(), key=lambda t: int(t[0][1:]))))
    import itertools
    runs = []
    ops = [b[0] for b in bb]
    s = ops[0]; p = ops[0]
    for o in ops[1:]:
        if o != p + 1: runs.append((s, p)); s = o
        p = o
    runs.append((s, p)); print('runs of max', runs[:20])
