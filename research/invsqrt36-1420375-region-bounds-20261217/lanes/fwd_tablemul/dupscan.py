# Exact duplicate-product scan over the forward pass (sampled trace, 65,536 inputs incl. all x<=4096).
# For every CCX: product plane P = a&b at that op.  Report (1) CCX whose product equals another CCX's product
# (recomputation), (2) CCX whose product is already present on some wire (or its complement) at that time.
import sys, collections, hashlib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from lib import Trace, OPS

T = Trace('all')
Q = T.st0.copy()
mk, mw, mods = T.mk, T.mw, T.mods
ptr = 0
groups = collections.defaultdict(list)
avail = []
NW = Q.shape[1]
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
lo, hi = int(sys.argv[1]) if len(sys.argv) > 1 else 0, int(sys.argv[2]) if len(sys.argv) > 2 else 7436
for k in range(0, 7436):
    t = OPS[k].split()
    if t[0] == 'CCX' and ' if ' not in OPS[k]:
        a, b, c = [int(s[1:]) for s in t[1:4]]
        P = Q[a] & Q[b]
        if P.any():
            h = hashlib.blake2b(P.tobytes(), digest_size=12).hexdigest()
            groups[h].append(k)
            if lo <= k < hi:
                for q in range(Q.shape[0]):
                    if q in (a, b, c):
                        continue
                    if np.array_equal(Q[q], P):
                        avail.append((k, OPS[k], 'q%d' % q, 'equal'))
                    elif np.array_equal(Q[q] ^ ALL, P):
                        avail.append((k, OPS[k], 'q%d' % q, 'complement'))
    while ptr < len(mk) and mk[ptr] == k:
        Q[mw[ptr]] = mods[ptr]; ptr += 1
dups = [v for v in groups.values() if len(v) > 1]
print('CCX with nonzero product in [0,7436):', sum(len(v) for v in groups.values()), ' distinct products:', len(groups))
print('recomputed products (groups):', len(dups))
for v in dups:
    if any(lo <= k < hi for k in v):
        print('  ', [(k, OPS[k]) for k in v])
print('products already on a wire (in [%d,%d)): %d' % (lo, hi, len(avail)))
for r in avail[:40]:
    print('  ', r)
