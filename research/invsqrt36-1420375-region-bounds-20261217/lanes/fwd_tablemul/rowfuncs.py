# Is a 64-row table ever materialised?  Scan every modified wire in [T0,T1) for values that are functions of the
# row (V7..V12) or of D = V>>6 alone; classify as constant / single bit / affine / nonlinear and print the ANF degree.
import sys, itertools
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/w_push10/numer')
import numpy as np
from lib import *
import model as M
T = Trace('all')
F = M.forward(T.xs)
V = F['V']
valid = T.xs >= 64
def table_of(bits, key, nk):
    k = key[valid]; b = bits[valid].astype(np.int64)
    mn = np.full(nk, 2); mx = np.full(nk, -1)
    np.minimum.at(mn, k, b); np.maximum.at(mx, k, b)
    seen = mx >= 0
    if np.any(mn[seen] != mx[seen]): return None
    t = np.where(seen, mx, 0)
    return t, seen
def anf(t, n):
    a = t.copy() & 1
    for i in range(n):
        step = 1 << i
        for j in range(len(a)):
            if j & step: a[j] ^= a[j ^ step]
    return a
T0 = int(sys.argv[1]); T1 = int(sys.argv[2])
rowk = (V >> 7) & 63; Dk = (V >> 6) & 127
seen_any = {}
for i in np.flatnonzero((T.mk >= T0) & (T.mk < T1)):
    k = int(T.mk[i]); q = int(T.mw[i]); b = T.bits(T.mods[i])
    if not b[valid].any() or b[valid].all(): continue
    for nm, key, n in (('row', rowk, 6), ('D', Dk, 7)):
        r = table_of(b, key, 1 << n)
        if r is None: continue
        t, seen = r
        a = anf(t, n)
        deg = max((bin(m).count('1') for m in np.flatnonzero(a)), default=0)
        mons = [m for m in np.flatnonzero(a)]
        if deg >= 2:
            print('%5d %-24s q%-2d fn(%s) deg %d  #monomials %d  missing rows %d' % (k, OPS[k], q, nm, deg, len(mons), int((~seen).sum())))
        break
