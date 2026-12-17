# timeline of dependency classes (row / D / V>>3 / V / V,low9 / X) for every modified wire in [T0,T1)
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/w_push10/numer')
import numpy as np
from lib import *
import model as M
T = Trace('fwd')
F = M.forward(T.xs)
V = F['V']; low9 = F['low9']
valid = T.xs >= 64
keys = [('row', (V >> 7) & 63), ('D', V >> 6), ('V>>3', V >> 3), ('V', V), ('V,low9', V * 512 + low9)]
def fn_of(bits, key):
    k = key[valid]; b = bits[valid]
    o = np.argsort(k, kind='stable'); ks = k[o]; bs = b[o].astype(np.int8)
    st = np.flatnonzero(np.r_[True, np.diff(ks) != 0])
    return bool(np.all(np.minimum.reduceat(bs, st) == np.maximum.reduceat(bs, st)))
rowv = (V >> 7) & 63
abits = {('a%d' % j): ((rowv >> j) & 1).astype(np.uint8) for j in range(6)}
abits['V6'] = ((V >> 6) & 1).astype(np.uint8)
def cls(bits):
    b = bits[valid]
    if not b.any(): return '0'
    if b.all(): return '1'
    for nm, key in keys:
        if fn_of(bits, key):
            if nm in ('row', 'D'):
                for an, ab in abits.items():
                    if np.array_equal(bits[valid], ab[valid]): return an
                    if np.array_equal(bits[valid], 1 - ab[valid]): return '~' + an
            return nm
    return 'X'
T0 = int(sys.argv[1]); T1 = int(sys.argv[2])
Q = T.state(T0)
st = {q: cls(T.bits(Q[q])) for q in range(36)}
print('start', T0, ' '.join('q%d:%s' % (q, st[q]) for q in range(36)))
for i in np.flatnonzero((T.mk >= T0) & (T.mk < T1)):
    k = int(T.mk[i]); q = int(T.mw[i])
    c = cls(T.bits(T.mods[i]))
    if c != st[q] or OPS[k].startswith('CCX'):
        print('%5d %-22s q%-2d %s -> %s' % (k, OPS[k], q, st[q], c))
    st[q] = c
