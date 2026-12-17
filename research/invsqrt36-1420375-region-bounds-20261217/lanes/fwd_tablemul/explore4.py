# classify wires at given times by the smallest key they are a function of: D = V>>6 (7+1 bits), V>>3, V, (V, low9)
# and try to identify functions of D with bits of floor(2^K / D) / round(2^K/D^2) etc.
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/w_push10/numer')
import numpy as np
from lib import *
import model as M

T = Trace('fwd')
F = M.forward(T.xs)
V = F['V']; low9 = F['low9']; s = F['s']
valid = T.xs >= 64
D = V >> 6
keys = [('row', (V >> 7) & 63), ('D', D), ('V>>3', V >> 3), ('V', V), ('V,low9', V * 512 + low9)]


def fn_of(bits, key):
    k = key[valid]; b = bits[valid]
    o = np.argsort(k, kind='stable'); ks = k[o]; bs = b[o].astype(np.int8)
    st = np.flatnonzero(np.r_[True, np.diff(ks) != 0])
    mn = np.minimum.reduceat(bs, st); mx = np.maximum.reduceat(bs, st)
    return bool(np.all(mn == mx))


def cls(bits):
    b = bits[valid]
    if not b.any(): return '0'
    if b.all(): return '1'
    for nm, key in keys:
        if fn_of(bits, key):
            return nm
    return 'X'

for k in [int(a) for a in sys.argv[1].split(',')]:
    W = T.wires(k)
    print('=== before op %d' % k, ' '.join('q%d:%s' % (q, cls(W[q])) for q in range(36)))
