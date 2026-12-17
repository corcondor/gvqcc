# MAP step 2: functional-dependency class of every modified wire value over [T0,T1):
#   A = function of the 6 address bits, R = function of the 11-bit root rt, RE = of (rt, E), RH = of (rt, hh), X = other.
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from lib import *

T = Trace('fwd')
Qn = quantities(T.xs)
x = T.xs; rt = Qn['rt']; s = Qn['s']; hh = Qn['hh']
E = np.minimum(10 - s, 7)
valid = s >= 3          # x<64 use a different normalisation (E saturates at 7)
keys = dict(A=Qn['addr'], R=rt, RE=rt * 8 + E, RH=rt * 8192 + hh, RHE=(rt * 8192 + hh) * 8 + E)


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
    for nm in ('A', 'R', 'RE', 'RH', 'RHE'):
        if fn_of(bits, keys[nm]):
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
print('end', T1, ' '.join('q%d:%s' % (q, st[q]) for q in range(36)))
