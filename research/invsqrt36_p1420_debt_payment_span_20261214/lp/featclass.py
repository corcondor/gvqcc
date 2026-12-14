# Per exponent class: how do the two rotation features 7568 (Z^-1/16 level) and 7972 (Z^-1/8 level) behave?
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tools')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
C = S.load('parent.kmb')
with heavy('featclass'):
    r = S.replay(C)
    F = {k: np.unpackbits(pl.view(np.uint8), bitorder='little')[:S.NX].astype(bool) for (k, q, n, pl) in r['zpow']
         if Fraction(n, 1 << 127) % Fraction(1, 4) != 0}
    ang = {k: float(Fraction(n, 1 << 127)) for (k, q, n, pl) in r['zpow']}
    del r
xs = np.arange(1, S.NX + 1, dtype=np.int64); s = (np.floor(np.log2(xs) / 2)).astype(np.int64)
keys = sorted(F)
print('angles (Z power) by op:', {k: round(ang[k] - 2, 9) for k in keys})
for c in range(11):
    m = s == c
    row = ' '.join('%4.2f' % F[k][m].mean() for k in keys)
    print('s=%2d n=%7d | %s' % (c, m.sum(), row))
print('ops:', keys)
