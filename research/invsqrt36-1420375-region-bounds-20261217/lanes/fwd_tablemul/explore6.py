# test hypotheses for the dividend of the first division (op 2783) and the state around it
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/w_push10/numer')
import numpy as np
from lib import *
import model as M
T = Trace('all')
F = M.forward(T.xs)
V = F['V']; n = F['n']; rho = F['rho']; low9 = F['low9']
valid = T.xs >= 64
D = V >> 6; v = V & 63
cands = {}
def add(nm, val, nb=24):
    for j in range(nb):
        cands['%s_%d' % (nm, j)] = ((val >> j) & 1).astype(np.uint8)
R = 64 * n - 4096 * D * D
add('R', R); add('rho', rho); add('low9', low9, 9); add('V', V, 14)
for name, val in (('R2', R >> 1), ('Rodd', (64 * n - 4096 * (D | 0) ** 2))):
    add(name, val)
# odd-root variants (non-restoring remainders are relative to odd root)
Do = (D << 1) | 1
add('Ro', 256 * n - 4096 * Do * Do)      # remainder against D+1/2 (scaled)
keys = list(cands); Fm = np.stack([cands[k][valid] for k in keys])
for k in [int(a) for a in sys.argv[1].split(',')]:
    W = T.wires(k)
    print('=== before op %d (%s)' % (k, OPS[k]))
    for q in range(36):
        w = W[q][valid]
        if not w.any() or w.all(): continue
        eq = np.flatnonzero((Fm == w).all(1)); ne = np.flatnonzero((Fm == 1 - w).all(1))
        lab = [keys[i] for i in eq] + ['~' + keys[i] for i in ne]
        if not lab:
            ag = (Fm == w).mean(1); i = int(np.argmax(np.abs(ag - 0.5)))
            lab = ['(best %s%s %.3f)' % ('' if ag[i] > .5 else '~', keys[i], max(ag[i], 1 - ag[i]))]
        print('  q%-2d %s' % (q, ' '.join(lab[:5])))
