# MAP step 1: at given times, match every wire against bits of known quantities (x, m, rt, hh, s, addr).
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from lib import *

T = Trace('fwd')
Qn = quantities(T.xs)
feat = {}
for nm, nb in (('x', 22), ('m', 22), ('rt', 11), ('hh', 12), ('s', 4)):
    v = Qn[nm]
    for j in range(nb):
        feat['%s%d' % (nm, j)] = ((v >> j) & 1).astype(np.uint8)
for sv in range(11):
    feat['s==%d' % sv] = (Qn['s'] == sv).astype(np.uint8)
    feat['s>=%d' % sv] = (Qn['s'] >= sv).astype(np.uint8)
# hh-related: remainder variants
for nm in list(feat):
    pass
keys = list(feat)
F = np.stack([feat[k] for k in keys])
times = [int(a) for a in sys.argv[1].split(',')] if len(sys.argv) > 1 else [3513, 3881, 3897, 4930]
for k in times:
    W = T.wires(k)
    print('=== before op %d (%s)' % (k, OPS[k]))
    for q in range(W.shape[0]):
        w = W[q]
        if not w.any():
            print('  q%-2d = 0' % q); continue
        if w.all():
            print('  q%-2d = 1' % q); continue
        eq = np.flatnonzero((F == w).all(1)); ne = np.flatnonzero((F == (1 - w)).all(1))
        lab = [keys[i] for i in eq] + ['~' + keys[i] for i in ne]
        if not lab:
            # best agreement
            agree = (F == w).mean(1)
            i = int(np.argmax(np.maximum(agree, 1 - agree)))
            a = agree[i]
            lab = ['(best %s%s %.3f)' % ('' if a >= 0.5 else '~', keys[i], max(a, 1 - a))]
        print('  q%-2d  p1=%.3f  %s' % (q, w.mean(), ' '.join(lab[:6])))
