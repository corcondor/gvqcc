# where do q1/q15/q35/q8/q13 differ from rt9/rt7/rt3/rt1/s0 ?
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from lib import *

T = Trace('fwd')
Qn = quantities(T.xs)
W = T.wires(3897)
x = T.xs; rt = Qn['rt']; s = Qn['s']
for q, nm, v in ((1, 'rt9', (rt >> 9) & 1), (15, 'rt7', (rt >> 7) & 1), (35, 'rt3', (rt >> 3) & 1), (13, 's0', s & 1),
                 (8, 'rt1', (rt >> 1) & 1), (20, 'rt1', (rt >> 1) & 1), (12, 'rt2', (rt >> 2) & 1), (33, 'rt1', (rt >> 1) & 1)):
    bad = np.flatnonzero(W[q] != v)
    print('q%d vs %s: %d mismatches; x=%s ; s of mism: %s' % (q, nm, len(bad), x[bad][:12].tolist(), np.bincount(s[bad], minlength=11).tolist()))
# exponent encoding: joint values of q13,q17,q28,q30 by s
import collections
for sv in range(11):
    idx = np.flatnonzero(s == sv)
    j = collections.Counter((W[13][idx] + 2 * W[17][idx] + 4 * W[28][idx] + 8 * W[30][idx]).tolist())
    print('s=%2d n=%6d  (q13,q17,q28,q30) joint: %s' % (sv, len(idx), dict(j)))
