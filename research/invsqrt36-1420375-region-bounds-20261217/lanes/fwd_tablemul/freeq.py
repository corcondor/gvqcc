# Free qubits in mirror windows: zero on every sampled input at the window start and not referenced by any op
# (conditional ones included) inside the window.  Also: the maximal free run around the window per qubit.
import sys, re
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from lib import Trace, OPS

T = Trace(__import__('os').environ.get('TTAG', 'mir'))
WINS = [tuple(int(v) for v in w.split('-')) for w in sys.argv[1:]] or [(14092, 14182), (14183, 14280), (14316, 14421)]
refs = {}
for k in range(T.T0, T.T1):
    for q in re.findall(r'\bq(\d+)\b', OPS[k]):
        refs.setdefault(int(q), []).append(k)
mk = T.mk


def zero_at(k):
    Q = T.state(k)
    return [q for q in range(Q.shape[0]) if not Q[q].any()]


for (s, e) in WINS:
    z = zero_at(s)
    free = []
    for q in z:
        r = refs.get(q, [])
        inside = [k for k in r if s <= k < e]
        if not inside:
            prev = max([k for k in r if k < s], default=None)
            nxt = min([k for k in r if k >= e], default=None)
            free.append((q, prev, OPS[prev] if prev is not None else '', nxt, OPS[nxt] if nxt is not None else ''))
    print('window [%d,%d): zero at start: %s' % (s, e, z))
    for f in free:
        print('   FREE q%d  last use before: %s %s | next use: %s %s' % f)
