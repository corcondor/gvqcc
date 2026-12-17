# helpers over a sampled trace (trace.py): rebuild the state before any op, unpack planes, known quantities.
import numpy as np

LANE = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul/'
OPS = [l.rstrip('\n').split('\t')[1] for l in open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/ops.txt')]


class Trace:
    def __init__(self, tag='fwd'):
        z = np.load(LANE + 'trace_%s.npz' % tag)
        self.xs = z['xs'].astype(np.int64)
        self.st0 = z['st0']; self.T0 = int(z['T0']); self.T1 = int(z['T1'])
        self.mk = z['mk']; self.mw = z['mw']; self.mods = z['mods']
        self.NS = len(self.xs)
        self._cache_k = None

    def state(self, k):
        """state BEFORE op k (T0 <= k <= T1)"""
        Q = self.st0.copy()
        n = np.searchsorted(self.mk, k)       # mods with op index < k
        for i in range(n):
            Q[self.mw[i]] = self.mods[i]
        return Q

    def bits(self, plane):
        return np.unpackbits(plane.view(np.uint8), bitorder='little')[:self.NS].astype(np.uint8)

    def wires(self, k):
        Q = self.state(k)
        return np.stack([self.bits(Q[q]) for q in range(Q.shape[0])])


def isqrt_arr(m):
    r = np.floor(np.sqrt(m.astype(np.float64))).astype(np.int64)
    r -= (r * r > m); r += ((r + 1) * (r + 1) <= m)
    return r


def quantities(xs):
    x = xs.astype(np.int64)
    s = (np.floor(np.log2(x) / 2)).astype(np.int64)
    # guard float edge at powers of 4
    s -= (4 ** s > x); s += (4 ** (s + 1) <= x)
    m = x << (2 * (10 - s))
    rt = isqrt_arr(m)
    hh = m - rt * rt
    Q = dict(x=x, s=s, m=m, rt=rt, hh=hh, addr=(rt >> 4) & 63)
    return Q
