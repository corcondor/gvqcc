# For given (wire, position) pairs, check across many outcome vectors that the wire value just before op `pos`
# is identical (branch independent).
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
xs = make_sample(4096, 9); NW = len(xs) // 64
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
pairs = [tuple(map(int, p.split(':'))) for p in sys.argv[1:]]
want = {}
for p in pairs: want.setdefault(p[1], []).append(p[0])
def sim(seed):
    r = np.random.default_rng(seed)
    Q = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True; got = {}
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if k in want:
            for q in want[k]: got[(q, k)] = Q[q].copy()
        if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION': cur = stack.pop(); continue
        ex = cur and (cond < 0 or bool(B[cond]))
        if not ex: continue
        if name == 'HMR': Q[a[0]] = 0; B[bb[0]] = bool(r.integers(2)) if seed else False
        elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
        elif name == 'BIT_STORE0': B[bb[0]] = False
        elif name == 'BIT_STORE1': B[bb[0]] = True
        elif name == 'X': Q[a[0]] ^= ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP': t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name == 'R': Q[a[0]] = 0
    return got
ref = sim(0)
bad = {p: 0 for p in pairs}
for s in range(1, 41):
    g = sim(s)
    for p in pairs:
        if not np.array_equal(g[p], ref[p]): bad[p] += 1
print(bad)
