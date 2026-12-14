import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
import math
C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
xs = np.sort(np.random.default_rng(4).choice(np.arange(1, S.NX + 1), 4096, replace=False)).astype(np.uint64)
NW = len(xs) // 64
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
stops = [int(a) for a in sys.argv[1].split(',')]
Q = np.zeros((NQ, NW), np.uint64)
for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
B = np.zeros(C.nb + 8, bool); stack = []; cur = True; snaps = {}
for k, (ln, name, a, bb, cond, n) in enumerate(ops):
    if k in stops: snaps[k] = Q.copy()
    if k > max(stops): break
    if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and bool(B[cond]); continue
    if name == 'POP_CONDITION': cur = stack.pop(); continue
    ex = cur and (cond < 0 or bool(B[cond]))
    if not ex: continue
    if name == 'HMR': Q[a[0]] = 0; B[bb[0]] = False
    elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
    elif name == 'BIT_STORE0': B[bb[0]] = False
    elif name == 'BIT_STORE1': B[bb[0]] = True
    elif name == 'X': Q[a[0]] ^= ALL
    elif name == 'CX': Q[a[1]] ^= Q[a[0]]
    elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
    elif name == 'CSWAP':
        d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
    elif name == 'SWAP': t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
def bits(Qs, q): return S.unpack(Qs[q])[:len(xs)].astype(np.int64) if False else np.unpackbits(Qs[q].view(np.uint8), bitorder='little')[:len(xs)].astype(np.int64)
def val(Qs, wires):  # little-endian list
    v = np.zeros(len(xs), np.int64)
    for i, q in enumerate(wires): v |= bits(Qs, q) << i
    return v
x = xs.astype(np.int64)
s = np.array([ (int(math.log(int(v), 4)) if v > 0 else 0) for v in x])
# normalized m = x * 4^(10 - s) so that m in [4^10, 4^11)
m = x * (4 ** (10 - s)); r = np.array([math.isqrt(int(v)) for v in m])
np.save('tspan/probe_x.npy', x)
for k in stops:
    Qs = snaps[k]
    for name, wires in [('D7', [1, 14, 15, 18, 34, 16, 35]), ('D7rev', [35, 16, 34, 18, 15, 14, 1])]:
        D = val(Qs, wires)
        print(k, name, 'distinct', len(set(D.tolist())), 'sample', list(zip(x[:6].tolist(), r[:6].tolist(), D[:6].tolist())))
        # relation to r
        for sh in range(0, 8):
            rr = r >> sh
            c = np.corrcoef(rr, D)[0, 1] if D.std() > 0 else 0
            if abs(c) > 0.9: print('   corr with r>>%d: %.4f' % (sh, c))
