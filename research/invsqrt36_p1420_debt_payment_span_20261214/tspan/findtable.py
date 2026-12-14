# Locate the 64-row coefficient table: at every depth-0 point of the forward pass, which wires hold a value that is a
# (non-trivial) function of the table address only (address = top 6 bits of the isqrt root after the leading one)?
# Light: 16,384-input sample, nothing stored per time except the per-wire verdict.
import sys, json, math
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
import quadspan_lib as QL

C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
xs = QL.sample(16384, 777)
xi = xs.astype(np.int64)
s = (np.floor(np.log2(xi) / 2)).astype(np.int64)
mm = xi << (2 * (10 - s))
rt = np.floor(np.sqrt(mm.astype(np.float64))).astype(np.int64)
rt -= (rt * rt > mm); rt += ((rt + 1) * (rt + 1) <= mm)
addr = (rt >> 4) & 63
order = np.argsort(addr, kind='stable'); starts = np.flatnonzero(np.r_[True, np.diff(addr[order]) != 0])
abits = [((addr >> j) & 1).astype(bool) for j in range(6)]

def is_addr_fn(bits):
    b = bits[order].astype(np.int8)
    mn = np.minimum.reduceat(b, starts); mx = np.maximum.reduceat(b, starts)
    return bool(np.all(mn == mx))

def verdict(bits):
    if not bits.any() or bits.all(): return None
    if not is_addr_fn(bits): return None
    for j in range(6):
        if np.array_equal(bits, abits[j]) or np.array_equal(bits, ~abits[j]): return 'a%d' % j
    return 'T'          # non-trivial function of the address

NW = len(xs) // 64; ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
Q = np.zeros((NQ, NW), np.uint64)
for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
B = np.zeros(C.nb + 8, bool); stack = []; cur = True
depth = 0; prev = {}; events = []
LO, HI = int(sys.argv[1]) if len(sys.argv) > 1 else 0, int(sys.argv[2]) if len(sys.argv) > 2 else 7440
for k, (ln, name, a, bb, cond, n) in enumerate(ops):
    if k > HI: break
    if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and bool(B[cond]); depth += 1; continue
    if name == 'POP_CONDITION': cur = stack.pop(); depth -= 1; continue
    if not (cur and (cond < 0 or bool(B[cond]))): continue
    if name == 'HMR': Q[a[0]] = 0; B[bb[0]] = False
    elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
    elif name == 'BIT_STORE0': B[bb[0]] = False
    elif name == 'BIT_STORE1': B[bb[0]] = True
    elif name == 'X': Q[a[0]] ^= ALL
    elif name == 'CX': Q[a[1]] ^= Q[a[0]]
    elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
    elif name == 'CSWAP':
        d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
    elif name == 'SWAP':
        t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
    elif name == 'R': Q[a[0]] = 0
    else: continue
    if k < LO or depth: continue
    mod = {'X': [0], 'CX': [1], 'CCX': [2], 'CSWAP': [1, 2], 'SWAP': [0, 1], 'HMR': [0], 'R': [0]}.get(name, [])
    for i in mod:
        w = a[i]
        v = verdict(np.unpackbits(Q[w].view(np.uint8), bitorder='little').astype(bool)[:len(xs)])
        if v != prev.get(w):
            events.append((k, ops[k][1], w, v)); prev[w] = v
# print a compact timeline of wires becoming / ceasing to be address functions
cur_T = set()
for (k, nm, w, v) in events:
    if v == 'T': cur_T.add(w)
    else: cur_T.discard(w)
    if v is not None or nm == 'CCX':
        print('%5d %-5s q%-2d -> %s   [T-wires now: %s]' % (k, nm, w, v, ','.join('q%d' % x for x in sorted(cur_T))))
json.dump(events, open('tspan/findtable_events.json', 'w'))
