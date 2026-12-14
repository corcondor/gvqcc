# net phase of a conditional block (run with its condition forced true), compared to the debt function
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
xs = make_sample(8192, 3); NW = len(xs) // 64
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
def sim_until(k_stop, seed):
    r = np.random.default_rng(seed)
    Q = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True
    for k in range(k_stop):
        ln, name, a, bb, cond, n = ops[k]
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
    return Q, B
def block_phase(Q0, B0, a, b, seed):
    """run ops a..b (block incl. PUSH/POP) with its outer condition true; return phase vector (bool packed) & const"""
    r = np.random.default_rng(seed)
    Q = Q0.copy(); B = B0.copy(); stack = []; cur = True; ph = np.zeros(NW, np.uint64); c = 0
    for k in range(a, b + 1):
        ln, name, aa, bb, cond, n = ops[k]
        if k == a and name == 'PUSH_CONDITION': stack.append(cur); continue   # force outer true
        if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION': cur = stack.pop(); continue
        ex = cur and (cond < 0 or bool(B[cond]))
        if not ex: continue
        if name == "HMR":
            o = bool(r.integers(2))
            if o: ph ^= Q[aa[0]]
            Q[aa[0]] = 0; B[bb[0]] = o
        elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
        elif name == 'X': Q[aa[0]] ^= ALL
        elif name == 'CX': Q[aa[1]] ^= Q[aa[0]]
        elif name == 'CCX': Q[aa[2]] ^= Q[aa[0]] & Q[aa[1]]
        elif name == 'CSWAP':
            d = (Q[aa[1]] ^ Q[aa[2]]) & Q[aa[0]]; Q[aa[1]] ^= d; Q[aa[2]] ^= d
        elif name == 'SWAP': t = Q[aa[0]].copy(); Q[aa[0]] = Q[aa[1]]; Q[aa[1]] = t
        elif name == 'Z': ph ^= Q[aa[0]]
        elif name == 'CZ': ph ^= Q[aa[0]] & Q[aa[1]]
        elif name == 'CCZ': ph ^= Q[aa[0]] & Q[aa[1]] & Q[aa[2]]
        elif name == 'NEG': c ^= 1
        elif name == 'Z_POW': raise RuntimeError('rotation in block')
    return ph, c, Q
k, a, b = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
for seed in (0, 5, 9):
    Q0, B0 = sim_until(k, seed)          # state just before HMR k
    v = Q0[ops[k][2][0]].copy()
    Q1 = Q0.copy(); Q1[ops[k][2][0]] = 0
    for s2 in (1, 2, 3):
        ph, c, Qe = block_phase(Q1, B0, a, b, 100 * seed + s2)
        same_data = all(np.array_equal(Qe[q], Q1[q]) for q in range(NQ))
        d = ph ^ v ^ (ALL if c else 0)
        print('seed', seed, s2, 'data-neutral', same_data, 'phase == debt ?', not d.any(), ' popcount diff', int(sum(bin(int(w)).count('1') for w in d)))
