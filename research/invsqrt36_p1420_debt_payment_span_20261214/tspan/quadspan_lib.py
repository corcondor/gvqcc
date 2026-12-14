import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
def sample(NS, seed=4242):
    rng = np.random.default_rng(seed)
    xs = np.concatenate([np.arange(1, 1025), rng.choice(np.arange(1025, S.NX + 1), NS - 1024, replace=False)])
    return np.sort(xs).astype(np.uint64)

def snap_run(C, xs, seed, times):
    ops = C.ops; NQ = C.nq
    """state of all wires right BEFORE each op index in `times` (only depth-0 points are requested)."""
    NW = len(xs) // 64; ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
    r = np.random.default_rng(seed)
    Q = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True; out = {}; ts = set(times)
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if k in ts: out[k] = Q.copy()
        if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION': cur = stack.pop(); continue
        if not (cur and (cond < 0 or bool(B[cond]))): continue
        if name == 'HMR': Q[a[0]] = 0; B[bb[0]] = bool(r.integers(2)) if seed else False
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
    if len(ops) in ts: out[len(ops)] = Q.copy()
    return out

