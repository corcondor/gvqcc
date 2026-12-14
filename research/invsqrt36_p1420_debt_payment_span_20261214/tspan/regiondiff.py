import sys, json, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
NS = 8192; NW = NS // 64
rng = np.random.default_rng(5)
xs = np.sort(np.concatenate([np.arange(1, 2049), rng.choice(np.arange(2049, S.NX + 1), NS - 2048, replace=False)])).astype(np.uint64)
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
def pack(bits): return np.packbits(bits.astype(np.uint8), bitorder='little').view(np.uint64)
def sim(stop_points, seed):
    r = np.random.default_rng(seed)
    Q = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True; snaps = {}
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if k in stop_points: snaps[k] = Q.copy()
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
    return snaps
pts = [int(v) for v in sys.argv[1:]]
for seed in (0, 3):
    sn = sim(set(pts), seed)
    for i in range(len(pts) - 1):
        A, Bq = sn[pts[i]], sn[pts[i + 1]]
        ch = [q for q in range(NQ) if not np.array_equal(A[q], Bq[q])]
        print('seed', seed, pts[i], '->', pts[i + 1], 'changed wires', ch, ' zero after:', [q for q in ch if not Bq[q].any()])
