# shared machinery: clean trajectory segments on a sample, GF(2) basis with combination tracking.
import sys, hashlib, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
def make_sample(NS=16384, seed=777):
    rng = np.random.default_rng(seed)
    xs = np.concatenate([np.arange(1, 4097), rng.choice(np.arange(4097, S.NX + 1), NS - 4096, replace=False)])
    return np.sort(xs).astype(np.uint64)
def pack(bits): return np.packbits(bits.astype(np.uint8), bitorder='little').view(np.uint64)
def run(C, xs, seed):
    ops = C.ops; NQ = C.nq; NW = len(xs) // 64
    ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
    r = np.random.default_rng(seed)
    Q = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True
    segs = {}; debts = {}; depth = np.zeros(len(ops) + 1, np.int16)
    for q in range(NQ): segs[(q, -1)] = Q[q].copy()
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        depth[k] = len(stack)
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        top = (len(stack) == 0) and cond < 0
        ex = cur and (cond < 0 or bool(B[cond]))
        if not ex: continue
        if name == 'HMR':
            if top: debts[k] = (a[0], Q[a[0]].copy())
            Q[a[0]] = 0
            B[bb[0]] = bool(r.integers(2)) if seed else False
            segs[(a[0], k)] = Q[a[0]].copy()
            continue
        if name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]; continue
        if name == 'BIT_STORE0': B[bb[0]] = False; continue
        if name == 'BIT_STORE1': B[bb[0]] = True; continue
        if name not in ('X', 'CX', 'CCX', 'CSWAP', 'SWAP', 'R'): continue
        if name == 'X': Q[a[0]] ^= ALL; tg = [a[0]]
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]; tg = [a[1]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]; tg = [a[2]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d; tg = [a[1], a[2]]
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t; tg = [a[0], a[1]]
        elif name == 'R': Q[a[0]] = 0; tg = [a[0]]
        for q in tg: segs[(q, k)] = Q[q].copy()
    depth[len(ops)] = 0
    return segs, debts, depth
def clean_segments(C, xs, seeds=(0, 11, 22)):
    runs = [run(C, xs, s) for s in seeds]
    keys = set(runs[0][0])
    for sg, _, _ in runs[1:]: keys &= set(sg)
    # segment boundaries must be computed per run; use union of starts across runs (conservative end times)
    starts = collections.defaultdict(set)
    for sg, _, _ in runs:
        for (q, t1) in sg: starts[q].add(t1)
    starts = {q: sorted(v) for q, v in starts.items()}
    import bisect
    out = []
    for key in keys:
        v = runs[0][0][key]
        if all(np.array_equal(v, sg[key]) for sg, _, _ in runs[1:]):
            q, t1 = key; L = starts[q]; i = bisect.bisect_right(L, t1)
            t2 = L[i] if i < len(L) else len(C.ops)
            out.append(dict(q=q, t1=t1, t2=t2, v=v))
    dkeys = set(runs[0][1])
    for _, d, _ in runs[1:]: dkeys &= set(d)
    debts = {}
    for k in dkeys:
        q, v = runs[0][1][k]
        if all(np.array_equal(v, d[k][1]) for _, d, _ in runs[1:]): debts[k] = (q, v)
    depth = runs[0][2]
    return out, debts, depth
class Basis:
    """RREF basis over GF(2) on packed rows; tracks each row as XOR of original vector ids (python int bitmask)."""
    def __init__(self, NW):
        self.NW = NW; self.rows = np.zeros((0, NW), np.uint64); self.piv = []; self.comb = []
    def _sel(self, v):
        if not self.piv: return np.zeros(0, bool)
        pw = np.array([p[0] for p in self.piv]); pb = np.array([p[1] for p in self.piv], np.uint64)
        return ((v[pw] >> pb) & np.uint64(1)).astype(bool)
    def reduce(self, v, want_comb=False):
        sel = self._sel(v)
        r = v ^ np.bitwise_xor.reduce(self.rows[sel], axis=0) if sel.any() else v.copy()
        if not want_comb: return r
        c = 0
        for i in np.nonzero(sel)[0]: c ^= self.comb[i]
        return r, c
    def add(self, v, vid):
        r, c = self.reduce(v, True); c ^= (1 << vid)
        nz = np.nonzero(r)[0]
        if len(nz) == 0: return False
        w = int(nz[0]); x = int(r[w]); b = (x & -x).bit_length() - 1
        if self.piv:
            col = ((self.rows[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool)
            if col.any():
                self.rows[col] ^= r
                for i in np.nonzero(col)[0]: self.comb[i] ^= c
        self.rows = np.vstack([self.rows, r[None, :]]); self.piv.append((w, b)); self.comb.append(c)
        return True
