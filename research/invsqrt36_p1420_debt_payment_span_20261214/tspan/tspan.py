# Multi-cut ("trajectory") linear span test for phase debts.
# A debt (-1)^(b * v(x)) created by HMR at op k can be paid by classically-controlled Z gates applied at ANY later
# clean times t_i on wires q_i, if v = c0 XOR sum_i w_{q_i}(t_i)  (each w(t) a deterministic wire value).
# span{wire values at times >= k} = span{W(k+), products created after k, 1}  -> dimension ~ #Toffolis, small.
import sys, json, time, hashlib, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
NS = 16384; NW = NS // 64
rng = np.random.default_rng(777)
xs = np.concatenate([np.arange(1, 4097), rng.choice(np.arange(4097, S.NX + 1), NS - 4096, replace=False)])
xs = np.sort(xs).astype(np.uint64)
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
def pack(bits): return np.packbits(bits.astype(np.uint8), bitorder='little').view(np.uint64)
def h(v): return hashlib.blake2b(v.tobytes(), digest_size=12).digest()
def run(seed):
    """returns segs: dict (q, t1) -> (hash, vec) for top-level unconditional-segment starts, and hmr debts."""
    r = np.random.default_rng(seed)
    Q = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True
    segs = {}; debts = {}; dirty = set()   # dirty wires: modified by conditional/in-block data op and not yet known clean
    for q in range(NQ): segs[(q, -1)] = Q[q].copy()
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        top = (len(stack) == 0) and cond < 0
        ex = cur and (cond < 0 or bool(B[cond]))
        if name == 'HMR':
            if ex:
                if top: debts[k] = (a[0], Q[a[0]].copy())
                Q[a[0]] = 0
                B[bb[0]] = bool(r.integers(2)) if seed else False
                if top: segs[(a[0], k)] = Q[a[0]].copy()
            continue
        if name == 'BIT_INVERT':
            if ex: B[bb[0]] = not B[bb[0]]
            continue
        if name == 'BIT_STORE0':
            if ex: B[bb[0]] = False
            continue
        if name == 'BIT_STORE1':
            if ex: B[bb[0]] = True
            continue
        if name not in ('X', 'CX', 'CCX', 'CSWAP', 'SWAP', 'R'):
            continue
        if not ex:
            continue
        if name == 'X': Q[a[0]] ^= ALL; tg = [a[0]]
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]; tg = [a[1]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]; tg = [a[2]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d; tg = [a[1], a[2]]
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t; tg = [a[0], a[1]]
        elif name == 'R': Q[a[0]] = 0; tg = [a[0]]
        for q in tg:
            segs[(q, k)] = Q[q].copy()
    return segs, debts
t0 = time.time()
runs = [run(0), run(11), run(22)]
print('sim done %.0fs' % (time.time() - t0), 'segments', len(runs[0][0]), 'top-level HMR', len(runs[0][1]), flush=True)
# clean segments: same key and same value in all runs
keys = set(runs[0][0])
for sg, _ in runs[1:]: keys &= set(sg)
clean = []
for key in keys:
    v = runs[0][0][key]
    if all(np.array_equal(v, sg[key]) for sg, _ in runs[1:]):
        clean.append((key[1], key[0], v))
clean.sort(key=lambda z: z[0])
print('clean segments', len(clean), 'of', len(runs[0][0]))
# segment end times: next segment start on same wire
starts = collections.defaultdict(list)
for key in runs[0][0]: starts[key[0]].append(key[1])
for q in starts: starts[q].sort()
def seg_end(q, t1):
    L = starts[q]; i = L.index(t1)
    return L[i + 1] if i + 1 < len(L) else len(ops)
cleanseg = [(t1, seg_end(q, t1), q, v) for (t1, q, v) in clean]
# deterministic debts
dkeys = set(runs[0][1])
for _, d in runs[1:]: dkeys &= set(d)
debts = []
for k in sorted(dkeys):
    q, v = runs[0][1][k]
    if all(np.array_equal(v, d[k][1]) for _, d in runs[1:]) and v.any():
        debts.append((k, q, v))
print('deterministic nonzero top-level debts', len(debts))
# backward incremental RREF basis over segments alive after each debt time
class Basis:
    def __init__(self):
        self.rows = np.zeros((0, NW), np.uint64); self.piv = []   # pivot = (word, bit)
    def reduce(self, v):
        if not self.piv: return v.copy()
        pw = np.array([p[0] for p in self.piv]); pb = np.array([p[1] for p in self.piv], np.uint64)
        sel = ((v[pw] >> pb) & np.uint64(1)).astype(bool)
        if sel.any(): return v ^ np.bitwise_xor.reduce(self.rows[sel], axis=0)
        return v.copy()
    def add(self, v):
        r = self.reduce(v)
        nz = np.nonzero(r)[0]
        if len(nz) == 0: return False
        w = int(nz[0]); b = int(np.uint64(r[w]) & -np.uint64(r[w])).bit_length() - 1
        if self.piv:
            col = ((self.rows[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool)
            if col.any(): self.rows[col] ^= r
        self.rows = np.vstack([self.rows, r[None, :]]); self.piv.append((w, b))
        return True
basis = Basis(); basis.add(ALL.copy())
# segments sorted by end time descending; a segment is usable for debt k if its end > k (alive after HMR) and the
# usable window [max(t1,k+1), end) nonempty.
cleanseg.sort(key=lambda z: -z[1])
si = 0
res = []
for (k, q, v) in sorted(debts, key=lambda z: -z[0]):
    while si < len(cleanseg) and cleanseg[si][1] > k + 1:
        basis.add(cleanseg[si][3]); si += 1
    r = basis.reduce(v)
    res.append((k, q, bool(not r.any()), len(basis.piv)))
res.sort()
nin = sum(1 for z in res if z[2])
print('debts in multi-cut linear span: %d / %d' % (nin, len(res)), ' final basis dim', len(basis.piv), ' %.0fs' % (time.time() - t0))
json.dump(res, open('tspan/tspan_debts.json', 'w'))
