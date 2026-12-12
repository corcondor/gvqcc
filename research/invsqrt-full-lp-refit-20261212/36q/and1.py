"""Search for a zero-cost selector for the merged 32nd rotation of the 36Q parent:
an affine GF(2) function of the 36 wires at some line n that matches the required
(flip) / banned sets of the parity-branch high-margin angle trials.
Affine span only changes at CCX/CSWAP/HMR/CCZ-free nonlinear writes, so we test there."""
import sys, json, gzip, random
import numpy as np
import os
PAR = os.environ['PARITY_DIR'].rstrip('/') + '/'  # research/invsqrt32-measured-parity-20261212 checkout
sys.path.insert(0, PAR + 'upstream')
import kickmix as km
N = 3133452
D = np.load('basis.npz'); A = D['A']; t = D['tol']; r = D['err'].copy()
k = [i for i in range(33) if i not in (16, 27)] + [27]
B = np.ascontiguousarray(A[:, k], dtype=np.float32)
for i in (16, 27): r -= A[:, i] * D['w'][i] * 1e12
trials = json.loads(gzip.decompress(open(PAR + 'search.json.gz', 'rb').read()))['sparse']
margins = [float(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0.6, 1.05, 1.5]
per = int(sys.argv[3]) if len(sys.argv) > 3 else 3
sets = []
rng = random.Random(1)
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8), bitorder='little'), 'little')
for m in margins:
    for q in sorted((q for q in trials if q['m'] == m), key=lambda q: q['n'])[:per]:
        h = np.array(q['h']); e = r + B @ h.astype('f'); mm = m - .0018
        pos = t - abs(e) < mm; neg = t - abs(e + h[-1] * (1. - 2. * A[:, 27])) < mm
        assert not (pos & neg).any()
        Y = np.where(pos, 1 - A[:, 27], A[:, 27]).astype(np.uint8)
        P = np.flatnonzero(pos); Nn = np.flatnonzero(neg)
        samp = list(P) + rng.sample(list(Nn), 600)
        rng.shuffle(samp)
        sets.append(dict(m=m, seed=q['seed'], n=len(P), banned=len(Nn), M=pack(pos | neg), Y=pack(Y & (pos | neg)),
                         samp=np.array(samp), ys=Y[samp]))
if len(sys.argv)>4:
    Y=A[:,27].astype(np.uint8); samp=rng.sample(range(N),600); sets.append(dict(m=0,seed=-1,n=0,banned=N,M=(1<<N)-1,Y=pack(Y),samp=np.array(samp),ys=Y[samp]))
print("sets", [(s['m'], s['n'], s['banned']) for s in sets], flush=True)
allS = np.unique(np.concatenate([s['samp'] for s in sets]))
pos_in = {v: i for i, v in enumerate(allS)}
for s in sets: s['si'] = np.array([pos_in[v] for v in s['samp']])
xs = allS + 1
small = np.zeros((36, len(allS)), np.uint8)
for j in range(22): small[j] = (xs >> j) & 1
ones = (1 << N) - 1
x = np.arange(1, N + 1, dtype=np.uint32)
q = [pack(x >> j & 1) for j in range(22)] + [0] * 14


def gf2_basis(W):
    """row echelon of W (r x S uint8) -> list of (pivot, row)"""
    basis = []
    for v in W:
        v = v.copy()
        for p, b in basis:
            if v[p]: v ^= b
        nz = np.flatnonzero(v)
        if len(nz): basis.append((nz[0], v))
    return basis
def reduce(C, basis):
    C = C.copy()
    for p, b in basis:
        sel = C[:, p] == 1
        C[sel] ^= b
    return C
pairs = [(i, j) for i in range(36) for j in range(i + 1, 36)]
PI = np.array([p[0] for p in pairs]); PJ = np.array([p[1] for p in pairs])
found = []
def test(n):
    zero = [j for j in range(36) if q[j] == 0]
    for s in sets:
        W = np.r_[small[:, s['si']], np.ones((1, len(s['si'])), np.uint8)]
        basis = gf2_basis(W)
        y = s['ys'].astype(np.uint8)
        C = y[None, :] ^ (W[PI] & W[PJ])
        R = reduce(np.r_[y[None, :], C], basis)
        ok = np.flatnonzero(~R.any(1))
        for k in ok:
            # full check: solve affine part on all constrained rows using packed words
            i, j = (None, None) if k == 0 else pairs[k - 1]
            target = s['Y'] ^ ((q[i] & q[j]) & s['M'] if i is not None else 0)
            # find affine combination via sample solution then verify fully
            Wl = W.T.astype(np.uint8); yy = R[k]  # residual zero; recover coefficients
            A_ = np.c_[Wl, (y ^ (W[i] & W[j]) if i is not None else y)]
            r = 0; piv = []
            A_ = A_.copy()
            for c in range(37):
                pp = np.flatnonzero(A_[r:, c])
                if not len(pp): continue
                pp = pp[0] + r; A_[[r, pp]] = A_[[pp, r]]
                rr = np.flatnonzero(A_[:, c]); rr = rr[rr != r]; A_[rr] ^= A_[r]; piv.append(c); r += 1
                if r == len(A_): break
            sol = [c for t, c in enumerate(piv) if A_[t, -1]]
            f = 0
            for c in sol: f ^= (q[c] if c < 36 else ones)
            if i is not None: f ^= q[i] & q[j]
            good = ((f ^ s['Y']) & s['M']) == 0
            found.append((n, s['m'], s['seed'], (i, j), good, len(zero)))
            print('line', n, 'm', s['m'], 'seed', s['seed'], 'and', (i, j), 'full', good, 'free wires', len(zero), flush=True)

rows = str(km.Circuit.from_file(os.environ['PARENT_KMB'])).splitlines()
stack = [True]; bits = set(); ntest = 0
for n, line in enumerate(rows, 1):
    op, *args = line.split()
    enable = stack[-1] and ("if" not in args or args[-1] in bits)
    if op == "PUSH_CONDITION": stack.append(enable); continue
    if op == "POP_CONDITION": stack.pop(); continue
    if not enable or op in ("REGISTER", "APPEND_TO_REGISTER"): continue
    if op == "BIT_INVERT": bits.symmetric_difference_update([args[0]]); continue
    if op == "HMR": bits.discard(args[1])
    idx = [int(a[1:]) for a in args if a.startswith("q")]
    changed = False
    if op == "X": q[idx[0]] ^= ones; small[idx[0]] ^= 1
    elif op == "CX": q[idx[1]] ^= q[idx[0]]; small[idx[1]] ^= small[idx[0]]
    elif op == "CCX":
        q[idx[2]] ^= q[idx[0]] & q[idx[1]]; small[idx[2]] ^= small[idx[0]] & small[idx[1]]; changed = True
    elif op in ("SWAP", "CSWAP"):
        a, b = idx[-2:]
        if op == "SWAP":
            q[a], q[b] = q[b], q[a]; small[[a, b]] = small[[b, a]]
        else:
            m = (q[a] ^ q[b]) & q[idx[0]]; q[a] ^= m; q[b] ^= m
            sm = (small[a] ^ small[b]) & small[idx[0]]; small[a] ^= sm; small[b] ^= sm; changed = True
    elif op == "HMR": q[idx[0]] = 0; small[idx[0]] = 0; changed = True
    elif op in ("Z", "CZ", "CCZ", "Z_POW", "NEG"): pass
    else: raise ValueError(line)
    if changed:
        ntest += 1; test(n)
        if ntest % 500 == 0: print('progress', n, ntest, flush=True)
print('done', ntest)
