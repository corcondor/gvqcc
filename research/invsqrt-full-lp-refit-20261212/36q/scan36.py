"""Search for a zero-cost selector for the merged 32nd rotation of the 36Q parent:
an affine GF(2) function of the 36 wires at some line n that matches the required
(flip) / banned sets of the parity-branch high-margin angle trials.
Affine span only changes at CCX/CSWAP/HMR/CCZ-free nonlinear writes, so we test there."""
import sys, json, gzip, random
import numpy as np
import os
PAR = os.environ['PARITY_DIR'].rstrip('/') + '/'  # research/invsqrt32-measured-parity-20261212 checkout
sys.path.insert(0, PAR + 'upstream')
from emit import parent_lines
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

def test(n):
    hits = []
    for s in sets:
        rows = small[:, s['si']]
        piv = {}  # pivot bit -> (rowmask, y)
        ok = True
        for c in range(rows.shape[1]):
            v = int(np.packbits(np.r_[rows[:, c], 1].astype(np.uint8), bitorder='little').view('<u8')[0]) if False else None
            v = 0
            col = rows[:, c]
            for j in np.flatnonzero(col): v |= 1 << int(j)
            v |= 1 << 36
            y = int(s['ys'][c])
            while v:
                b = v.bit_length() - 1
                if b in piv:
                    pv, py = piv[b]; v ^= pv; y ^= py
                else:
                    piv[b] = (v, y); break
            if not v and y:
                ok = False; break
        if not ok: continue
        # back-substitute one solution with free vars = 0
        sol = 0
        for b in sorted(piv):
            pv, py = piv[b]
            val = py ^ (bin(pv & sol & ~(1 << b)).count('1') & 1)
            if val: sol |= 1 << b
        f = ones if sol >> 36 & 1 else 0
        for j in range(36):
            if sol >> j & 1: f ^= q[j]
        free = 37 - len(piv)
        good = ((f ^ s['Y']) & s['M']) == 0
        hits.append((s['m'], s['seed'], free, good))
        print('line', n, 'm', s['m'], 'seed', s['seed'], 'free', free, 'full', good, 'sol', hex(sol), flush=True)
    return hits

rows = parent_lines(os.environ['PARENT_KMB'])  # recovered with recover.py, never committed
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
