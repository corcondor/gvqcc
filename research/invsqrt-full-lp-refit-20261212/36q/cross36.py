"""Selector from values that exist before and after the merged rotation, held in a free ancilla.
b' must lie in span(pre values on [n1,n2]) and in span(post values on [n2,n3]) as the same
function (checked on a large random sample, then on the full domain)."""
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
M0 = float(sys.argv[1]); RANK = int(sys.argv[2]); NB = int(sys.argv[3]); NE = int(sys.argv[4])
q0 = sorted((q for q in trials if q['m'] == M0), key=lambda q: q['n'])[RANK]
h = np.array(q0['h']); e = r + B @ h.astype('f'); mm = M0 - .0018
pos = t - abs(e) < mm; neg = t - abs(e + h[-1] * (1. - 2. * A[:, 27])) < mm
Y = np.where(pos, 1 - A[:, 27], A[:, 27]).astype(np.uint8)
rng = np.random.default_rng(5)
P = np.flatnonzero(pos); Nn = np.flatnonzero(neg)
R = np.concatenate([P, rng.choice(Nn, NB, replace=False)])
other = np.setdiff1d(np.arange(N), R)
E = rng.choice(other, NE, replace=False)
rowsel = np.concatenate([R, E]); nR = len(R); nS = len(rowsel)
print('m', M0, 'forced', len(P), 'banned', len(Nn), 'rows', nR, nS, flush=True)
xs = rowsel + 1
lines = parent_lines(os.environ['PARENT_KMB'])  # recovered with recover.py, never committed

def replay(callback):
    small = np.zeros((36, nS), np.uint8)
    for j in range(22): small[j] = (xs >> j) & 1
    stack = [True]; bits = set()
    for n, line in enumerate(lines, 1):
        op, *args = line.split()
        enable = stack[-1] and ("if" not in args or args[-1] in bits)
        if op == "PUSH_CONDITION": stack.append(enable); continue
        if op == "POP_CONDITION": stack.pop(); continue
        if not enable or op in ("REGISTER", "APPEND_TO_REGISTER"): continue
        if op == "BIT_INVERT": bits.symmetric_difference_update([args[0]]); continue
        if op == "HMR": bits.discard(args[1])
        idx = [int(a[1:]) for a in args if a.startswith("q")]
        tgt = None
        if op == "X": small[idx[0]] ^= 1
        elif op == "CX": small[idx[1]] ^= small[idx[0]]
        elif op == "CCX": small[idx[2]] ^= small[idx[0]] & small[idx[1]]; tgt = [idx[2]]
        elif op == "SWAP": a, b = idx; small[[a, b]] = small[[b, a]]
        elif op == "CSWAP":
            a, b = idx[1:]; sm = (small[a] ^ small[b]) & small[idx[0]]; small[a] ^= sm; small[b] ^= sm; tgt = [a]
        elif op == "HMR": small[idx[0]] = 0
        callback(n, small, tgt)

def vec(row):  # full column: [row on R∪E]
    return int.from_bytes(np.packbits(row, bitorder='little').tobytes(), 'little')
maskR = (1 << nR) - 1
ONES = (1 << nS) - 1
yR = vec(np.r_[Y[R], np.zeros(nS - nR, np.uint8)]) & maskR

# collect snapshots of wire values (on sample) at all times: store per nonlinear event the new value,
# and full wire state at chosen checkpoints.
events = []  # (n, newvalue_int)
checkpoints = {}
want = set()
free = [tuple(map(int, s.split(':'))) for s in sys.argv[5].split(',')]  # n1:n3:anc
for n1, n3, anc in free: want.add(n1)
def cb(n, small, tgt):
    if tgt:
        for tq in tgt: events.append((n, vec(small[tq])))
        if tgt[0] == 999: pass
    if n in want: checkpoints[n] = [vec(small[j]) for j in range(36)]
replay(cb)
print('events', len(events), flush=True)

def solve(n1, n2, n3):
    U = checkpoints[n1] + [ONES] + [v for (n, v) in events if n1 < n <= n2]
    Ep = [v for (n, v) in events if n2 < n <= n3]
    basis = {}
    def add(b, v):
        while v:
            p = v.bit_length() - 1
            if p in b: v ^= b[p]
            else: b[p] = v; return True
        return False
    for u in U: add(basis, u)
    dimU = len(basis)
    # K = span(Ep) ∩ U : reduce Ep against U-basis and Ep-residue basis, tracking original sums
    res_b = {}
    K = []
    for v in Ep:
        x, orig = v, v
        while x:
            p = x.bit_length() - 1
            if p in basis: x ^= basis[p]
            elif p in res_b: rx, ro = res_b[p]; x ^= rx; orig ^= ro
            else: res_b[p] = (x, orig); break
        if not x: K.append(orig)
    W2 = W2s[n2]
    C = W2 + [ONES] + K
    # solve restriction to R
    cb = {}
    for c in C:
        x, o = c & maskR, c
        while x:
            p = x.bit_length() - 1
            if p in cb: x ^= cb[p][0]; o ^= cb[p][1]
            else: cb[p] = (x, o); break
    x, o = yR, 0
    while x:
        p = x.bit_length() - 1
        if p in cb: x ^= cb[p][0]; o ^= cb[p][1]
        else: break
    return dimU, len(Ep), len(K), x == 0, o
W2s = {}
# second pass: wires at chosen n2 points
n2s = {}
for n1, n3, anc in free:
    evs = [n for (n, _) in events if n1 < n < n3]
    picks = sorted(set(evs[::max(1, len(evs) // 8)])) if evs else []
    n2s[(n1, n3, anc)] = picks
need = set(p for v in n2s.values() for p in v)
def cb2(n, small, tgt):
    if n in need: W2s[n] = [vec(small[j]) for j in range(36)]
replay(cb2)
for key, picks in n2s.items():
    n1, n3, anc = key
    for n2 in picks:
        dimU, nE, nK, ok, o = solve(n1, n2, n3)
        print(key, n2, 'dimU', dimU, 'post', nE, 'K', nK, 'match', ok, flush=True)
