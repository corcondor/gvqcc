# span1.py -- per-op GF(2)-span identification of every modified wire (sample of x) against candidate quantity bits.
import sys, collections
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
from invsim import _MODS

A = int(sys.argv[1]); B = int(sys.argv[2])
import os; XMIN = int(os.environ.get("XMIN", "4"))
EXTRA = sys.argv[3] if len(sys.argv) > 3 else ''
C = fsim.load()
rng = np.random.default_rng(5)
xs = np.unique(np.concatenate([np.arange(XMIN, 1200), rng.integers(XMIN, fsim.NX + 1, 30000)]))
n = len(xs)
qd = fsim.quantities(xs)
N = qd['N']; k = qd['k']
names = []; planes = []


def add(name, pl):
    names.append(name); planes.append(np.asarray(pl, dtype=np.uint8))


def addbits(name, v, nb):
    v = np.asarray(v, dtype=np.int64)
    for b in range(nb):
        add('%s%d' % (name, b), (v >> b) & 1)


add('1', np.ones(n, dtype=np.uint8))
addbits('N', N, 22)
addbits('k', k, 4)
for i in range(1, 11):
    add('k>=%d' % i, (k >= i))
NP = 20
NN = N << (2 * (NP - 11))
Q = np.zeros(n, dtype=np.int64); R = np.zeros(n, dtype=np.int64)
Rs, Ts, Qs = {}, {}, {}
for j in range(1, NP + 1):
    pair = (NN >> (2 * NP - 2 * j)) & 3
    T = 4 * R + pair - (4 * Q + 1)
    ok = T >= 0
    R = np.where(ok, T, 4 * R + pair)
    Q = 2 * Q + ok
    Rs[j] = R.copy(); Ts[j] = T.copy(); Qs[j] = Q.copy()
for j in range(2, NP + 1):
    add('r%d' % j, Qs[j] & 1)
Rn = np.zeros(n, dtype=np.int64); Qn = np.zeros(n, dtype=np.int64); Rns = {}
for j in range(1, NP + 1):
    pair = (NN >> (2 * NP - 2 * j)) & 3
    Rn = np.where(Rn >= 0, 4 * Rn + pair - (4 * Qn + 1), 4 * Rn + pair + (4 * Qn + 3))
    Qn = 2 * Qn + (Rn >= 0)
    Rns[j] = Rn.copy()
    assert (Qn == Qs[j]).all()
for j in range(1, NP + 1):
    addbits('Rn%d_' % j, Rns[j] & 0xFFFFFF, min(j + 3, 24))
if 'R' in EXTRA:
    for j in range(1, NP + 1):
        addbits('R%d_' % j, Rs[j], min(j + 2, 16))
if 'T' in EXTRA:
    for j in range(1, NP + 1):
        addbits('T%d_' % j, Ts[j] & 0xFFFF, min(j + 3, 16))
print('n candidates', len(names), 'samples', n, flush=True)


def packv(pl):
    return np.packbits(pl, bitorder='little').view(np.uint8)


nbytes = (n + 7) // 8
pad = (-nbytes) % 8


def pk(pl):
    b = np.packbits(pl.astype(np.uint8), bitorder='little')
    if pad:
        b = np.concatenate([b, np.zeros(pad, dtype=np.uint8)])
    return b.view(np.uint64).copy()


basis = []          # list of (pivot_word, pivot_mask, vec, combo)


def reduce(v, combo=0):
    v = v.copy()
    for (pw, pm, bv, bc) in basis:
        if v[pw] & pm:
            v ^= bv; combo ^= bc
    return v, combo


for i, pl in enumerate(planes):
    v, c = reduce(pk(pl), 1 << i)
    nz = np.flatnonzero(v)
    if len(nz) == 0:
        continue           # dependent candidate
    w = int(nz[0]); word = int(v[w]); m = word & (-word)
    basis.append((w, np.uint64(m), v, c))
print('basis rank', len(basis), flush=True)


def express(pl):
    v, c = reduce(pk(pl), 0)
    if v.any():
        return None
    out = [names[i] for i in range(len(names)) if (c >> i) & 1]
    return out


st = fsim.init_sample(C, xs)
fsim.run_sample(C, st, 0, A)
cur = {}
for q in range(C.nq):
    e = express(st[q])
    cur[q] = e


def fmt(e):
    if e is None:
        return '?'
    if not e:
        return '0'
    return '+'.join(e)


print('state at %d:' % A)
for q in range(C.nq):
    print('  q%d = %s' % (q, fmt(cur[q])))


def on_op(kk, s):
    ln, name, qa, bb, cond, nn = C.ops[kk]
    if name in _MODS:
        for i in _MODS[name]:
            q = qa[i]
            e = express(s[q])
            cur[q] = e
            print('%d %s -> q%d = %s' % (kk, name + ' ' + ' '.join('q%d' % t for t in qa), q, fmt(e)))


fsim.run_sample(C, st, A, B, on_op=on_op)
print('state at %d:' % B)
for q in range(C.nq):
    print('  q%d = %s' % (q, fmt(cur[q])))
