# MAP: where do the 44Q-model quantities (V, low9, N15, c15, W, digits ...) live in the 36Q parent's forward pass?
# Sampled sim (65,536 inputs), hash-compare every modified wire against every candidate bit (and complement).
import sys, time, collections
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/w_push10/numer')
import numpy as np
import invsim as S
from heavy import heavy
import model as M

NS = 65536
rng = np.random.default_rng(2024)
xs = np.concatenate([np.arange(1, 4097), rng.choice(np.arange(4097, S.NX + 1), NS - 4096, replace=False)])
xs = np.sort(xs).astype(np.uint64)
F = M.forward(xs.astype(np.int64))
s, n, V, rho, low9, row, N15, c15, W = (F[k] for k in ('s', 'n', 'V', 'rho', 'low9', 'row', 'N15', 'c15', 'W'))
Z = F['Z']
cand = {}
def addq(nm, v, nb):
    for j in range(nb):
        cand['%s%d' % (nm, j)] = ((v >> j) & 1).astype(np.uint8)
addq('V', V, 14); addq('low9_', low9, 9); addq('rho', rho, 15); addq('N', N15, 15); addq('W', W, 14); addq('Z', Z, 16)
addq('s', s, 4); addq('row', row, 6)
for j, d in enumerate(F['digs']):
    cand['d%d' % j] = d.astype(np.uint8)
addq('U', F['U'], 26)
# restrict comparisons to x >= 64 (normalisation differs for tiny x) via masking both sides
mask = (xs >= 64)
def pk(bits):
    return np.packbits(bits.astype(np.uint8) & mask, bitorder='little').view(np.uint64)
H = {}
Rh = np.random.default_rng(5).integers(1, 2 ** 63, size=NS // 64, dtype=np.uint64) | np.uint64(1)
def h(plane):
    return int((plane * Rh).sum(dtype=np.uint64))
mpk = pk(np.ones(NS, np.uint8))
for nm, b in cand.items():
    p = pk(b)
    if not p.any() or np.array_equal(p, mpk):
        continue
    H.setdefault(h(p), nm)
    H.setdefault(h(p ^ mpk), '~' + nm)
T1 = int(sys.argv[1]) if len(sys.argv) > 1 else 7436
t0 = time.time()
with heavy('fwd_tablemul scanq'):
    C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb')
    ops = C.ops; NW = NS // 64
    ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
    Q = np.zeros((C.nq, NW), np.uint64)
    for i, q in enumerate(C.xreg):
        Q[q] = np.packbits(((xs >> np.uint64(i)) & np.uint64(1)).astype(np.uint8), bitorder='little').view(np.uint64)
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True
    label = {q: None for q in range(C.nq)}
    out = []
    for k, (ln, name, a, bb, cond, nn) in enumerate(ops):
        if k >= T1: break
        if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION': cur = stack.pop(); continue
        if not (cur and (cond < 0 or bool(B[cond]))): continue
        tg = []
        if name in ('HMR', 'R'): Q[a[0]] = 0; tg = [a[0]]
        elif name == 'X': Q[a[0]] ^= ALL; tg = [a[0]]
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]; tg = [a[1]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]; tg = [a[2]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d; tg = [a[1], a[2]]
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t; tg = [a[0], a[1]]
        for q in tg:
            lab = H.get(h(Q[q] & mpk))
            if lab != label[q]:
                out.append((k, q, label[q], lab))
                label[q] = lab
with open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul/scanq.txt', 'w') as f:
    for (k, q, a, b) in out:
        f.write('%5d q%-2d %s -> %s\n' % (k, q, a, b))
print('done %.1fs, %d transitions' % (time.time() - t0, len(out)))
