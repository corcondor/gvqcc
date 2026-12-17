"""Affine redundancy of the live register: at sampled points (every Toffoli-class op and every HMR from op START),
compute zero wires and rank over GF(2) of {36 planes} U {all-ones} on all 3,133,452 inputs (padding masked).
free_affine = 37 - rank - (#zero wires)  -> extra wires obtainable by CX-only (affine) compression.
Run for the zero outcome vector and one random vector."""
import sys, json
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy

BASE = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/'
START = int(sys.argv[1]) if len(sys.argv) > 1 else 0
MASK = np.zeros(S.W, dtype=np.uint64)
MASK[:S.NX // 64] = S.ALL
if S.NX % 64:
    MASK[S.NX // 64] = np.uint64((1 << (S.NX % 64)) - 1)


RNG = np.random.default_rng(5)
SAMP = np.sort(RNG.choice(S.NX, 4096, replace=False))
SW, SB = (SAMP // 64).astype(np.int64), (SAMP % 64).astype(np.uint64)


def _rank_ints(vals):
    basis = {}
    r = 0
    for v in vals:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v; r += 1; break
    return r


def gf2_rank(planes):
    """exact rank over GF(2): sample filter (a true dependency always shows), full check if deficient"""
    sb = [int.from_bytes(np.packbits(((p[SW] >> SB) & np.uint64(1)).astype(np.uint8)).tobytes(), 'big') for p in planes]
    rs = _rank_ints(sb)
    if rs == len(planes):
        return rs
    return _rank_ints([int.from_bytes(p.tobytes(), 'little') for p in planes])


def run(C, outcomes, pts):
    Q = S.x_planes(C.nq, C.xreg)
    Bb = np.zeros(C.nb + 8, dtype=bool)
    cur = True; stack = []; hm = {k: i for i, k in enumerate(C.hmr)}
    out = {}
    ALL = S.ALL
    for k, (ln, name, a, bb, cond, n) in enumerate(C.ops):
        if k in pts:
            nz = [Q[i] & MASK for i in range(C.nq)]
            zero = sum(1 for p in nz if not p.any())
            rk = gf2_rank([p for p in nz if p.any()] + [MASK.copy()])
            out[k] = (zero, 37 - rk - zero)
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(Bb[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        if not (cur and (cond < 0 or Bb[cond])):
            continue
        if name == 'X': Q[a[0]] ^= ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name in ('Z', 'CZ', 'NEG', 'Z_POW', 'CCZ'): pass
        elif name in ('HMR', 'R'):
            r = int(outcomes[hm[k]]); Q[a[0]] = 0
            if name == 'HMR': Bb[bb[0]] = bool(r)
        elif name == 'BIT_INVERT': Bb[bb[0]] = not Bb[bb[0]]
        elif name == 'BIT_STORE0': Bb[bb[0]] = False
        elif name == 'BIT_STORE1': Bb[bb[0]] = True
        else: raise RuntimeError(name)
    return out


with heavy('rank scan'):
    C = S.load(BASE + 'parent.kmb')
    pts = set(k for k, o in enumerate(C.ops) if k >= START and o[1] in ('CCX', 'CCZ', 'CSWAP', 'HMR'))
    res0 = run(C, np.zeros(len(C.hmr), np.uint8), pts)
hist = {}
for k, (z, fa) in res0.items():
    hist[(z, fa)] = hist.get((z, fa), 0) + 1
print('points', len(res0), ' (zero wires, extra affine-free) histogram:', sorted(hist.items()))
aff = sorted(k for k, (z, fa) in res0.items() if fa > 0)
print('points with affine redundancy:', len(aff), aff[:80])
full = sorted(k for k, (z, fa) in res0.items() if z == 0 and fa == 0)
print('full-width points (no zero wire, no affine slack):', len(full))
json.dump({str(k): v for k, v in res0.items()}, open(BASE + 'quick/rank_scan_%d.json' % START, 'w'))
