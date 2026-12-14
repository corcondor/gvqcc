# Merge scan: two conditional CCZ phase fixes (-1)^{c1 f1}, (-1)^{c2 f2} with f1 xor f2 = quadratic in the wires live at
# time k2 can be replaced by ONE CCZ under c1 xor c2 (+ Clifford q under c1).  Saving p1+p2-P(c1 xor c2).
import sys, json, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction as F
C = S.load('parent.kmb')
ops = C.ops
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
ccz = sorted(k for k in ct if ops[k][1] == 'CCZ')
NS = 8192
rng = np.random.default_rng(5)
idx = np.sort(rng.choice(S.NX, NS, replace=False))
wi, bi = idx // 64, (idx % 64).astype(np.uint64)
def samp(plane):
    return ((plane[wi] >> bi) & np.uint64(1)).astype(np.uint8)
snap = {}
with heavy('mergescan'):
    for s in [None] + [S.rand_outcomes(C, seed=t) for t in range(21, 33)]:
        need = [k for k in ccz if k not in snap]
        if not need:
            break
        for i in range(0, len(need), 12):
            part = need[i:i + 12]
            r = S.replay(C, outcomes=s, snap_ops=part, want_exec=True)
            for k in part:
                if r['ex'][k]:
                    Q = r['snaps'][k]
                    snap[k] = np.array([samp(Q[q]) for q in range(C.nq)], dtype=np.uint8)
            del r
        print('captured', len(snap), '/', len(ccz), flush=True)
def pack(v):
    return np.packbits(v, bitorder='little').view(np.uint64)
def basis_of(Wv):
    feats = [np.ones(NS, dtype=np.uint8)] + [Wv[q] for q in range(C.nq) if Wv[q].any()]
    live = [q for q in range(C.nq) if Wv[q].any()]
    for a, b in itertools.combinations(live, 2):
        feats.append(Wv[a] & Wv[b])
    piv = {}
    for f in feats:
        v = pack(f).copy()
        while True:
            nz = np.flatnonzero(v)
            if len(nz) == 0:
                break
            w = nz[0]; bit = int(v[w]) & -int(v[w]); pos = w * 64 + bit.bit_length() - 1
            if pos in piv:
                v ^= piv[pos]
            else:
                piv[pos] = v; break
    return piv
def in_span(piv, f):
    v = pack(f).copy()
    while True:
        nz = np.flatnonzero(v)
        if len(nz) == 0:
            return True
        w = nz[0]; bit = int(v[w]) & -int(v[w]); pos = w * 64 + bit.bit_length() - 1
        if pos in piv:
            v ^= piv[pos]
        else:
            return False
def fval(k):
    a = ops[k][2]
    Wv = snap[k]
    return Wv[a[0]] & Wv[a[1]] & Wv[a[2]]
def prob_xor(an1, an2):
    """exact P(c1 xor c2) for ANF guards over independent fair HMR coins"""
    vs = sorted(set(v for m in an1 + an2 for v in m))
    tot = 0
    for bits in itertools.product((0, 1), repeat=len(vs)):
        asg = dict(zip(vs, bits))
        c1 = sum(all(asg[v] for v in m) for m in an1) & 1
        c2 = sum(all(asg[v] for v in m) for m in an2) & 1
        tot += (c1 ^ c2)
    return F(tot, 2 ** len(vs))
ks = [k for k in ccz if k in snap]
hits = []
for k2 in ks:
    piv = basis_of(snap[k2])
    f2 = fval(k2)
    for k1 in ks:
        if k1 >= k2:
            continue
        f1 = fval(k1)
        if in_span(piv, f1 ^ f2):
            p1, p2 = F(ct[k1]['p']), F(ct[k2]['p'])
            px = prob_xor(ct[k1]['anf'], ct[k2]['anf'])
            hits.append((k1, k2, str(p1), str(p2), str(px), str(p1 + p2 - px)))
    print('k2', k2, 'rank', len(piv), 'hits so far', len(hits), flush=True)
print('HITS (k1, k2, p1, p2, P(xor), saving):')
for h_ in hits: print(h_)
json.dump(hits, open('cache_scan/mergescan_hits.json', 'w'))
