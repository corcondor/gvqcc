# full-precision screen of XOR-merges among conditional CCZ fixes, sample = union of supports + random inputs
import sys, json, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction as F
C = S.load('parent.kmb'); ops = C.ops
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
ccz = sorted(k for k in ct if ops[k][1] == 'CCZ')
full = {}
with heavy('mergefull'):
    for s in [None] + [S.rand_outcomes(C, seed=t) for t in range(41, 53)]:
        need = [k for k in ccz if k not in full]
        if not need: break
        for i in range(0, len(need), 6):
            part = need[i:i+6]
            r = S.replay(C, outcomes=s, snap_ops=part, want_exec=True)
            for k in part:
                if r['ex'][k]:
                    full[k] = r['snaps'][k].copy()
            del r
        print('captured', len(full), flush=True)
    np.save('cache_scan/ccz_snaps_keys.npy', np.array(sorted(full)))
    fv = {k: full[k][ops[k][2][0]] & full[k][ops[k][2][1]] & full[k][ops[k][2][2]] for k in full}
    sup = np.zeros(S.W, dtype=np.uint64)
    for k in fv:
        if int(np.unpackbits(fv[k].view(np.uint8)).sum()) < 300000:
            sup |= fv[k]
    supx = np.flatnonzero(S.unpack(sup))
    rng = np.random.default_rng(9)
    idx = np.unique(np.concatenate([supx, rng.choice(S.NX, 65536, replace=False)]))
    print('sample size', len(idx), flush=True)
    wi, bi = idx // 64, (idx % 64).astype(np.uint64)
    def samp(p): return ((p[wi] >> bi) & np.uint64(1)).astype(np.uint8)
    SN = {k: np.array([samp(full[k][q]) for q in range(C.nq)], dtype=np.uint8) for k in full}
    FV = {k: samp(fv[k]) for k in full}
    del full
NSn = len(idx)
def pack(v): 
    b = np.packbits(v, bitorder='little'); pad = (-len(b)) % 8
    return np.concatenate([b, np.zeros(pad, np.uint8)]).view(np.uint64)
def lowpos(v):
    nz = np.flatnonzero(v)
    if len(nz) == 0: return -1
    w = nz[0]; x = int(v[w]); return w * 64 + ((x & -x).bit_length() - 1)
def basis_of(Wv):
    live = [q for q in range(C.nq) if Wv[q].any()]
    feats = [np.ones(NSn, np.uint8)] + [Wv[q] for q in live] + [Wv[a] & Wv[b] for a, b in itertools.combinations(live, 2)]
    piv = {}
    for f in feats:
        v = pack(f).copy()
        while True:
            pz = lowpos(v)
            if pz < 0: break
            if pz in piv: v ^= piv[pz]
            else: piv[pz] = v; break
    return piv
def in_span(piv, f):
    v = pack(f).copy()
    while True:
        pz = lowpos(v)
        if pz < 0: return True
        if pz in piv: v ^= piv[pz]
        else: return False
def prob_xor(an1, an2):
    vs = sorted(set(v for m in an1 + an2 for v in m)); tot = 0
    for bits in itertools.product((0, 1), repeat=len(vs)):
        a = dict(zip(vs, bits))
        tot += (sum(all(a[v] for v in m) for m in an1) + sum(all(a[v] for v in m) for m in an2)) & 1
    return F(tot, 2 ** len(vs))
ks = sorted(SN)
selfq, hits = [], []
for k2 in ks:
    piv = basis_of(SN[k2])
    if in_span(piv, FV[k2]): selfq.append(k2)
    for k1 in ks:
        if k1 < k2 and in_span(piv, FV[k1] ^ FV[k2]):
            px = prob_xor(ct[k1]['anf'], ct[k2]['anf'])
            hits.append((k1, k2, ct[k1]['p'], ct[k2]['p'], str(px), str(F(ct[k1]['p']) + F(ct[k2]['p']) - px)))
print('self-quadratic CCZ (removable outright):', selfq)
print('merge hits:', len(hits))
for h in hits: print(h)
json.dump(dict(selfq=selfq, hits=hits), open('cache_scan/mergefull_hits.json', 'w'))
