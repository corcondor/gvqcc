# Can a sparse conditional CCZ phase (-1)^{c f(x)} be applied at a LATER cut t (coin already known) where f is a quadratic
# polynomial of the wires live at t?  Then it becomes Clifford (CZ/Z) -> saves p.  Sample = union of supports + random.
import sys, json, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb'); ops = C.ops
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
sup = {int(k): v for k, v in json.load(open('cache_scan/cond_support.json')).items()}
targets = [k for k in sorted(ct) if ops[k][1] == 'CCZ' and sup.get(k, [10**9])[0] <= 20000]
print('sparse CCZ targets:', targets, [ct[k]['p'] for k in targets])
cuts = set()
for k in targets:
    step = 1 if k > 20000 else 20
    cuts |= set(range(k + 1, len(ops), step))
cuts = sorted(cuts)
print('cuts:', len(cuts))
with heavy('transport'):
    r = S.replay(C, snap_ops=targets, want_exec=True)
    got = {k: r['snaps'][k] for k in targets if r['ex'][k]}
    del r
    for s in [S.rand_outcomes(C, seed=t) for t in range(61, 75)]:
        need = [k for k in targets if k not in got]
        if not need: break
        r = S.replay(C, outcomes=s, snap_ops=need, want_exec=True)
        for k in need:
            if r['ex'][k]: got[k] = r['snaps'][k]
        del r
    F = {k: got[k][ops[k][2][0]] & got[k][ops[k][2][1]] & got[k][ops[k][2][2]] for k in got}
    u = np.zeros(S.W, np.uint64)
    for v in F.values(): u |= v
    rng = np.random.default_rng(3)
    idx = np.unique(np.concatenate([np.flatnonzero(S.unpack(u)), rng.choice(S.NX, 40000, replace=False)]))
    wi, bi = idx // 64, (idx % 64).astype(np.uint64)
    samp = lambda p: ((p[wi] >> bi) & np.uint64(1)).astype(np.uint8)
    FS = {k: samp(F[k]) for k in F}
    del got, F
    print('sample', len(idx), flush=True)
    # snapshots at cuts, sampled (zero-coin history; data values are history independent except conditional data ops)
    SN = {}
    for i in range(0, len(cuts), 400):
        part = cuts[i:i + 400]
        r = S.replay(C, snap_ops=part)
        for t in part:
            SN[t] = np.array([samp(r['snaps'][t][q]) for q in range(C.nq)], np.uint8)
        del r
NSn = len(idx)
def pack(v):
    b = np.packbits(v, bitorder='little'); b = np.concatenate([b, np.zeros((-len(b)) % 8, np.uint8)]); return b.view(np.uint64)
def lowpos(v):
    nz = np.flatnonzero(v)
    if len(nz) == 0: return -1
    w = nz[0]; x = int(v[w]); return w * 64 + ((x & -x).bit_length() - 1)
def basis_of(Wv):
    live = [q for q in range(C.nq) if Wv[q].any()]
    piv = {}
    for f in [np.ones(NSn, np.uint8)] + [Wv[q] for q in live] + [Wv[a] & Wv[b] for a, b in itertools.combinations(live, 2)]:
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
hits = {}
for t in cuts:
    want = [k for k in FS if k < t and k not in hits and (k > 20000 or t % 20 == (k + 1) % 20)]
    if not want: continue
    piv = basis_of(SN[t])
    for k in want:
        if in_span(piv, FS[k]):
            hits[k] = t
            print('HIT: CCZ', k, 'p', ct[k]['p'], 'is quadratic at cut', t, flush=True)
print('done; hits', hits)
json.dump(hits, open('cache_scan/transport_hits.json', 'w'))
