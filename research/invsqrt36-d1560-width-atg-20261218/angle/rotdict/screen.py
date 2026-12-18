"""Rotation REWIRING screen (zero paid): a Z_POW placed on wire q right after op k adds theta * v_{q,k}(x) to the
phase, so ANY deterministic wire value in the circuit can carry one of the 33 rotations.  Screen every such
plane c as
  S_j : replacement for rotation j (j = the 6 smallest |angle|)       -> any m > 58,803,291 lowers cost
  D2  : replacement for the 2 smallest rotations together (32 rots)  -> needs m >= ~18.2M
  A   : a 34th rotation                                              -> needs m >= ~172M
Screen value (other angles NOT refit; theta_c free):
  m(c) = min( min_{c=0} (tol-|r|),  (min_{c=1}(r+tol) - max_{c=1}(r-tol))/2 )
computed on a subset R of the most critical inputs => an OPTIMISTIC bound (no false negatives at this stage).
Determinism: a plane counts only if its fingerprint agrees in the zero, all-ones and seed-7 branches.
Usage: python -X utf8 -I angle/rotdict/screen.py
"""
import sys, os, json, time, hashlib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy

KMB = 'C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
B0 = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/binding'
OUT = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/rotdict'
NSUB = 60000

th = np.load(B0 + '/th.npy'); P = np.load(B0 + '/rot_planes.npy')
z = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/linearity/angle_basis.npz', allow_pickle=True)
tg, tl = S.targets()
err0 = (th - tg).view(np.int64).astype(np.float64)
tol = tl.astype(np.float64)
del th
M = 1 << 128
ang = np.array([((int(a) - M) if int(a) >= M // 2 else int(a)) / 2 ** 64 for a in z['col_n_angle']])
col_op = [int(v) for v in z['col_op']]; col_q = [int(v) for v in z['col_qubit']]
order = [int(j) for j in np.argsort(np.abs(ang))]
print('smallest rotations (j, op, q, angle/tol_min):', [(j, col_op[j], col_q[j], round(ang[j] / 6.21138291e8, 3)) for j in order[:6]])

def bitsof(j):
    return S.unpack(P[j]).astype(np.float64)

configs = {}
for j in order[:6]:
    configs['S%d' % j] = err0 - ang[j] * bitsof(j)
configs['D2'] = err0 - ang[order[0]] * bitsof(order[0]) - ang[order[1]] * bitsof(order[1])
configs['A'] = err0
need = {k: 58803291.0 for k in configs}; need['D2'] = 18.2e6; need['A'] = 172e6
# critical subset
R = set()
for k, r in configs.items():
    sl = tol - np.abs(r)
    R.update(np.argpartition(sl, NSUB)[:NSUB].tolist())
    print('config %s: min slack (plane removed, nothing added) %.4g' % (k, sl.min()))
R = np.array(sorted(R), dtype=np.int64)
print('critical subset |R| =', len(R))
U = {k: (r[R] + tol[R]) for k, r in configs.items()}
L = {k: (r[R] - tol[R]) for k, r in configs.items()}
del configs
wR = R >> 6; bR = (R & 63).astype(np.uint64)

def screen(plane):
    c = ((plane[wR] >> bR) & np.uint64(1)).astype(bool)
    n1 = int(c.sum())
    if n1 == 0 or n1 == len(c):
        return None
    out = {}
    for k in U:
        u, l = U[k], L[k]
        m0 = min(u[~c].min(), -l[~c].max())
        m1 = (u[c].min() - l[c].max()) / 2
        out[k] = float(min(m0, m1))
    return out

rng = np.random.default_rng(1218)
fpw = np.unique(np.concatenate([np.arange(16), rng.choice(S.W - 1, 240, replace=False)]))

def fp(plane):
    return hashlib.blake2b(plane[fpw].tobytes(), digest_size=8).hexdigest()

C = S.load(KMB)
depth = np.zeros(len(C.ops), dtype=np.int32); d = 0
for i, o in enumerate(C.ops):
    if o[1] == 'PUSH_CONDITION': d += 1
    elif o[1] == 'POP_CONDITION': d -= 1
    depth[i] = d
assert d == 0
res = {}
seen = {}
best = {k: [] for k in U}
with heavy('rotdict'):
    t0 = time.time()
    branches = {'zero': None, 'ones': S.rand_outcomes(C, seed=0, p=1.0), 's7': S.rand_outcomes(C, seed=7)}
    fps = {}
    for bname, outc in branches.items():
        F = {}
        if bname == 'zero':
            Q0 = S.x_planes(C.nq, C.xreg)
            for q in C.xreg:
                f = fp(Q0[q]); F[(-1, q)] = f
                if f not in seen:
                    seen[f] = screen(Q0[q]); res[(-1, q)] = f
            del Q0

        def hook(k, qs, Q, F=F, bname=bname):
            for q in qs:
                f = fp(Q[q]); F[(k, q)] = f
                if bname == 'zero' and f not in seen:
                    seen[f] = screen(Q[q]); res[(k, q)] = f
        S.replay(C, outc, hook=hook)
        fps[bname] = F
        print('branch %s: %d modifications, %d unique planes screened so far, %.0fs' % (bname, len(F), len(seen), time.time() - t0), flush=True)
    det = [key for key, f in fps['zero'].items() if fps['ones'].get(key) == f and fps['s7'].get(key) == f
           and (key[0] < 0 or (depth[key[0]] == 0 and C.ops[key[0]][4] < 0))]
    detset = set(det)
    print('deterministic positions:', len(det))
    # best positions per unique plane (first deterministic occurrence)
    firstpos = {}
    for key in sorted(det):
        f = fps['zero'][key]
        if f not in firstpos:
            firstpos[f] = key
    for f, key in firstpos.items():
        sc = seen.get(f)
        if sc is None:
            continue
        for k, v in sc.items():
            best[k].append((v, key[0], key[1], f))
    summary = {}
    for k in best:
        best[k].sort(reverse=True)
        top = best[k][:40]
        summary[k] = dict(need=need[k], n=len(best[k]), n_meeting_need=int(sum(1 for t in best[k] if t[0] > need[k])),
                          top=[dict(m=t[0], op=t[1], q=t[2], fp=t[3]) for t in top])
        print('%-4s need %.4g  candidates %d  meeting need (optimistic) %d  best %s' % (
            k, need[k], len(best[k]), summary[k]['n_meeting_need'], [(round(t[0] / 1e6, 2), t[1], t[2]) for t in top[:6]]), flush=True)
    json.dump(dict(order=order[:6], col_op=col_op, col_q=col_q, ang=ang.tolist(), nR=int(len(R)), summary=summary,
                   sec=round(time.time() - t0, 1)), open(OUT + '/screen.json', 'w'), indent=1)
print('done')
