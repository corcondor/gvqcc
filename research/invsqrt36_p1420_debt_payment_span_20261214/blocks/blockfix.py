# Compound phase-fix blocks: conditional regions (PUSH..POP, or single 'if b' ops) that contain Toffoli-class ops,
# leave all data unchanged and only apply a phase (-1)^g(x).  If g is a QUADRATIC form of the wires at some time t
# (after the condition is known), the whole block can be replaced by CZ/Z at t:  saving = p * (#Toffolis in block).
import sys, json, time, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
rng = np.random.default_rng(11)
xs = np.unique(np.concatenate([np.arange(1, 4097), rng.choice(np.arange(4097, S.NX + 1), 16384 - 4096, replace=False)]))
N = len(xs); NW = N // 64
def init_state():
    Sm = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg):
        Sm[q] = np.packbits(((xs >> i) & 1).astype(np.uint8), bitorder='little').view(np.uint64)
    return Sm
TOF = ('CCX', 'CCZ', 'CSWAP')
def apply(Sm, sign, name, a):
    if name == 'X': Sm[a[0]] ^= S.ALL
    elif name == 'CX': Sm[a[1]] ^= Sm[a[0]]
    elif name == 'CCX': Sm[a[2]] ^= Sm[a[0]] & Sm[a[1]]
    elif name == 'CCZ': sign ^= Sm[a[0]] & Sm[a[1]] & Sm[a[2]]
    elif name == 'CSWAP':
        d = (Sm[a[1]] ^ Sm[a[2]]) & Sm[a[0]]; Sm[a[1]] ^= d; Sm[a[2]] ^= d
    elif name == 'SWAP':
        t = Sm[a[0]].copy(); Sm[a[0]] = Sm[a[1]]; Sm[a[1]] = t
    elif name == 'Z': sign ^= Sm[a[0]]
    elif name == 'CZ': sign ^= Sm[a[0]] & Sm[a[1]]
    elif name == 'NEG': sign ^= S.ALL
    else: raise RuntimeError(name)
# ---- find candidate blocks
blocks = []
k = 0
depth = 0
while k < len(ops):
    nm = ops[k][1]
    if nm == 'PUSH_CONDITION' and depth == 0:
        j = k + 1; d = 1
        while d:
            if ops[j][1] == 'PUSH_CONDITION': d += 1
            elif ops[j][1] == 'POP_CONDITION': d -= 1
            j += 1
        body = list(range(k + 1, j - 1))
        ntof = sum(1 for i in body if ops[i][1] in TOF)
        bad = any(ops[i][1] in ('HMR', 'R', 'BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1', 'Z_POW') for i in body) or any(ops[i][1] in ('PUSH_CONDITION', 'POP_CONDITION') or ops[i][4] >= 0 for i in body)
        if ntof and not bad:
            blocks.append(dict(start=k, end=j - 1, body=body, cond=ops[k][4], ntof=ntof))
        k = j; continue
    if ops[k][4] >= 0 and nm == 'CCZ' and depth == 0:
        blocks.append(dict(start=k, end=k, body=[k], cond=ops[k][4], ntof=1))
    k += 1
print('candidate blocks:', len(blocks), ' toffolis inside:', sum(b['ntof'] for b in blocks))
# expected probability of each block = p of its first toffoli (from cond_tof)
for b in blocks:
    tk = [i for i in b['body'] if ops[i][1] in TOF][0]
    from fractions import Fraction
    b['p'] = float(Fraction(ct[tk]['p'])) if tk in ct else None
# ---- replay (zero outcomes) recording state at block starts and at cut times; compute g for data-identity blocks
cuts = list(range(7400, len(ops), 15))
starts = {b['start']: b for b in blocks}
Sm = init_state(); B = np.zeros(C.nb + 8, bool); cur = True; stack = []
snap = {}
gfun = {}
setter = {}    # bit -> last op index that wrote it (HMR / BIT_*)
for k2, (ln, name, a, bb, cond, n) in enumerate(ops):
    if k2 in starts:
        b = starts[k2]
        T = Sm.copy(); sg = np.zeros(NW, np.uint64)
        for i in b['body']:
            apply(T, sg, ops[i][1], ops[i][2])
        same = bool(np.array_equal(T, Sm))
        b['data_identity'] = same
        b['cond_set_at'] = setter.get(b['cond'], -1)
        if same:
            gfun[k2] = sg
    if k2 in cuts or k2 in starts:
        snap[k2] = Sm.copy()
    if name == 'PUSH_CONDITION':
        stack.append(cur); cur = cur and bool(B[cond]); continue
    if name == 'POP_CONDITION':
        cur = stack.pop(); continue
    if name in ('HMR', 'BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1'):
        setter[bb[0]] = k2
    if not (cur and (cond < 0 or B[cond])):
        continue
    if name in ('HMR', 'R'):
        Sm[a[0]] = 0
        if name == 'HMR': B[bb[0]] = False
    elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
    elif name == 'BIT_STORE0': B[bb[0]] = False
    elif name == 'BIT_STORE1': B[bb[0]] = True
    elif name in ('Z_POW',): pass
    else:
        apply(Sm, np.zeros(NW, np.uint64), name, a)
valid = [b for b in blocks if b.get('data_identity')]
print('data-identity blocks:', len(valid), ' expected paid inside: %.3f' % sum((b['p'] or 0) * b['ntof'] for b in valid))
pairs = list(itertools.combinations(range(NQ), 2))
ONES = np.full(NW, S.ALL)
def quad_test(Q, G):
    cols = [ONES] + [Q[q] for q in range(NQ)] + [Q[i] & Q[j] for i, j in pairs]
    M = np.stack(cols + G)
    nb = len(cols)
    for c in range(nb):
        v = M[c]
        nz = np.flatnonzero(v)
        if len(nz) == 0: continue
        w = int(nz[0]); x = int(v[w]); m = np.uint64(x & -x)
        sel = (M[:, w] & m) != 0; sel[c] = False
        M[sel] ^= v
    return [not M[nb + i].any() for i in range(len(G))]
hits = []
t0 = time.time()
for t in sorted(snap):
    act = [b for b in valid if b['cond_set_at'] < t and b['start'] not in [h['start'] for h in hits]]
    if not act: continue
    res = quad_test(snap[t], [gfun[b['start']] for b in act])
    for b, r in zip(act, res):
        if r:
            hits.append(dict(start=b['start'], end=b['end'], ntof=b['ntof'], p=b['p'], cut=t))
            print('HIT block %d-%d ntof %d p %s quadratic at %d' % (b['start'], b['end'], b['ntof'], b['p'], t), flush=True)
print('done %.0fs, hits %d' % (time.time() - t0, len(hits)))
json.dump(dict(blocks=[{k: v for k, v in b.items() if k != 'body'} for b in blocks], hits=hits), open('blocks/blockfix.json', 'w'), indent=1)
