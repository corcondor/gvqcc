# debtscan.py -- phase-debt relocation scan.
# For every conditional block (PUSH_CONDITION..POP_CONDITION) compute the +-1 phase P(x) it applies when executed.
# The block can be deleted and replaced by Clifford Z/CZ (classically controlled by the same condition) at a later
# time t' iff P lies in span{1, w_i(t'), w_i(t') w_j(t')} of the live wire functions at t'.  The span only changes at
# CCX / CSWAP / HMR, so it is tested at those change points.  Necessary condition on S random inputs; hits are then
# verified on all inputs by the caller.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from fractions import Fraction
path = sys.argv[1]
NS = int(sys.argv[2]) if len(sys.argv) > 2 else 1536
TMIN = int(sys.argv[3]) if len(sys.argv) > 3 else 0
NW = NS // 64
rng = np.random.default_rng(12345)
xs = np.sort(rng.choice(np.arange(1, S.NX + 1), NS, replace=False)).astype(np.uint64)
C = S.load(path)
nq = C.nq
ALLW = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
def pack(bits):
    return np.packbits(bits.astype(np.uint8), bitorder='little').view(np.uint64)
Q = np.zeros((nq, NW), dtype=np.uint64)
for i, q in enumerate(C.xreg):
    Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
TOF = ('CCX', 'CCZ', 'CSWAP')
# --- pass 1: walk ops; record change-point snapshots and block phases
snaps_t, snaps = [], []
blocks = []          # dict(start, end, cond_bits(list), phase(vec), const, ntof, ops, wire_ok, has_zpow, nested)
stack = []           # open blocks
bitmod = {}          # bit -> list of op indices where it's written
def apply_wires(Qw, name, a):
    if name == 'X':
        Qw[a[0]] ^= ALLW
    elif name == 'CX':
        Qw[a[1]] ^= Qw[a[0]]
    elif name == 'CCX':
        Qw[a[2]] ^= Qw[a[0]] & Qw[a[1]]
    elif name == 'CSWAP':
        d = (Qw[a[1]] ^ Qw[a[2]]) & Qw[a[0]]; Qw[a[1]] ^= d; Qw[a[2]] ^= d
    elif name == 'SWAP':
        t = Qw[a[0]].copy(); Qw[a[0]] = Qw[a[1]]; Qw[a[1]] = t
def phase_of(Qw, name, a):
    if name == 'Z': return Qw[a[0]].copy()
    if name == 'CZ': return Qw[a[0]] & Qw[a[1]]
    if name == 'CCZ': return Qw[a[0]] & Qw[a[1]] & Qw[a[2]]
    if name == 'NEG': return ALLW.copy()
    return None
snaps_t.append(-1); snaps.append(Q.copy())
for k, (ln, name, a, bb, cond, n) in enumerate(C.ops):
    if name == 'PUSH_CONDITION':
        blk = dict(start=k, cond=[cond], Qw=Q.copy(), Q0=Q.copy(), phase=np.zeros(NW, np.uint64), ntof=0, tofops=[],
                   has_zpow=False, nested=bool(stack), wire_ops=0)
        if stack:
            blk['cond'] = stack[-1]['cond'] + [cond]
        stack.append(blk); continue
    if name == 'POP_CONDITION':
        blk = stack.pop(); blk['end'] = k
        blk['wire_ok'] = bool(np.array_equal(blk['Qw'], blk['Q0']))
        del blk['Qw'], blk['Q0']
        blocks.append(blk)
        if stack:   # inner block phase also belongs to outer only under extra condition -> mark outer as nested-containing
            stack[-1]['has_inner'] = True
        continue
    if stack:
        blk = stack[-1]
        Qw = blk['Qw']
        if cond >= 0:
            blk.setdefault('inner_cond_ops', 0); blk['inner_cond_ops'] += 1
        ph = phase_of(Qw, name, a)
        if ph is not None:
            blk['phase'] ^= ph
        elif name == 'Z_POW':
            blk['has_zpow'] = True
        elif name in ('X', 'CX', 'CCX', 'CSWAP', 'SWAP'):
            apply_wires(Qw, name, a); blk['wire_ops'] += 1
        elif name in ('HMR', 'R', 'BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1'):
            blk['classical_or_meas'] = True
        if name in TOF:
            blk['ntof'] += 1; blk['tofops'].append(k)
        # outer blocks see inner ops too (nested) -- only the innermost tracks them here
        continue
    if name in ('BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1', 'HMR'):
        if bb: bitmod.setdefault(bb[0], []).append(k)
    if cond >= 0:
        continue      # single conditional ops (Clifford phase fixes) do not change wires
    if name in ('X', 'CX', 'CCX', 'CSWAP', 'SWAP'):
        apply_wires(Q, name, a)
    elif name in ('HMR', 'R'):
        Q[a[0]] = 0
    if name in ('CCX', 'CSWAP', 'HMR', 'R'):
        snaps_t.append(k); snaps.append(Q.copy())
print('ops', len(C.ops), 'blocks', len(blocks), 'snapshots', len(snaps))
bad = [b['start'] for b in blocks if not b['wire_ok']]
print('blocks not wire-neutral:', len(bad), bad[:20])
ct = json.load(open('../cond_tof.json'))
cand = []
for b in blocks:
    if b['ntof'] == 0 or not b['wire_ok'] or b['has_zpow'] or b.get('has_inner') or b.get('classical_or_meas'):
        continue
    p = sum(Fraction(ct[str(t)]['p']) for t in b['tofops'] if str(t) in ct)
    b['paid'] = p
    cand.append(b)
print('candidate blocks', len(cand), 'paid in them', float(sum(b['paid'] for b in cand)))
skipped = [(b['start'], b['ntof'], b.get('has_inner', False), b['has_zpow'], b.get('classical_or_meas', False), b['wire_ok']) for b in blocks if b['ntof'] > 0 and b not in cand]
print('skipped toffoli blocks', len(skipped), skipped[:30])
# --- pass 2: for every change point, RREF of quadratic span (pivot only on span rows) and reduce all candidate phases
P = np.array([b['phase'] for b in cand], dtype=np.uint64) if cand else np.zeros((0, NW), np.uint64)
iu = np.triu_indices(nq, 1)
hits = {i: [] for i in range(len(cand))}
t0 = time.time()
starts = np.array([b['start'] for b in cand])
lastpos = None
for si, (tk, Qs) in enumerate(zip(snaps_t, snaps)):
    if tk < TMIN or tk < starts.min():
        continue
    live = [q for q in range(nq) if Qs[q].any()]
    L = Qs[live]
    prods = (L[:, None, :] & L[None, :, :])[np.triu_indices(len(live), 1)]
    Mq = np.concatenate([ALLW[None, :], L, prods], axis=0)
    act = np.where(starts < tk)[0]
    if len(act) == 0:
        continue
    M = np.concatenate([Mq, P[act]], axis=0)
    nqrows = Mq.shape[0]
    used = np.zeros(M.shape[0], dtype=bool); used[nqrows:] = True     # P rows can never be pivots
    for w in range(NW):
        for s in range(64):
            col = ((M[:, w] >> np.uint64(s)) & np.uint64(1)).astype(bool)
            c2 = col & ~used
            if not c2.any():
                continue
            r = int(np.argmax(c2))
            col[r] = False
            if col.any():
                M[col] ^= M[r]
            used[r] = True
    zero = ~M[nqrows:].any(axis=1)
    for j, z in zip(act, zero):
        if z:
            hits[int(j)].append(int(tk))
    if si % 200 == 0:
        print('  snap', si, 'op', tk, 'live', len(live), 'elapsed %.0fs' % (time.time() - t0), flush=True)
out = []
for i, b in enumerate(cand):
    out.append(dict(start=b['start'], end=b['end'], cond=b['cond'], ntof=b['ntof'], paid=str(b['paid']), tofops=b['tofops'],
                    hits=hits[i][:50], nhits=len(hits[i])))
json.dump(out, open('debtscan_out.json', 'w'), indent=0)
good = [o for o in out if o['nhits']]
print('blocks with a relocation site (sample test):', len(good), 'paid', float(sum(Fraction(o['paid']) for o in good)))
for o in good[:60]:
    print(o['start'], o['cond'], o['ntof'], o['paid'], 'first hit', o['hits'][0], 'n', o['nhits'])
