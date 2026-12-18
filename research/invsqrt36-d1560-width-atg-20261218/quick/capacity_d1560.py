"""Qubit-pressure profile of D1560: at every executed op boundary, how many of the 36 wires could be freed by free
(affine) operations alone.

capacity(k) = 37 - rank_GF2{ 1, w_0(x), ..., w_35(x) }  over the inputs x, after op k.
* capacity >= #identically-zero wires (computed EXACTLY over all 3,133,452 inputs).
* The rank is computed on a projection: all inputs x = 1..4096 (sparse small-x indicators live there) plus
  N_RAND random 64-input words. A projection can only LOWER the rank, so projected rank 37 PROVES capacity 0
  (every wire carries independent information - this schedule needs all 36 wires there). A projected capacity
  >= 1 is a candidate only; the script re-checks the smallest such ones exactly at the end.
Usage: python -X utf8 -I quick/capacity_d1560.py [outcome: zero|ones|seedN]
"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
from heavy import heavy

KMB = 'C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
N_RAND = 192
branch = sys.argv[1] if len(sys.argv) > 1 else 'zero'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'capacity_d1560_%s.json' % branch)

with heavy('capacity'):
    t0 = time.time()
    C = S.load(KMB)
    W = S.W
    NX = S.NX
    last_valid = NX - (W - 1) * 64                      # real lanes in the last word
    lastmask = np.uint64((1 << last_valid) - 1) if last_valid < 64 else np.uint64(0xFFFFFFFFFFFFFFFF)
    rng = np.random.default_rng(20261218)
    words = np.unique(np.concatenate([np.arange(64), rng.choice(np.arange(64, W - 1), N_RAND, replace=False)]))
    nb = len(words) * 64
    ones = (1 << nb) - 1

    def proj(plane):
        return int.from_bytes(plane[words].tobytes(), 'little')

    def iszero(plane):
        if plane[:-1].any():
            return False
        return not bool(plane[-1] & lastmask)

    P = [0] * S_NQ if False else None
    nq = C.nq
    P = [0] * nq
    Z = [True] * nq
    cap = []        # per executed op: (op_index, projected capacity, zeros)
    paid_names = ('CCX', 'CCZ', 'CSWAP')

    def rank(vals):
        piv = {}
        r = 0
        for v in vals:
            while v:
                h = v.bit_length() - 1
                pv = piv.get(h)
                if pv is None:
                    piv[h] = v
                    r += 1
                    break
                v ^= pv
        return r

    first = [True]

    def hook(k, qs, Q):
        if first[0]:
            for q in range(nq):
                P[q] = proj(Q[q]); Z[q] = iszero(Q[q])
            first[0] = False
        for q in qs:
            P[q] = proj(Q[q]); Z[q] = iszero(Q[q])
        r = rank([ones] + P)
        cap.append((k, 37 - r, sum(Z)))

    if branch == 'zero':
        outc = None
    elif branch == 'ones':
        outc = S.rand_outcomes(C, seed=0, p=1.0)
    else:
        outc = S.rand_outcomes(C, seed=int(branch.replace('seed', '')))
    res = S.replay(C, outcomes=outc, hook=hook)
    t1 = time.time()

    ks = np.array([c[0] for c in cap]); cp = np.array([c[1] for c in cap]); zs = np.array([c[2] for c in cap])
    names = [C.ops[k][1] for k in ks]
    ispaid = np.array([n in paid_names for n in names])
    # runs of projected capacity 0 (the proven peaks)
    runs = []
    i = 0
    while i < len(cp):
        if cp[i] == 0:
            j = i
            while j + 1 < len(cp) and cp[j + 1] == 0:
                j += 1
            runs.append((int(ks[i]), int(ks[j]), int(j - i + 1)))
            i = j + 1
        else:
            i += 1
    hist = {int(v): int((cp == v).sum()) for v in np.unique(cp)}
    zhist = {int(v): int((zs == v).sum()) for v in np.unique(zs)}
    out = dict(branch=branch, n_exec=int(len(cp)), projected_lanes=nb, seconds=round(t1 - t0, 1),
               capacity_hist=hist, zero_wire_hist=zhist,
               n_ops_capacity0=int((cp == 0).sum()), n_runs_capacity0=len(runs),
               runs_capacity0=runs[:400], longest_runs=sorted(runs, key=lambda r: -r[2])[:25],
               min_capacity=int(cp.min()), first_capacity0=int(ks[cp == 0][0]) if (cp == 0).any() else None,
               last_capacity0=int(ks[cp == 0][-1]) if (cp == 0).any() else None)
    # coarse map: per 1000-op block, min capacity, ops at capacity 0, paid ops
    blocks = {}
    for k, c, z, p in zip(ks, cp, zs, ispaid):
        b = int(k) // 1000
        d = blocks.setdefault(b, [99, 0, 0, 99])
        d[0] = min(d[0], int(c)); d[1] += int(c == 0); d[2] += int(p); d[3] = min(d[3], int(z))
    out['blocks'] = {str(b * 1000): dict(min_cap=v[0], ops_cap0=v[1], paid_ops=v[2], min_zero=v[3]) for b, v in sorted(blocks.items())}
    with open(OUT, 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: out[k] for k in ('branch', 'n_exec', 'projected_lanes', 'seconds', 'capacity_hist', 'zero_wire_hist', 'n_ops_capacity0', 'n_runs_capacity0', 'min_capacity', 'first_capacity0', 'last_capacity0')}, indent=1))
    print('longest capacity-0 runs (first_op, last_op, n_exec_ops):', out['longest_runs'][:12])
    print('per-1000 blocks (min_cap, ops_cap0, paid_ops, min_zero):')
    for b, v in out['blocks'].items():
        print('  %6s  min_cap %d  cap0_ops %4d  paid %3d  min_zero %d' % (b, v['min_cap'], v['ops_cap0'], v['paid_ops'], v['min_zero']))
