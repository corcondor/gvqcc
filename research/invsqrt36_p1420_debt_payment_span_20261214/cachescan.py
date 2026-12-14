# Product-cache scan: for every conditional Toffoli-class op (CCZ / CCX executed with p<1), check whether the product of
# two of its control values (as functions of x at that time) was ALREADY present as a wire value earlier (target of some
# op), and a wire stays untouched/free from that point to the op.  Then: copy it there (CX, free), replace the op by a
# Clifford (CZ / CX from the cache), erase the cache by HMR + CZ(controls) (free).  Saves p paid per hit.
import sys, json, hashlib, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
ops = C.ops
N = len(ops)
def h(v): return hashlib.blake2b(v.tobytes(), digest_size=12).digest()
# --- 1. value history (zero-coin run + a few random runs), and control values at conditional ops
hist = {}            # hash -> list of (k, wire, run)
ctrl = {}            # k -> list of control planes (first time executed)
def mkhook(run):
    def hook(k, qs, Q):
        for q in qs:
            v = Q[q]
            if not v.any():
                continue
            hv = h(v)
            hist.setdefault(hv, []).append((k, q, run))
    return hook
condks = sorted(k for k in ct if ops[k][1] in ('CCZ', 'CCX', 'CSWAP'))
runs = [None] + [S.rand_outcomes(C, seed=s) for s in (11, 12, 13, 14, 15, 16)]
with heavy('cachescan'):
    for ri, oc in enumerate(runs):
        need = [k for k in condks if k not in ctrl]
        if not need:
            break
        r = S.replay(C, outcomes=oc, snap_ops=need, want_exec=True, hook=mkhook(ri) if ri < 2 else None)
        for k in need:
            if r['ex'][k]:
                Q = r['snaps'][k]
                nm, a = ops[k][1], ops[k][2]
                cs = a[:3] if nm == 'CCZ' else a[:2] if nm == 'CCX' else a[:1]
                ctrl[k] = [Q[q].copy() for q in cs]
        print('run', ri, 'controls captured', len(ctrl), '/', len(condks), flush=True)
L = np.load('live_rows.npy')
# wires touched per op
touch = [set(o[2]) for o in ops]
def free_wires(k0, k1):
    """wires not live and not touched in ops [k0, k1]"""
    out = []
    for f in range(C.nq):
        if L[k0:k1 + 2, f].any():
            continue
        if any(f in touch[j] for j in range(k0, k1 + 1)):
            continue
        out.append(f)
    return out
res = []
for k in condks:
    if k not in ctrl:
        continue
    nm = ops[k][1]
    cs = ctrl[k]
    pairs = [(0, 1), (0, 2), (1, 2)] if nm == 'CCZ' else [(0, 1)] if nm == 'CCX' else []
    for (i, j) in pairs:
        P = cs[i] & cs[j]
        if not P.any():
            continue
        for comp in (0, 1):
            hv = h(P if comp == 0 else (P ^ S.ALL))
            for (k0, q0, run) in hist.get(hv, []):
                if k0 >= k:
                    continue
                fw = free_wires(k0 + 1, k)
                if fw:
                    res.append(dict(k=k, op=nm, p=ct[k]['p'], pair=[i, j], comp=comp, src_k=k0, src_q=q0, run=run,
                                    span=k - k0, free=fw[:6]))
print('hits (k, src) with a free wire:', len(res))
best = {}
for r_ in res:
    if r_['k'] not in best or r_['span'] < best[r_['k']]['span']:
        best[r_['k']] = r_
from fractions import Fraction as F
tot = sum(F(b['p']) for b in best.values())
print('distinct conditional ops with a cache hit:', len(best), ' total p =', tot, float(tot))
for k in sorted(best):
    b = best[k]
    print(k, ops[k][1], ops[k][2], 'p', b['p'], 'pair', b['pair'], 'comp', b['comp'], '<- op', b['src_k'], 'q%d' % b['src_q'], 'span', b['span'], 'free', b['free'])
json.dump(res, open('cache_scan/cachescan_hits.json', 'w'))
