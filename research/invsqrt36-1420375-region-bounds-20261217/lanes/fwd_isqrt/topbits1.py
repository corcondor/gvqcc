# topbits1.py -- bounded-range test of every stage adder in [823, 3514): for each stage, take the carry chain
# CCX list (controls a_i = Q-side, b_i = R-side, in chain order low->high), snapshot the state just before the stage's
# first CCX and right after the chain, and test on ALL x whether the top R-side bits are redundant
# (top == next, top == ~next, top constant), and whether the final carry equals a lower one.
import sys, time, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np, fsim
import invsim as S
from heavy import heavy

C = fsim.load()
ops = C.ops
paid = [k for k in range(823, 3514) if ops[k][1] == 'CCX']
groups = []; g = []; prev = -100
for k in paid:
    if k - prev > 12 and g: groups.append(g); g = []
    g.append(k); prev = k
groups.append(g)
snaps = sorted(set([gg[0] - 3 for gg in groups]))   # a few ops before the first CCX (before the MAJ prep CXs)
last = S.pack(np.ones(S.NX, dtype=np.uint8))[-1]


def eq(p1, p2):
    d = p1 ^ p2; d = d.copy(); d[-1] &= last
    return int(np.bitwise_count(d).sum())


out = []
t0 = time.time()
with heavy('fwd_isqrt topbits1'):
    allones = S.pack(np.ones(S.NX, dtype=np.uint8))
    Q = None; cur = 0
    for gg in groups:
        Q, _ = fsim.run_full(C, cur, gg[0] - 3, Q=Q); cur = gg[0] - 3
        s = Q
        # R-side wires: second control of each CCX (chain order); Q-side: first control
        rs = [ops[k][2][1] for k in gg]
        qs = [ops[k][2][0] for k in gg]
        res = dict(stage=[gg[0], gg[-1]], n=len(gg), rside=rs, qside=qs)
        # top two R-side wires at the snapshot
        if len(rs) >= 2:
            a, b = s[rs[-1]], s[rs[-2]]
            res['top_eq_next_mism'] = eq(a, b)
            res['top_eq_notnext_mism'] = eq(a, b ^ allones)
            ta = int(np.bitwise_count(a[:-1]).sum()) + int(np.bitwise_count(a[-1] & last))
            res['top_ones'] = ta
        out.append(res)
        print(json.dumps(res), flush=True)
json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/topbits1.json', 'w'), indent=0)
print('%.1fs' % (time.time() - t0))
