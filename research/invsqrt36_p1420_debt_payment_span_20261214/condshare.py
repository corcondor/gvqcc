# For every conditional Toffoli-class op, compute (on all x, zero-coin wire values) the product term it uses
# (a&b for CCX/CCZ controls; for CCZ the triple product).  Group ops whose product term is the same function.
import sys, json, hashlib, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
C = S.load('parent.kmb')
ct = {int(k): v for k, v in json.load(open('cond_tof.json')).items()}
want = sorted(ct)
# replay manually: wire values evolve with conditional blocks NOT executed except we need their internal wire values:
# execute every block's wire ops on a scratch copy to read the operands at the op.
Q = S.x_planes(C.nq, C.xreg)
stackQ = []
sig = {}
def h(v): return hashlib.blake2b(v.tobytes(), digest_size=12).hexdigest()
with heavy('condshare'):
    cur_scratch = None
    depth = 0
    for k, (ln, name, a, bb, cond, n) in enumerate(C.ops):
        if name == 'PUSH_CONDITION':
            stackQ.append(Q.copy()); depth += 1; continue
        if name == 'POP_CONDITION':
            Q = stackQ.pop(); depth -= 1; continue
        if name == 'X': Q[a[0]] ^= S.ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name in ('CCX', 'CCZ', 'CSWAP'):
            if k in ct:
                if name == 'CCX': p = Q[a[0]] & Q[a[1]]
                elif name == 'CCZ': p = Q[a[0]] & Q[a[1]] & Q[a[2]]
                else: p = Q[a[0]] & (Q[a[1]] ^ Q[a[2]])
                sig[k] = (name, h(p), h(p ^ S.ALL), int(np.bitwise_count(p).sum()))
            if name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
            elif name == 'CSWAP':
                d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name in ('HMR', 'R'):
            Q[a[0]] = 0
groups = collections.defaultdict(list)
for k, (nm, hp, hn, cnt) in sig.items():
    groups[(nm, hp)].append(k)
dup = {g: ks for g, ks in groups.items() if len(ks) > 1}
print('conditional toffolis', len(sig), 'distinct product functions', len(groups), 'shared groups', len(dup))
for g, ks in sorted(dup.items(), key=lambda t: t[1][0]):
    print(g[0], ks, [ct[k]['p'] for k in ks], [ct[k]['anf'][:2] for k in ks])
