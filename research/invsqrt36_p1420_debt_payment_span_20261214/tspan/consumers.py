import sys, json, re, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import invsim as S
from fractions import Fraction
C = S.load('parent.kmb'); ops = C.ops
ct = json.load(open('cond_tof.json'))
res = json.load(open('tspan/tspan_debts.json'))
inspan = {k: ok for (k, q, ok, dim) in res}
# bit -> HMR op that produced it (latest)
hmr_bit = {}
for k, (ln, name, a, bb, cond, n) in enumerate(ops):
    if name == 'HMR': hmr_bit[k] = bb[0]
# dependency: derived bits.  dep[b] = set of HMR ops whose outcome feeds bit b (as of now, walking forward)
dep = collections.defaultdict(set)
stack = []  # list of condition-bit dependency sets
paid_by = collections.defaultdict(Fraction)   # HMR op -> expected paid of conditional toffolis it gates
gate_ops = collections.defaultdict(list)
for k, (ln, name, a, bb, cond, n) in enumerate(ops):
    if name == 'PUSH_CONDITION':
        stack.append(set(dep[cond]) | (stack[-1] if stack else set())); continue
    if name == 'POP_CONDITION':
        stack.pop(); continue
    ctx = set(stack[-1]) if stack else set()
    if cond >= 0: ctx |= dep[cond]
    if name == 'HMR':
        dep[bb[0]] = {k}
    elif name == 'BIT_INVERT':
        dep[bb[0]] = (dep[bb[0]] ^ (dep[cond] if cond >= 0 else set())) if cond >= 0 else dep[bb[0]]
        # a conditional invert inside a block also depends on ctx
        if stack: dep[bb[0]] = dep[bb[0]] | (stack[-1])
    elif name in ('BIT_STORE0', 'BIT_STORE1'):
        dep[bb[0]] = set()
    if name in ('CCX', 'CCZ', 'CSWAP') and ctx:
        p = Fraction(ct[str(k)]['p']) if str(k) in ct else Fraction(1)
        for d in ctx:
            paid_by[d] += p; gate_ops[d].append(k)
exp = sorted(paid_by.items(), key=lambda z: -z[1])
print('HMR debts gating conditional toffolis:', len(exp))
tot_in = Fraction(0); rows = []
for d, p in exp:
    ok = inspan.get(d)
    rows.append((d, hmr_bit[d], float(p), ok, gate_ops[d][:3]))
    if ok: tot_in += p
for r in rows[:70]: print(r)
print('sum of gated paid (with overlap) for in-span debts:', float(tot_in))
json.dump(rows, open('tspan/consumers.json', 'w'))
