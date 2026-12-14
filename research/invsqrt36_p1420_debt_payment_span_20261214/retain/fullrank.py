# At every full-width slice, are the 36 wire values (+ constant) linearly independent?  A rank deficiency would give a
# "virtual" free wire (zero it by CX, restore later) -- the only way to pass a full-width moment without new width.
import sys, os
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/retain')
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
os.chdir('C:/Users/81808/.openclaw/gvqcc/isq36/p1420')
from retain_lib import *
import collections
with heavy('fullrank'):
    occ = full_liveness(None)
Sm = init_state(); B = np.zeros(C.nb + 8, bool); cur = True; stack = []
defic = []
cnt = 0
for t, (ln, name, a, bb, cond, n) in enumerate(ops):
    if occ[t] >= 36:
        cnt += 1
        basis = echelon([ONES] + [Sm[q] for q in range(NQ)])
        if len(basis) < 37:
            defic.append((t, len(basis)))
    if name == 'PUSH_CONDITION':
        stack.append(cur); cur = cur and bool(B[cond]); continue
    if name == 'POP_CONDITION':
        cur = stack.pop(); continue
    if not (cur and (cond < 0 or B[cond])):
        continue
    if name == 'X': Sm[a[0]] ^= S.ALL
    elif name == 'CX': Sm[a[1]] ^= Sm[a[0]]
    elif name == 'CCX': Sm[a[2]] ^= Sm[a[0]] & Sm[a[1]]
    elif name == 'CSWAP':
        dd = (Sm[a[1]] ^ Sm[a[2]]) & Sm[a[0]]; Sm[a[1]] ^= dd; Sm[a[2]] ^= dd
    elif name == 'SWAP':
        tt = Sm[a[0]].copy(); Sm[a[0]] = Sm[a[1]]; Sm[a[1]] = tt
    elif name in ('HMR', 'R'):
        Sm[a[0]] = 0
        if name == 'HMR': B[bb[0]] = False
    elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
    elif name == 'BIT_STORE0': B[bb[0]] = False
    elif name == 'BIT_STORE1': B[bb[0]] = True
print('full-width slices checked:', cnt, ' rank-deficient slices:', len(defic))
print(defic[:40])
