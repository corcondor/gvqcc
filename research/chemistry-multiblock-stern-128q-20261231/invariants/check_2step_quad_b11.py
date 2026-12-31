"""Verify the exact 2-step quadratic-span invariant across ALL 18 stages of b1059_11b/u92!
Checks for every stage j (need=2) and every (E, Q) choice which of the 3 cosets y1 in (V/U)
yield a SOLVABLE idx=1 (y2 or y2^e in quad(U + [y1]))!
"""
import sys
from pathlib import Path
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\arithmetic')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\a64')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\overwrite')
import carry1062 as c1062

def rk_basis(vecs):
    b = {}
    for x in vecs:
        while x:
            p = x.bit_length() - 1
            if p not in b: b[p] = x; break
            x ^= b[p]
    return b

def in_span(b, x):
    while x:
        p = x.bit_length() - 1
        if p not in b: return False
        x ^= b[p]
    return True

z = c1062.load_case(11, 'b1059_11b/u92')
tr = c1062.tr
ev = [z.mark[i] | p for i, p in enumerate(z.P)]

print("=== EXACT 2-STEP QUADRATIC INVARIANT ON b1059_11b/u92 (nr=259) ===")
for j in range(1, len(z.plans)):
    held, keep, target, U, V = z.plans[j]
    new = tr.comp(U, V)[len(U):]
    if len(new) != 2:
        Ur = [tr.vecdot(ev, w) for w in U]
        qb = rk_basis([Ur[a] & Ur[b] for a in range(len(Ur)) for b in range(a + 1)])
        yr = tr.vecdot(ev, new[0])
        print(f"  stage {j:2d} (need=1): dim(quad(U))={len(qb)}/259, y in quad(U)={in_span(qb, yr)}")
        continue
    opts = c1062.ang.choices(z, z.plans, j, 0, U, {})
    y_cands = [new[0], new[1], new[0] ^ new[1]]
    row_str = []
    for oi, (E, Q) in enumerate(opts):
        good_h = []
        for h_idx, y1 in enumerate(y_cands, 1):
            y2 = new[1] if h_idx == 1 else new[0]
            # Step 1: idx=0 uses X0 = U + E, target y1 mod (U + E + Q)
            # Step 2: idx=1 uses X1 = U + [y1], target y2 or y2^e (e in E)
            X1 = [tr.vecdot(ev, w) for w in U + [y1]]
            qb1 = rk_basis([X1[a] & X1[b] for a in range(len(X1)) for b in range(a + 1)])
            y2_r = tr.vecdot(ev, y2)
            e_r = tr.vecdot(ev, E[0]) if E else 0
            ok_no_ow = in_span(qb1, y2_r)
            ok_ow = in_span(qb1, y2_r ^ e_r) if E else False
            if ok_no_ow or ok_ow:
                good_h.append((h_idx, len(qb1), int(ok_no_ow), int(ok_ow)))
        row_str.append(f"opt{oi}:{good_h}")
    if any(len(s) < 35 for s in row_str) or j <= 5:
        print(f"  stage {j:2d} (need=2): " + " | ".join(row_str))
