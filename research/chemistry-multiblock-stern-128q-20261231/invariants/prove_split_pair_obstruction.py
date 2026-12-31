"""Verify the EXACT Split-Pair Inductive Inseparability Theorem on:
1. b1059_{11b, 11a, 7a, 5a, 1a}/u92 (all 122-fiber Bank 1/5/7/11 208-paid roots!)
2. cz739full_743.json (Bank 0 219-paid root!)
3. bt1113a (Bank 11 209-paid SOLVED reference!)

Theorem: If two distinct rows r1, r2 have identical evaluation on ALL prefix vectors U_prefix (92 or 87 dims),
then EVERY Boolean product chain built solely from pure-high vectors in span(U_prefix, p_1, ..., p_{t-1})
evaluates identically on r1 and r2. Hence r1 and r2 MUST have identical full-H coordinates (hmask_1 == hmask_2
and mark_1 == mark_2). If NO pair (m1, m2) in roots[r1] x roots[r2] has (m1|mark1) == (m2|mark2), then
ZERO pure-high stream solutions exist for ANY stage ordering, delay, or overwrite!
"""
import sys, json
from pathlib import Path
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\arithmetic')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\a64')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\overwrite')
import carry1062 as c1062

SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch')
tr = c1062.tr

print("=== 1. SPLIT-PAIR INSEPARABILITY AUDIT ON ALL b1059 u92 ROOTS ===")
for k, rel in [(11, 'b1059_11b/u92'), (11, 'b1059_11a/u92'), (7, 'b1059_7a/u92'), (5, 'b1059_5a/u92'), (1, 'b1059_1a/u92')]:
    p = c1062.D / rel
    if not (p / 'actual1056' / 'terminal1056.json').exists():
        print(f"  {rel}: no actual1056/terminal1056.json")
        continue
    z = c1062.load_case(k, rel)
    U0 = z.F  # ALL 92 prefix pure-high directions!
    marks = z.mark
    roots = z.opts
    # Group ALL 259 rows by their U0 evaluation!
    # Note: all roots of a singleton agree on U0! Verify that first!
    by_U0 = {}
    for r in range(len(z.rows)):
        cands = roots[r] if r in roots else [z.P[r]]
        sigs = {tr.vecdot(U0, marks[r] | m) for m in cands}
        assert len(sigs) == 1, f"singleton {r} disagrees on U0!"
        s0 = next(iter(sigs))
        by_U0.setdefault(s0, []).append(r)
    collisions = [rs for rs in by_U0.values() if len(rs) > 1]
    dead_pairs = []
    for grp in collisions:
        for i in range(len(grp)):
            for j in range(i + 1, len(grp)):
                r1, r2 = grp[i], grp[j]
                c1 = {marks[r1] | m for m in (roots[r1] if r1 in roots else [z.P[r1]])}
                c2 = {marks[r2] | m for m in (roots[r2] if r2 in roots else [z.P[r2]])}
                common = c1 & c2
                if not common:
                    dead_pairs.append((r1, r2, len(c1), len(c2), z.rows[r1], z.rows[r2]))
    print(f"  {rel:15s} (bank={k:2d}, nr={len(z.rows)}, |U0|={len(U0)}): U0-collision groups={collisions}, PROVEN_IMPOSSIBLE_PAIRS={len(dead_pairs)}")
    for dp in dead_pairs:
        print(f"    IMPOSSIBLE PAIR: rows ({dp[0]}, {dp[1]}), |c1|={dp[2]}, |c2|={dp[3]}, common_full_H=0, addrs={dp[4]} vs {dp[5]}")

print("\n=== 2. SPLIT-PAIR INSEPARABILITY AUDIT ON BANK 0 (cz739full_743.json) ===")
sys.path.insert(0, str(SCRATCH))
import solve_b0_219 as sb0
d, V_orig, long_r, rows, fixed_ev, solo_marks, roots0, cuts = sb0.load_b0()
U0_b0 = cuts[0]['SC']  # ALL 87 prefix pure-high directions!
by_U0_b0 = {}
for r in range(214):
    s0 = sb0.vecdot_mask(U0_b0, fixed_ev[r])
    by_U0_b0.setdefault(s0, []).append(r)
for s in range(35):
    sigs = {sb0.vecdot_mask(U0_b0, m | solo_marks[s]) for m in roots0[s]}
    assert len(sigs) == 1
    by_U0_b0.setdefault(next(iter(sigs)), []).append(214 + s)
col_b0 = [rs for rs in by_U0_b0.values() if len(rs) > 1]
print(f"  cz739full_743.json (Bank 0, nr=249, |U0|={len(U0_b0)}): U0-collision groups = {col_b0} (COUNT = {len(col_b0)})")
