import sys, json
from pathlib import Path

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\phase_faces')
import replay, faces

D = Path(r'C:\Users\81808\.openclaw\gvqcc\c3000\phase_faces')
v = json.loads((D / 'lists.json').read_bytes())

# 1. Replay the 3 stages and check how much freedom opens up when we DROP the quadratic-only phase constraint!
checked = [replay.replay(name + '.json', v, spec) for name, spec in zip(v['samples'], [None] + v['stages'])]
rows0, e0, A0, t0 = checked[0]
b0 = json.loads((D / (v['samples'][0] + '.json')).read_bytes())
high = (1 << 122) - 1
alpha = v['anchor']
z0 = [e0[a] for a in alpha]
marks = [val & ~high for val in z0]
g = [[i for i, val in enumerate(b0['groups']) if val == j] for j in range(121, 160)]
single = {i for i, r in enumerate(rows0) if len(r) == 1}
table = v['table']

# Check the 3 existing gates from stages[1]
tr3 = [p for row in v['stages'][1]['gates'].values() for p in row]
print(f"\n=== Phase-Faces Bank 1 (121 full fibers, 33 tail prefix CCXs): 3 existing gates ===")
# Count surviving singleton choices WITH vs WITHOUT the (z+x)+w+y*l=const phase constraint!
no_phase_free_rows = 0
no_phase_total_choices = 0
group_counts = []
for k_idx, G in enumerate(g):
    varying = all(i in single for i in G)
    best_c = 0
    for shift in range(4 if varying else 1):
        prod_c = 1
        n_free = 0
        ok = True
        for i in G:
            j, = [p for p in G if marks[p] == marks[i] ^ (shift << 123)]
            if i in single:
                key = f'{i}_{j}'
                ch = [m | marks[i] for m in table[key] if all(faces.works(m | marks[i], f) for f in tr3)]
                if not ch:
                    ok = False
                    break
                prod_c *= len(ch)
                if len(ch) > 1:
                    n_free += 1
        if ok and prod_c > best_c:
            best_c = prod_c
    group_counts.append((k_idx, varying, best_c))
    if best_c > 1:
        no_phase_free_rows += 1
    no_phase_total_choices += best_c

print(f"After 3 gates WITHOUT quadratic-only phase constraint:")
print(f"  Groups with >1 choice: {no_phase_free_rows}/39, sum of group choices = {no_phase_total_choices}")
print(f"  Log2 total combinations (dropping phase constraint) = {sum(c.bit_length()-1 for _,_,c in group_counts if c>0):.1f}+ bits!")
print("  Sample per-group choices (first 20):", [(k, c) for k, _, c in group_counts[:20]])

# 2. Check closure(seed, held) on fwd1571920.json (NO phase constraint!) vs phase1571920_1.json!
# Wait: check how many of the 80 held coords in R[17:] fail quadratic closure if we pick an ARBITRARY singleton assignment!
print("\n=== Checking terminal quadratic closure failure count for arbitrary singleton assignments ===")
L = 1219
d1 = json.loads((D / 'fwd1571920.json').read_bytes())
# Build seed & held from replay logic on d1 (which ALREADY has all 1219 addresses valid!)
# Wait: fwd1571920.json ALREADY passed replay.closure(seed, held) with 80/80 recovered?!
# Let's check what happens if we perturb 1 singleton row in fwd1571920.json to another valid choice in table[key] that violates (z+x)+w+y*l!
def test_closure_dim(seed, held):
    S = []; Q = {}
    def include(x):
        for y in S: replay.add(Q, x & y)
        replay.add(Q, x)
        S.append(x)
    for x in seed: include(x)
    rem = held[:]
    while rem:
        free = []; piv = {}
        for x in rem:
            a = x
            while a:
                p = a.bit_length()
                if p in Q: a ^= Q[p]
                elif p in piv:
                    r, y = piv[p]; a ^= r; x ^= y
                else: piv[p] = (a, x); break
            else: free.append(x)
        if not free: break
        for x in free: include(x)
        rem = [y for _, y in piv.values()]
    return len(S), len(rem)

# Reconstruct seed and held for fwd1571920.json, then replace 10 singletons with arbitrary valid choices from table!
import random
rng = random.Random(42)
one = (1 << L) - 1
address = lambda m: sum(replay.parity(i & m) << i for i in range(L))
x, y, z = tuple(map(address, d1['lo']))
fw, bw = d1['fw'], d1['bw']
bits30 = [i for i in range(35) if i % 7 != 6]
tags = [fw[i] ^ fw[i - 1] for i in range(6, 35, 7)]
K = [one] + list(map(address, d1['hi'])) + tags
for aa, bb, cc in d1['K']:
    K.append(replay.combine(K, aa) & replay.combine(K, bb))
pre = K[:14] + [x, y, z]
source = dict(t0['source'])
lift = lambda val: sum(1 << a for i in replay.bits(val) for a in source[i])
s = lift(sum(1 << i for i in t0['group']))
dup = lambda val: val | (val << L)
seed_dup = list(map(dup, pre)) + [fw[j] | (bw[j] << L) for j in bits30]

for trial in range(5):
    # Pick random valid value from table[f'{i}_{i}'] for each singleton row i!
    P_new = list(d1['P'])
    changed = 0
    for i in sorted(single):
        key = f'{i}_{i}'
        if key in table and len(table[key]) > 1:
            P_new[i] = rng.choice(table[key])
            changed += 1
    rows = [list(row.values()) for row in d1['rows']]
    rm = [sum(1 << a for a in r) for r in rows]
    physical = lambda val: replay.combine(rm, val)
    H_new = [physical(sum((p >> j & 1) << i for i, p in enumerate(P_new))) for j in range(122)]
    u_sh, v_sh = (replay.combine(K, j) for j in d1['shifts'])
    E = x & y; Ym = s & (y ^ u_sh); Zm = s & (z ^ x ^ v_sh)
    bb = y ^ Ym; cc = z ^ Zm; bc = bb & cc
    F_val = d1['F']
    f_bits = sum(((F_val >> (((bb >> i) & 1) + 2 * ((cc >> i) & 1))) & 1) << i for i in range(L))
    cubic = ((E ^ (bb & (cc ^ f_bits))) & (x ^ one ^ f_bits)) ^ (bc & (one ^ f_bits))
    mono = [0, x, bb, E, cc, x & cc, bc, cubic]
    low = [replay.combine(mono, sum(1 << j for j in range(1, 8) if j & i == i)) for i in range(1, 8)]
    high_fn = lambda a_m: replay.combine(H_new, replay.apply(d1['frames'], a_m))
    P_gates = [(high_fn(aa) ^ replay.combine(low, r), high_fn(ww) ^ replay.combine(low, q), mm)
               for aa, ww, (r, q, mm) in zip(t0['hu'], t0['hv'], t0['terms'])]
    gate = d1['order']
    flat = lambda ids: [q for idx in ids for q in P_gates[idx][:2]]
    def compact(Lst):
        G = {}; return [val for val in Lst if replay.add(G, val)]
    R_new = compact(pre + [s] + flat(gate[53:]))
    dim_rec, dim_fail = test_closure_dim(seed_dup, list(map(dup, R_new[17:])))
    print(f"  Random singleton trial {trial} (changed={changed}): R_dim={len(R_new)}, quadratic closure recovered={dim_rec}/127, FAILED={dim_fail}", flush=True)
