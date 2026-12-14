# TEST 1: Does H7(m1, s1, q24, P5, q8, q20, a3) [after m1 = maj(c2a,c2b,a2), NO z_nl CCX!] have a 4-AND circuit?!
#         (If YES -> 15 Fwd CCXs instead of 16 -> MASSIVE -2.5+ paid win!!)
# TEST 2: Find the MINIMUM-REV-PAID 4-AND circuit for H6(m1, s1, z, q8, q20, a3) AND H6_trip2(m1, s1, a2, q8, q20, a3)
#         with explicit pebbling constraints:
#         - Constraint A (for Triplet #1): z_nl ONLY appears in p1 (or z only in p1), and p4 does NOT use p1!
#         - Constraint B (for Triplet #2, where z is ALREADY folded into m1=maj(c2a,c2b,z), s1=c2a^c2b^z!!):
#           p4 does NOT use p1 (so p1 -> p3 -> HMR p1 (0 paid!), p2 -> p4 -> HMR p2 (0 paid!) -> ONLY 0.5 paid for p4 AND 0.5 paid for p3?
#           WAIT: in Triplet #2, p1 is degree 2 in (m1, s1, a2, q8, q20, a3)!! NO z_nl AT ALL!!
#           CHECK THAT!! In Triplet #2, p1, p2, p3, p4 ONLY depend on (m1, s1, a2, q8, q20, a3)!!
#           So if p4 does NOT use p1 (AND p2 does NOT use p1), then:
#             1) p1 (q30) -> p3 (q7) -> HMR q30 (p1) = 0.000 paid!
#             2) p2 (q30) -> p4 (q9) -> HMR q30 (p2) = 0.000 paid!
#             3) Y9 = q11 & (p4 ^ L) into q30!
#             4) HMR q9 (p4) -> recompute p2 (0.5 paid!) -> SWAP q30 q9!
#             5) HMR q7 (p3) -> recompute p1? ONLY 0.5 paid (or 0.0 paid if p3 doesn't use p1? No, p3 uses p1 -> 1 CCZ = 0.5 paid!)
#           WAIT: EVEN BETTER!! What if p3 does NOT use p1, and p1 is kept while p2, p3 are uncomputed?!
#           Let's test ALL pebbling-friendly 4-AND topologies for BOTH Triplet #1 and Triplet #2!!

from pysat.solvers import Cadical195

CARE8_MASK = [0xffff77eeffee7766, 0x00ff000000f70000, 0xfffff7eeffee7766, 0x00ff000000ff0000]
CARE8_OUT  = [0xfee8000080000000, 0x00e8000000800000, 0xffffe080fee86000, 0x00ff000000fe0000]

CARE7_MASK = (0xffff77eeffee7766, 0xfffff7eeffee7766)
CARE7_OUT  = (0xfee8000080000000, 0xffffe080fee86000)

def maj(a, b, c): return (a & b) ^ (a & c) ^ (b & c)

# Extract H7 care set from CARE8: (c2a, c2b, a2, q24, q8, q20, P5, a3) -> (m1, s1, q24, q8, q20, P5, a3)
mp7 = {}
for k in range(256):
    w, b = k >> 6, k & 63
    if (CARE8_MASK[w] >> b) & 1:
        v = [(k >> j) & 1 for j in range(8)]
        c2a, c2b, a2, q24, q8, q20, P5, a3 = v
        y = (CARE8_OUT[w] >> b) & 1
        m1 = maj(c2a, c2b, a2)
        s1 = c2a ^ c2b ^ a2
        key = (m1, s1, q24, q8, q20, P5, a3)
        if key in mp7: assert mp7[key] == y
        mp7[key] = y
st_H7 = sorted(mp7.items())
v_H7 = ["m1", "s1", "q24", "q8", "q20", "P5", "a3"]
print(f"H7 (Triplet #1 without z_nl): {len(st_H7)}/128 care states")

# Extract Triplet #1 H6 (m1, s1, z, q8, q20, a3) and Triplet #2 H6 (m1, s1, a2, q8, q20, a3) from CARE7
def get_H6(tri, irem):
    mp = {}
    for k in range(128):
        w, b = k >> 6, k & 63
        if (CARE7_MASK[w] >> b) & 1:
            v = [(k >> j) & 1 for j in range(7)]
            y = (CARE7_OUT[w] >> b) & 1
            m1 = maj(v[tri[0]], v[tri[1]], v[tri[2]])
            s1 = v[tri[0]] ^ v[tri[1]] ^ v[tri[2]]
            key = (m1, s1, v[irem], v[4], v[5], v[6])
            if key in mp: assert mp[key] == y
            mp[key] = y
    return sorted(mp.items())

st_H6_t1 = get_H6((0, 1, 2), 3)
v_H6_t1 = ["m1", "s1", "z", "q8", "q20", "a3"]
st_H6_t2 = get_H6((0, 1, 3), 2)
v_H6_t2 = ["m1", "s1", "a2", "q8", "q20", "a3"]

def sat_solve_constrained(label, states, vnames, k, extra_constraints_fn=None, conf_limit=200000):
    N = len(states)
    nvar = len(vnames)
    dim0 = 1 + nvar
    vid = 1
    def nv():
        nonlocal vid; v = vid; vid += 1; return v
    a = [[nv() for _ in range(dim0 + g)] for g in range(k)]
    b = [[nv() for _ in range(dim0 + g)] for g in range(k)]
    u = [[nv() for _ in range(N)] for g in range(k)]
    v = [[nv() for _ in range(N)] for g in range(k)]
    p = [[nv() for _ in range(N)] for g in range(k)]
    c = [nv() for _ in range(dim0 + k)]
    clauses = []
    def add_xor(lits, rhs):
        if not lits:
            if rhs: clauses.append([])
            return
        cur = lits[0]
        for nxt in lits[1:]:
            aux = nv()
            clauses.append([-aux, -cur, -nxt])
            clauses.append([-aux, cur, nxt])
            clauses.append([aux, -cur, nxt])
            clauses.append([aux, cur, -nxt])
            cur = aux
        clauses.append([cur if rhs else -cur])
    def add_and(x, y, z):
        clauses.append([-z, x]); clauses.append([-z, y]); clauses.append([z, -x, -y])
    clauses.append([c[dim0 + k - 1]])
    if extra_constraints_fn:
        extra_constraints_fn(a, b, c, dim0, clauses)
    for g in range(k):
        for i, (st_b, _) in enumerate(states):
            ul = [a[g][0]]; vl = [b[g][0]]
            for j in range(nvar):
                if st_b[j]: ul.append(a[g][1 + j]); vl.append(b[g][1 + j])
            for h in range(g):
                t1 = nv(); add_and(a[g][dim0 + h], p[h][i], t1); ul.append(t1)
                t2 = nv(); add_and(b[g][dim0 + h], p[h][i], t2); vl.append(t2)
            ul.append(u[g][i]); add_xor(ul, 0)
            vl.append(v[g][i]); add_xor(vl, 0)
            add_and(u[g][i], v[g][i], p[g][i])
    for i, (st_b, out) in enumerate(states):
        tl = [c[0]]
        for j in range(nvar):
            if st_b[j]: tl.append(c[1 + j])
        for h in range(k):
            t1 = nv(); add_and(c[dim0 + h], p[h][i], t1); tl.append(t1)
        add_xor(tl, out)
    slv = Cadical195(bootstrap_with=clauses)
    slv.conf_budget(conf_limit)
    res = slv.solve_limited()
    status = "SAT" if res is True else ("UNSAT" if res is False else "UNKNOWN")
    print(f"\n=== {label}: {status} ===")
    if res is True:
        model = set(slv.get_model())
        names = ["1"] + list(vnames) + [f"p{g+1}" for g in range(k)]
        for g in range(k):
            us = " ^ ".join(names[j] for j in range(dim0 + g) if a[g][j] in model) or "0"
            vs = " ^ ".join(names[j] for j in range(dim0 + g) if b[g][j] in model) or "0"
            print(f"  p{g+1} = ({us}) & ({vs})")
        cs = " ^ ".join(names[j] for j in range(dim0 + k) if c[j] in model) or "0"
        print(f"  OUT = {cs}")
    slv.delete()
    return status

# 1) TEST H7 (7 vars, NO z_nl CCX!!) for k = 4!!
#    Notice: if P5 ONLY appears in p1 (idx 6 in dim0 -> 1+5 = 6), that's EVEN BETTER (0-paid HMR P5!)
def c_H7_P5_only_p1(a, b, c, dim0, cl):
    # P5 is index 6 (1 + 5)
    for g in (1, 2, 3):
        cl.append([-a[g][6]]); cl.append([-b[g][6]])
    cl.append([-c[6]])
    # Also 2-pebble friendly: p2 doesn't use p1, p4 doesn't use p1, out doesn't use p1, p2, p3!
    cl.append([-a[1][dim0+0]]); cl.append([-b[1][dim0+0]])
    cl.append([-a[3][dim0+0]]); cl.append([-b[3][dim0+0]])
    cl.append([-c[dim0+0]]); cl.append([-c[dim0+1]]); cl.append([-c[dim0+2]])

sat_solve_constrained("H7 (NO z_nl!) k=4 [P5 only in p1, 2-pebble]", st_H7, v_H7, 4, c_H7_P5_only_p1, conf_limit=200000)
sat_solve_constrained("H7 (NO z_nl!) k=4 [unconstrained]", st_H7, v_H7, 4, None, conf_limit=200000)

# 2) TEST Triplet #1 H6 (m1, s1, z, q8, q20, a3) with:
#    - p2 doesn't use p1, p4 doesn't use p1, out = L ^ p4 (2-pebble friendly!)
#    - AND z (index 3) ONLY in p1 (or z NOT in p2, p4)!
def c_t1_z_only_p1(a, b, c, dim0, cl):
    # z is index 3
    for g in (1, 2, 3):
        cl.append([-a[g][3]]); cl.append([-b[g][3]])
    cl.append([-c[3]])
    # 2-pebble: p2 no p1, p4 no p1, out only p4
    cl.append([-a[1][dim0+0]]); cl.append([-b[1][dim0+0]])
    cl.append([-a[3][dim0+0]]); cl.append([-b[3][dim0+0]])
    cl.append([-c[dim0+0]]); cl.append([-c[dim0+1]]); cl.append([-c[dim0+2]])

sat_solve_constrained("Triplet #1 H6 k=4 [z ONLY in p1, 2-pebble]", st_H6_t1, v_H6_t1, 4, c_t1_z_only_p1, conf_limit=150000)

# 3) TEST Triplet #1 H6 with: p1 = (1 ^ z ^ q20) & q8? No, test z ONLY in p1 without restricting p1's form, AND also test z in p1, p2!
def c_t1_2pebble(a, b, c, dim0, cl):
    # 2-pebble: p2 no p1, p4 no p1, out only p4; ALSO p3 uses p1 ONLY in one factor (so HMR p3 is 1 CCZ!)
    cl.append([-a[1][dim0+0]]); cl.append([-b[1][dim0+0]])
    cl.append([-a[3][dim0+0]]); cl.append([-b[3][dim0+0]])
    cl.append([-b[2][dim0+0]]) # p1 only in left factor of p3
    cl.append([-c[dim0+0]]); cl.append([-c[dim0+1]]); cl.append([-c[dim0+2]])
    # z (index 3) NOT in p3, p4, out (or NOT in p2, p4, out)
    cl.append([-a[2][3]]); cl.append([-b[2][3]])
    cl.append([-a[3][3]]); cl.append([-b[3][3]])
    cl.append([-c[3]])

sat_solve_constrained("Triplet #1 H6 k=4 [z only in p1,p2; 2-pebble]", st_H6_t1, v_H6_t1, 4, c_t1_2pebble, conf_limit=150000)

# 4) TEST Triplet #2 H6 (m1, s1, a2, q8, q20, a3) — 2-pebble AND ZERO-CCZ HMR p3?!
#    Wait: in 2-pebble (p1 -> p3 -> HMR p1 (0!), p2 -> p4 -> HMR p2 (0!), Y9, HMR p4 (0.5), HMR p3 (0.5)):
#    Total Rev paid for H6 = 1.000 paid!
#    WAIT: What if p3 does NOT use p1 at all (depth 2: p1, p2, p3 all deg-2, p4 = (p1^p2)&(p3^...))?!
#    If p1, p2, p3 are ALL deg-2, then p4 uses 3 deg-2s -> needs 3 wires.
#    Check 2-pebble for Triplet #2!
def c_t2_2pebble(a, b, c, dim0, cl):
    cl.append([-a[1][dim0+0]]); cl.append([-b[1][dim0+0]])
    cl.append([-a[3][dim0+0]]); cl.append([-b[3][dim0+0]])
    cl.append([-b[2][dim0+0]])
    cl.append([-c[dim0+0]]); cl.append([-c[dim0+1]]); cl.append([-c[dim0+2]])

sat_solve_constrained("Triplet #2 H6 k=4 [2-pebble, p4=L^p4]", st_H6_t2, v_H6_t2, 4, c_t2_2pebble, conf_limit=150000)

# 5) CHECK ONE MORE HUGE THING FOR TRIPLET #1 & #2:
#    In Triplet #1: what if m1 = maj(c2a, c2b, a2) -> p4 uses ONLY p2, p3 (2-pebble), AND z ONLY in p1, p3 (no z in p2, p4)?
def c_t1_z_p1p3(a, b, c, dim0, cl):
    cl.append([-a[1][dim0+0]]); cl.append([-b[1][dim0+0]])
    cl.append([-a[3][dim0+0]]); cl.append([-b[3][dim0+0]])
    cl.append([-b[2][dim0+0]])
    cl.append([-c[dim0+0]]); cl.append([-c[dim0+1]]); cl.append([-c[dim0+2]])
    cl.append([-a[1][3]]); cl.append([-b[1][3]])
    cl.append([-a[3][3]]); cl.append([-b[3][3]])
    cl.append([-c[3]])

sat_solve_constrained("Triplet #1 H6 k=4 [z only in p1,p3; 2-pebble]", st_H6_t1, v_H6_t1, 4, c_t1_z_p1p3, conf_limit=150000)
