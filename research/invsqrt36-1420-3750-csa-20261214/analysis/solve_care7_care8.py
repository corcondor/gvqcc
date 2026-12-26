# Exact GF(2) quotient degree + ATG/Plucker + SAT MC solver for:
#   1) 7-var care7 (105 / 128 states, vars = [c2a, c2b, a2, z, q8, q20, a3])
#   2) 8-var care8 (136 / 256 states, vars = [c2a, c2b, a2, q24, q8, q20, P5, a3])
# Note: be74d28c uses 5 CCXs for care7 (C11 + 4 for G6) and 6 CCXs for care8 (P10 + C11 + 4 for G6)!
# If care7 has a 4-AND circuit or care8 has a 5-AND circuit, we IMMEDIATELY beat be74d28c on BOTH Fwd AND Rev paid!!

from itertools import combinations
from pysat.solvers import Cadical195

CARE7_MASK = (0xffff77eeffee7766, 0xfffff7eeffee7766)
CARE7_OUT  = (0xfee8000080000000, 0xffffe080fee86000)

CARE8_MASK = [0xffff77eeffee7766, 0x00ff000000f70000, 0xfffff7eeffee7766, 0x00ff000000ff0000]
CARE8_OUT  = [0xfee8000080000000, 0x00e8000000800000, 0xffffe080fee86000, 0x00ff000000fe0000]

def unpack_states(masks, outs, nvar):
    st = []
    for k in range(1 << nvar):
        w, b = k >> 6, k & 63
        if (masks[w] >> b) & 1:
            bits = tuple((k >> j) & 1 for j in range(nvar))
            y = (outs[w] >> b) & 1
            st.append((bits, y))
    return st

st7 = unpack_states(CARE7_MASK, CARE7_OUT, 7)
st8 = unpack_states(CARE8_MASK, CARE8_OUT, 8)
print(f"Loaded st7: {len(st7)} states (pop1={sum(y for _,y in st7)}), st8: {len(st8)} states (pop1={sum(y for _,y in st8)})")

# 1. Compute EXACT minimum degree on the quotient ring F_2[x]/I(care) AND find all low-degree vanishing identities!
def analyze_quotient(name, states, vnames):
    N = len(states)
    nvar = len(vnames)
    ALL = (1 << N) - 1
    vs = [0] * nvar
    tgt = 0
    for i, (b, y) in enumerate(states):
        if y: tgt |= (1 << i)
        for j in range(nvar):
            if b[j]: vs[j] |= (1 << i)

    pivs = {}
    def try_add(v):
        while v:
            b = v.bit_length() - 1
            if b not in pivs:
                pivs[b] = v
                return True
            v ^= pivs[b]
        return False

    def in_span(v):
        while v:
            b = v.bit_length() - 1
            if b not in pivs: return False
            v ^= pivs[b]
        return True

    print(f"\n=== QUOTIENT DEGREE ANALYSIS: {name} (N={N}, nvar={nvar}) ===")
    min_deg = None
    # Track exact vanishing identities of deg <= 2!
    vanish = []
    pivs_rec = {}
    def try_add_rec(v, expr):
        cur = v
        used = [expr]
        while cur:
            b = cur.bit_length() - 1
            if b not in pivs_rec:
                pivs_rec[b] = (cur, used)
                return None
            pv, pu = pivs_rec[b]
            cur ^= pv
            used = used + pu
        return used

    for deg in range(nvar + 1):
        new_dim = 0
        for comb in combinations(range(nvar), deg):
            v = ALL
            for j in comb: v &= vs[j]
            expr = "*".join(vnames[j] for j in comb) if comb else "1"
            if try_add(v):
                new_dim += 1
            if deg <= 2:
                rel = try_add_rec(v, expr)
                if rel is not None:
                    vanish.append(rel)
        hit = in_span(tgt)
        if hit and min_deg is None: min_deg = deg
        print(f"  deg <= {deg}: dim = {len(pivs):3d}/{N} (+{new_dim:2d}), tgt in P_{deg} = {hit}")
        if len(pivs) == N: break
    print(f"  -> EXACT QUOTIENT DEGREE = {min_deg}")
    if vanish:
        print(f"  -> Degree <= 2 vanishing identities on care set ({len(vanish)}):")
        for r in vanish[:10]:
            print("     0 =", " ^ ".join(r))
    return min_deg

v7 = ["c2a", "c2b", "a2", "z", "q8", "q20", "a3"]
v8 = ["c2a", "c2b", "a2", "q24", "q8", "q20", "P5", "a3"]
analyze_quotient("7-var F (care7)", st7, v7)
analyze_quotient("8-var F_raw (care8)", st8, v8)

# 2. SAT MC test for care7 with k = 4 (and symmetry breaking!)
def sat_solve(name, states, vnames, k, conf_limit=500000):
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
    # Symmetry breaking: last gate must appear in output
    clauses.append([c[dim0 + k - 1]])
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
    if res is True:
        model = set(slv.get_model())
        names = ["1"] + list(vnames) + [f"p{g+1}" for g in range(k)]
        print(f"\n*** JACKPOT!! FOUND {k}-AND SOLUTION FOR {name}!! ***")
        for g in range(k):
            us = " ^ ".join(names[j] for j in range(dim0 + g) if a[g][j] in model) or "0"
            vs = " ^ ".join(names[j] for j in range(dim0 + g) if b[g][j] in model) or "0"
            print(f"  p{g+1} = ({us}) & ({vs})")
        cs = " ^ ".join(names[j] for j in range(dim0 + k) if c[j] in model) or "0"
        print(f"  OUT = {cs}")
        slv.delete()
        return True
    print(f"\nSAT {k}-AND for {name}: {'UNSAT' if res is False else 'UNKNOWN (budget hit)'}")
    slv.delete()
    return False

# Wait: ALSO try a 4-AND solution on care7 WITH a known structural hint OR unconstrained!
sat_solve("7-var F (care7)", st7, v7, k=4, conf_limit=200000)
