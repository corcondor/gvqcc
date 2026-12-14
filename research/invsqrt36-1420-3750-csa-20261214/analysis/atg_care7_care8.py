# ARITHMETIC TENSOR GEOMETRY (ATG) ANALYSIS OF care7 (105 states, deg 5) AND care8 (136 states, deg 5)!
# 1) Check ALL 127 (for care7) / 255 (for care8) affine hyperplanes H = {l(x) = 0}:
#    What is deg(F | l=0) and deg(F | l=1) on the quotient ring?!
#    IF ANY affine hyperplane l drops deg(F | l=0) <= 3 or <= 4, we IMMEDIATELY get a constructive 4-AND / 5-AND decomposition!!
# 2) Check ALL rank-1 quadratic divisors u & v (where deg(F | u&v = 0) <= 4, i.e., F is divisible by u & v mod P_4)!
# 3) Check exact dimension of the annihilator ideal and minimal degree-5 representation of F!

from itertools import combinations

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

def quotient_deg(states, nvar, mask_bits=None):
    # Compute exact quotient degree of y on subset of states (where mask_bits is bitmask of active rows)
    if mask_bits is None:
        sub = states
    else:
        sub = [states[i] for i in range(len(states)) if (mask_bits >> i) & 1]
    N = len(sub)
    if N == 0: return -1
    ALL = (1 << N) - 1
    vs = [0] * nvar
    tgt = 0
    for i, (b, y) in enumerate(sub):
        if y: tgt |= (1 << i)
        for j in range(nvar):
            if b[j]: vs[j] |= (1 << i)
    if tgt == 0: return 0
    pivs = {}
    def add(v):
        while v:
            b = v.bit_length() - 1
            if b not in pivs: pivs[b] = v; return
            v ^= pivs[b]
    def contains(v):
        while v:
            b = v.bit_length() - 1
            if b not in pivs: return False
            v ^= pivs[b]
        return True
    for deg in range(nvar + 1):
        for comb in combinations(range(nvar), deg):
            v = ALL
            for j in comb: v &= vs[j]
            add(v)
        if contains(tgt): return deg
    return nvar + 1

def fmt_lin(vnames, m, c=0):
    ts = (["1"] if c else []) + [vnames[j] for j in range(len(vnames)) if (m >> j) & 1]
    return " ^ ".join(ts) if ts else "0"

def scan_hyperplanes(name, states, vnames):
    N = len(states)
    nvar = len(vnames)
    ALL = (1 << N) - 1
    vs = [0] * nvar
    tgt = 0
    for i, (b, y) in enumerate(states):
        if y: tgt |= (1 << i)
        for j in range(nvar):
            if b[j]: vs[j] |= (1 << i)

    print(f"\n=== ATG HYPERPLANE DEGREE-DROP SCAN: {name} (N={N}) ===")
    hits = []
    for m in range(1, 1 << nvar):
        lv = 0
        for j in range(nvar):
            if (m >> j) & 1: lv ^= vs[j]
        # Check restriction to l == 0 (lv ^ ALL) and l == 1 (lv)
        d0 = quotient_deg(states, nvar, lv ^ ALL)
        d1 = quotient_deg(states, nvar, lv)
        if min(d0, d1) <= 4:
            hits.append((min(d0, d1), max(d0, d1), d0, d1, m))
    hits.sort()
    print(f"  Found {len(hits)} linear forms dropping quotient degree <= 4 on at least one half-space!")
    for mn, mx, d0, d1, m in hits[:25]:
        print(f"    l = {fmt_lin(vnames, m):30s} -> deg(l=0)={d0}, deg(l=1)={d1}")

    # ALSO check ALL degree-3/4/5 representation: what are the EXACT missing states of care7?!
    if nvar == 7:
        print("\n=== MISSING STATES IN care7 (23 out of 128) ===")
        present = {b for b, _ in states}
        missing = []
        for k in range(128):
            b = tuple((k >> j) & 1 for j in range(7))
            if b not in present:
                missing.append(b)
        for b in missing:
            print("  miss:", dict(zip(vnames, b)))

    # NOW CHECK: FOR EACH linear form l with deg(l=0) <= 3 or deg(l=1) <= 3,
    # Check ALL rank-1 quadratics u & v on care7: does deg(F mod u&v = 0) <= 4?
    # Better yet: build P_4 basis on full care set, reduce tgt mod P_4 -> tgt_5!
    # Check which products u & v & w_3 (or just u & v) kill tgt mod P_4!
    piv4 = {}
    def add4(v):
        while v:
            b = v.bit_length() - 1
            if b not in piv4: piv4[b] = v; return
            v ^= piv4[b]
    def red4(v):
        while v:
            b = v.bit_length() - 1
            if b not in piv4: break
            v ^= piv4[b]
        return v
    for deg in range(5):
        for comb in combinations(range(nvar), deg):
            v = ALL
            for j in comb: v &= vs[j]
            add4(v)

    # Check if there exists a SINGLE linear form l such that (l & tgt) in P_4 (i.e. l * F == 0 mod P_4, meaning (1^l) divides F mod P_4)!
    # Wait: if F == (1^l) * Q mod P_4, then l * F == 0 mod P_4? NO! l * F has degree 6, not 4!
    # The EXACT test for "(1^l) divides F mod P_4" is: deg(F | l=1) <= 4!! (Which we ALREADY computed above as d0/d1 <= 4!!)
    # AND the EXACT test for "(u & v) divides F mod P_4" (meaning F = (u & v) * Q_3 + R_4) is:
    #   deg(F | (u&v == 0)) <= 4!!
    # Check ALL pairs of affine forms (u, v) for care7!
    if nvar == 7:
        print("\n=== ATG RANK-1 QUADRATIC DIVISOR SCAN ON care7: deg(F | u&v == 0) <= 4 ===")
        # Build all 254 non-constant affine forms
        affs = []
        for m in range(1, 128):
            lv = 0
            for j in range(7):
                if (m >> j) & 1: lv ^= vs[j]
            affs.append((lv, fmt_lin(vnames, m, 0)))
            affs.append((lv ^ ALL, fmt_lin(vnames, m, 1)))
        # Wait: checking 254*253/2 = 32,131 pairs with quotient_deg would take ~10s, let's check a fast necessary condition FIRST!
        # Necessary & SUFFICIENT condition for deg(F | M) <= 4:
        #   Let D be the dual annihilator space of P_4 on care7 (dim = 105 - 93 = 12 dual vectors!!).
        #   Every dual vector d in D satisfies <d, P_4> = 0!
        #   F has deg <= 4 on subset M (i.e. F|_M in P_4|_M) IFF there is NO dual vector d in D supported inside M with <d, F> = 1!!
        #   WAIT A SECOND!! THAT'S PURE LINEAR ALGEBRA ON A 12-DIMENSIONAL DUAL SPACE — IT TAKES 0.05 SECONDS FOR ALL 32,131 PAIRS!!
        # Let's compute the 12-dim dual basis D = ker(P_4^T) right now!
        # Build matrix of P_4 (93 rows x 105 cols), RREF on cols -> 12 nullspace vectors!
        rows = list(piv4.values())
        # RREF over bits 0..N-1:
        rref = {}
        for v in rows:
            for b in sorted(rref.keys(), reverse=True):
                if (v >> b) & 1: v ^= rref[b]
            if v:
                p = v.bit_length() - 1
                for k in list(rref.keys()):
                    if (rref[k] >> p) & 1: rref[k] ^= v
                rref[p] = v
        piv_cols = set(rref.keys())
        free_cols = [c for c in range(N) if c not in piv_cols]
        dual = []
        for fc in free_cols:
            dv = 1 << fc
            for pc, row in rref.items():
                if (row >> fc) & 1: dv |= (1 << pc)
            dual.append(dv)
        # Verify <dv, P_4> == 0!
        for dv in dual:
            for rv in rows:
                assert ((dv & rv).bit_count() & 1) == 0
        # Split dual into D0 (<dv, tgt> == 0) and one d1 (<d1, tgt> == 1)!
        d_odd = [dv for dv in dual if ((dv & tgt).bit_count() & 1) == 1]
        print(f"  Dual space dim(P_4^perp) = {len(dual)}, odd against F = {len(d_odd)}")
        # Check for EVERY subset M = (u&v == 0) = ~(u & v) whether ANY linear combination of `dual` is supported in M and odd against F!
        # Equivalent: let Q = u & v (the complement of M, i.e., where u&v == 1).
        # F|_M in P_4|_M  <==>  the dual functional v -> <v, F> on dual is a linear combination of the coordinate projections {v -> (v & Q)}!!
        # i.e., for every dv in dual, if (dv & Q) == 0 then <dv, F> == 0!!
        # In other words: on the 12-dim space `dual`, the map dv -> (dv & Q, <dv, F>) has <dv, F> in the row span of (dv & Q)!
        # Check fast: form 12 vectors of length (1 + pop(Q))? Even faster: just RREF the 12 masked vectors (dv & Q) with augmented bit <dv, F> at bit N!!
        def deg_le_4_outside(Q):
            # True iff F|_{~Q} has deg <= 4!
            # Check if (dv & Q) == 0 implies <dv, F> == 0 across span(dual)!
            # i.e., augment each dv with bit (1<<N) if <dv,F>==1, mask low N bits by Q, and check if (1<<N) is in span!
            basis = {}
            for dv in dual:
                v = (dv & Q)
                if ((dv & tgt).bit_count() & 1): v |= (1 << N)
                # reduce low bits ONLY (wait: put high bit at bit 0, low bits shifted << 1? NO! Put low bits at high positions and aug bit at bit 0!!)
                v = ((dv & Q) << 1) | ((dv & tgt).bit_count() & 1)
                while v:
                    b = v.bit_length() - 1
                    if b == 0: return False # Found dual vector supported in ~Q with <d, F> = 1!!
                    if b not in basis: basis[b] = v; break
                    v ^= basis[b]
            return True

        # Check linear forms first (sanity check!)
        lin_ok = [(nm) for lv, nm in affs if deg_le_4_outside(lv)]
        print(f"  [Dual check] Linear divisors (deg(F|l=0)<=4): {len(lin_ok)} -> {lin_ok[:10]}")

        # Check ALL rank-1 quadratic divisors u & v (where neither u nor v alone is a linear divisor)!
        lin_set = set(lin_ok)
        quad_hits = []
        n_aff = len(affs)
        for i in range(n_aff):
            li, ni = affs[i]
            if ni in lin_set: continue
            for j in range(i + 1, n_aff):
                lj, nj = affs[j]
                if nj in lin_set: continue
                Q = li & lj
                if Q == 0 or Q == li or Q == lj: continue
                if deg_le_4_outside(Q):
                    quad_hits.append((Q.bit_count(), ni, nj))
        quad_hits.sort()
        print(f"  *** FOUND {len(quad_hits)} NON-TRIVIAL RANK-1 QUADRATIC DIVISORS (u & v) OF F mod P_4!! ***")
        for cnt, ni, nj in quad_hits[:20]:
            print(f"    pop(Q)={cnt:2d}: ({ni}) & ({nj})")

v7 = ["c2a", "c2b", "a2", "z", "q8", "q20", "a3"]
v8 = ["c2a", "c2b", "a2", "q24", "q8", "q20", "P5", "a3"]
st7 = unpack_states(CARE7_MASK, CARE7_OUT, 7)
st8 = unpack_states(CARE8_MASK, CARE8_OUT, 8)
scan_hyperplanes("7-var F (care7)", st7, v7)
scan_hyperplanes("8-var F_raw (care8)", st8, v8)
