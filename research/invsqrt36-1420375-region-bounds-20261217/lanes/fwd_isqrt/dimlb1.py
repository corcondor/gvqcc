# dimlb1.py -- exact MC lower bounds for the first isqrt stage blocks by the span argument:
#   every wire value produced by a circuit with m Toffoli-class ops lies in span{1, inputs, a_1..a_m} (a_i = AND outputs),
#   so  m >= dim( span(outputs) / span(1, inputs) )  evaluated on the care set.
# Block = ops [820, END) acting on the top 2J bits of N (wires known from the span map), all other wires untouched.
# Inputs enumerated over every care value of the top bits (top pair != 00); outputs = all wires at END.
import sys, json, itertools
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim

C = fsim.load()
# N bit -> wire at op 820 (from span_790_1300.out, x>=4): N21 q1, N20 q14, N19 q15, N18 q18, N17 q34, N16 q16, N15 q35,
# N14 q8, N13 q20, N12 q12, N11 q33, N10 q10, N9 q5, N8 q6, N7 q11, N6 q2, N5 q19, N4 q4, N3 q3, N2 q0, N1 q32, N0 q22
NW = {21: 1, 20: 14, 19: 15, 18: 18, 17: 34, 16: 16, 15: 35, 14: 8, 13: 20, 12: 12, 11: 33, 10: 10, 9: 5, 8: 6, 7: 11, 6: 2,
      5: 19, 4: 4, 3: 3, 2: 0, 1: 32, 0: 22}


def gf2_rank(M):
    M = M.copy() % 2
    M = M.astype(np.uint8)
    r = 0
    rows, cols = M.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        r += 1
        if r == rows:
            break
    return r


def block_lb(nbits, END, verify_k0=None):
    """top nbits of N free (N21..N(22-nbits)), top pair != 00; other N bits = 0 (they are untouched by the block)."""
    pts = []
    for v in range(1 << nbits):
        top = v >> (nbits - 2)
        if top == 0:
            continue
        pts.append(v)
    pts = np.array(pts, dtype=np.int64)
    st = np.zeros((C.nq, len(pts)), dtype=np.uint8)
    for i in range(nbits):
        b = 21 - i
        st[NW[b]] = (pts >> (nbits - 1 - i)) & 1
    # the k-register wires q13,q17,q26,q28,q30 hold k info at 820; the stage block does not read them (checked below)
    inp = st.copy()
    touched = set()
    for k in range(820, END):
        o = C.ops[k]
        for q in o[2]:
            touched.add(q)
    fsim.run_sample(C, st, 820, END)
    outw = sorted(q for q in touched if not np.array_equal(st[q], inp[q]) or q in [NW[21 - i] for i in range(nbits)])
    ins = [inp[NW[21 - i]] for i in range(nbits)]
    A = np.array([np.ones(len(pts), dtype=np.uint8)] + ins)            # affine basis
    O = np.array([st[q] for q in outw])
    rA = gf2_rank(A)
    rAO = gf2_rank(np.vstack([A, O]))
    # degree bound on the care set is computed elsewhere (degree2.py); here the span bound
    others = sorted(q for q in touched if q not in outw and st[q].any())
    return dict(nbits=nbits, END=END, n_points=len(pts), out_wires=outw, rank_affine=rA, rank_aff_plus_out=rAO,
                span_LB=rAO - rA, nonzero_other_touched=others,
                paid_in_block=sum(1 for k in range(820, END) if C.ops[k][1] in ('CCX', 'CSWAP')))


res = []
for nbits, END in [(4, 836), (6, 881), (8, 937), (10, 1004), (12, 1082), (14, 1172), (16, 1270), (18, 1380)]:
    r = block_lb(nbits, END)
    res.append(r)
    print(json.dumps(r), flush=True)
json.dump(res, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/dimlb1.json', 'w'), indent=1)
