"""Fixture-only oracle: carryless long reduction, sequential interpolation, direct products.

This deliberately shares no import or field tables with the compiler. CPU
choices in this file serve only to construct expected data and local ABI inputs.
"""
from argparse import ArgumentParser
from functools import lru_cache, reduce
from itertools import chain
from operator import xor
from pathlib import Path
import csv
import json
import random
import struct

N, MASK, DEG = 35, 4095, 12
S_BITS = 840
SEED = 0x1DECEB11


def product(a, b):
    if a > b:
        a, b = b, a
    return mul(a, b)


@lru_cache(maxsize=524288)
def mul(a, b):
    t = 0
    while a:
        low = a & -a
        t ^= b << (low.bit_length() - 1)
        a ^= low
    while t.bit_length() > DEG:
        t ^= 4179 << (t.bit_length() - 13)
    return t


def power(x, n):
    t = 1
    while n:
        if n & 1:
            t = product(t, x)
        x = product(x, x)
        n >>= 1
    return t


@lru_cache(maxsize=4096)
def inverse(x):
    assert x
    return power(x, 4094)


def peval(p, x):
    v = 0
    for c in reversed(p):
        v = product(v, x) ^ c
    return v


def loc(roots):
    P = [1]
    for x in roots:
        P = [product(P[0], x)] + [P[i-1] ^ product(P[i], x) for i in range(1,len(P))] + [1]
    return P


def fold(values):
    return reduce(xor, values, 0)


def pack(values):
    return sum(v << (DEG * i) for i, v in enumerate(values))


def t_at(s, x, beta_opp):
    return peval(s[N:][::-1], x) ^ product(beta_opp, peval(s[:N][::-1], x))


def reference_numerator(s, p):
    return [s[i] ^ fold(product(s[i-j], p[j-1]) for j in range(1, i+1)) for i in range(N)]


# The natural order is independently obtained by modular exponentiation;
# checking roots is an additional check of the points selected for the circuit.
A = [power(2, 117*i) for i in range(N)]
B = [power(2, 117*i+1) for i in range(N)]
POINT_INDEX = {power(2, i): i for i in range(4095)}
BETA = power(2, N)
DELTA = BETA ^ 1
assert len(set(A+B)) == 2*N and all(power(x, N) == 1 for x in A)
assert all(power(y, N) == BETA for y in B)


def moments(roots, values):
    s = [0] * (2*N)
    for x, e in zip(roots, values):
        v = e
        for j in range(len(s)):
            v = product(v, x)
            s[j] ^= v
    return s


def direct_amplitudes(roots, p, n):
    derivative = [c if i % 2 == 0 else 0 for i,c in enumerate(p[1:])]
    return [product(peval(n, x), inverse(product(x, peval(derivative, x)))) for x in roots]


def dotrow(row, pair):
    return product(row[0], pair[0]) ^ product(row[1], pair[1])


def leaf_reference(p, v, x):
    d = x ^ A[0]
    if p == 0:
        return d, v
    return 1 ^ product(inverse(p), v), product(d, v)


def sequential_block(nodes, pairs, targets, shifts):
    """Evaluate the normalized weak-Popov basis on fixed targets.

    Maintain all requested values and update them directly at each accepted
    constraint. No half-GCD, rank-one transfer, or gate implementation is used.
    """
    shifts = list(shifts)
    m = [[[1,0], [0,1]] for _ in targets]
    index = {x: i for i, x in enumerate(targets)}
    for x, pair in zip(nodes, pairs):
        live = m[index[x]]
        residual = [dotrow(row, pair) for row in live]
        assert residual != [0,0]
        k = min((i for i, r in enumerate(residual) if r), key=lambda i: (shifts[i], i))
        other = 1-k
        lam = product(residual[other], inverse(residual[k]))
        shifts[k] += 1
        for y, mat in zip(targets, m):
            prior = mat[k]
            mat[other] = [u ^ product(lam,v) for u,v in zip(mat[other], prior)]
            mat[k] = [product(y ^ x, v) for v in prior]
    return m, shifts


def from_carriers(p, w, t_a, t_b):
    left, shifts = sequential_block(A, [(1,t) for t in t_a], A+B, (1,0))
    residuals = [tuple(dotrow(r, (1,t)) for r in m) for m,t in zip(left[N:], t_b)]
    right, finish = sequential_block(B, residuals, A+B, shifts)
    selected = min(range(2), key=lambda k: finish[k])
    assert selected == 1 and finish == [71-w, w]
    v0, v1, out0, out1 = [], [], [], []
    for idx, (a,b) in enumerate(residuals):
        i = N + idx
        j, denom = (1, a) if a else (0, b)
        v, u = [product(row[j], inverse(denom)) for row in right[i]]
        left_mat = left[i]
        assert product(left_mat[0][0],left_mat[1][1]) ^ product(left_mat[0][1],left_mat[1][0]) == DELTA
        full_col = [dotrow(row,(left_mat[0][1], left_mat[1][1])) for row in right[i]]
        assert full_col == [product(DELTA,v), product(DELTA,u)]
        assert full_col[selected] == peval(p,B[idx])
        assert all(right[i][j] == [product(z,b),product(z,a)] for j,z in enumerate((v,u)))
        v0.append(v)
        v1.append(u)
        out0.append(full_col[0])
        out1.append(full_col[1])
    for i, x in enumerate(A):
        assert all(dotrow(row, (1, t_a[i])) == 0 for row in left[i])
        v = tuple(row[1] for row in left[i])
        projected = [dotrow(row, v) for row in right[i]]
        assert projected[selected] == peval(p, x)
    carrier = v0 if selected == 0 else v1
    return carrier, v0+v1, out0+out1, selected, sum(a == 0 for a,_ in residuals)


def case(rng, w, mode):
    nodes = A+B
    pool = list(range(1,4096)) if mode in (0,1,4,5) else nodes
    roots = rng.sample(pool,w)
    values = [rng.randrange(1,4096) for _ in roots]
    if mode in (1,5):
        values = [inverse(product(x, foldprod(x ^ y for y in roots if y != x))) for x in roots]
    if mode == 3:
        roots = rng.sample([u for u in nodes if u not in (A[0],B[0])], w)
    if mode == 6 and w >= 2:
        roots = [A[0],B[0]] + rng.sample([u for u in nodes if u not in (A[0],B[0])], w-2)
        values[1] = product(values[0],inverse(BETA))
    if mode == 7 and w == 35:
        roots, values = A[:], [1]*35  # #661 witness P = X^35 + 1
    return roots, values


def foldprod(values):
    v = 1
    for x in values:
        v = product(v,x)
    return v


def public_mask(rng, n, i):
    if i % 16 == 0:
        return 0
    if i % 16 == 1:
        return 1 << (i % n)
    if i % 16 == 2:
        return (1 << n) - 1
    return rng.getrandbits(n)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    out = cli.parse_args().directory
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    layouts = {
        "raw_to_a": (840,0,840), "a_to_b": (840,0,840), "chart_phase": (840,1260,840),
        "loewner_phase": (840,15540,840),
        "numerator": (840,0,840), "numerator_inverse": (840,0,840),
        "right_carrier_scale": (840,0,840), "left_carrier_accumulate": (96,0,96),
        "carrier_to_locator_ring": (846,0,840), "carrier_to_locator": (846,0,840), "carrier_phase": (846,840,840),
        "carrier_to_clean_locator": (889,0,840), "clean_locator_phase": (889,840,840),
        "leaf_forward": (889,0,840), "leaf_phase": (889,840,840),
    }
    lanes = {k: [] for k in layouts}
    meta = []

    def add(name, before, after, mask=0, sign=0):
        lanes[name].append((before, after, mask, sign))

    def frames(s):
        return [t_at(s,x,BETA) for x in A], [t_at(s,x,1) for x in B]

    def add_leaf(s, t_a, t_b, i, probe=True):
        p = t_a[0]
        raw = pack(s)
        uv = leaf_reference(p, t_b[0], B[0])
        rec = inverse(p) if p else 0
        add("leaf_forward", raw, pack(s[:N]+t_b+[p,rec,*uv]) | (int(p != 0) << 888))
        if probe:
            m = public_mask(rng,840,i)
            h = pack(chain.from_iterable(leaf_reference(p,t,x) for t,x in zip(t_b,B)))
            add("leaf_phase",raw,raw,m,(m&h).bit_count()&1)
        return uv

    for w in range(36):
        for mode in range(8):
            i = 8*w+mode
            roots, values = case(rng,w,mode)
            s = moments(roots,values)
            P = loc(roots)
            padded = [0]*(N-w)+P
            tail = padded[-2::-1]
            s0 = s[:N]
            n = reference_numerator(s0,tail)
            assert all(v == 0 for v in n[w:])
            h = s0[:]
            for j in range(N, 2*N):
                h.append(fold(product(padded[k],h[j+k-N]) for k in range(N)))
            assert h == s
            padded_n = list(reversed(n))
            amps = direct_amplitudes(roots,padded,padded_n)
            assert amps == values
            # Full 49,140-bit public mask, tested on the independent amplitude
            # reference. The emitted phase routines use local dual masks only.
            full_mask = public_mask(rng,49140,i)
            gold = fold(((full_mask >> (12*POINT_INDEX[x])) & e).bit_count()&1 for x,e in zip(roots,values))
            oracle = fold(((full_mask >> (12*POINT_INDEX[x])) & e).bit_count()&1 for x,e in zip(roots,amps))
            assert gold == oracle

            t_a,t_b = frames(s)
            c, both, both_out, selected, infinity = from_carriers(P, w, t_a, t_b)
            raw, ca, cb = pack(s),pack(s0+t_a),pack(s0+t_b)
            add("raw_to_a",raw,ca)
            add("a_to_b",ca,cb)
            m = public_mask(rng,1260,i)
            add("chart_phase",raw,raw,m,(m & (ca | (pack(t_b)<<840))).bit_count()&1)
            add("right_carrier_scale",pack(both),pack(both_out))
            loc_input = pack(s0+c) | ((35-w) << S_BITS)
            got_p = pack(s0+tail) | ((35-w) << S_BITS)
            add("carrier_to_locator",loc_input,got_p)
            add("carrier_to_locator_ring",loc_input,got_p)
            add("carrier_to_clean_locator",loc_input,pack(s0+tail))
            num_in, num_out = pack(s0+tail),pack(n+tail)
            add("numerator",num_in,num_out)
            add("numerator_inverse",num_out,num_in)
            m = public_mask(rng,840,i+3)
            add("carrier_phase",loc_input,loc_input,m,(m&num_out).bit_count()&1)
            add("clean_locator_phase",loc_input,loc_input,m,(m&num_out).bit_count()&1)
            u,v = add_leaf(s,t_a,t_b,i)
            if mode in (1,5) and w:
                assert s[:w] == [0]*(w-1)+[1]
            if mode == 3:
                assert not t_a[0]
            if mode == 6 and w >= 2:
                assert t_a[0] == t_b[0] != 0 and u == 0 and v
            meta.append([i,w,mode,int(bool(set(roots)&set(A+B))),t_a[0],u,v,selected,
                         infinity,gold," ".join(map(str,roots))," ".join(map(str,values)),
                         f"{full_mask:012285x}"])
    # Arbitrary raw syndrome moments as well as weights 0..35. Direct
    # contraction of H on both sides, with reversed monomial vectors.
    mon_a = [[power(x,N-1-k) for k in range(N)] for x in A]
    mon_b = [[power(y,N-1-k) for k in range(N)] for y in B]
    for i in range(72):
        if i < 36:
            roots, values = case(rng,i,6)
            s = moments(roots,values)
        else:
            s = [rng.randrange(4096) for _ in range(70)]
        left = [[fold(product(c,s[j+k]) for k,c in enumerate(a)) for j in range(N)] for a in mon_a]
        entries = [fold(product(u,v) for u,v in zip(row,b)) for row in left for b in mon_b]
        m = public_mask(rng,14700,i)
        raw = pack(s)
        add("loewner_phase",raw,raw,m,(m & pack(entries)).bit_count()&1)
    for i in range(840):
        raw=1<<i
        s=[(raw>>(12*j))&4095 for j in range(70)]
        a,b=frames(s)
        add("raw_to_a",raw,pack(s[:N]+a))
        add("a_to_b",pack(s[:N]+a),pack(s[:N]+b))
    for p in range(4096):
        s=[0]*69+[p]
        add_leaf(s,[p]*N,[p]*N,p,probe=False)
    for i in range(128):
        s=[rng.randrange(4096) for _ in range(70)]
        a,b=frames(s)
        add_leaf(s,a,b,i,probe=True)
        p=[rng.randrange(4096) for _ in range(N)]
        n=reference_numerator(s[:N],p)
        add("numerator",pack(s[:N]+p),pack(n+p))
        add("numerator_inverse",pack(n+p),pack(s[:N]+p))
    for i in range(512):
        values=[rng.randrange(4096) for _ in range(8)]
        a,b,c,d, v,w, u,z = values
        if i % 8 == 0:  # singular and zero outputs are admissible dirty targets
            a,b,c,d=1,0,1,0
            values[:4]=[a,b,c,d]
        add("left_carrier_accumulate",pack(values),
            pack(values[:6]+[u^dotrow((a,b),(v,w)), z^dotrow((c,d),(v,w))]))

    for name, (nq,nb,split) in layouts.items():
        with (out/(name+".bin")).open("wb") as f:
            f.write(struct.pack("<IIII",len(lanes[name]),nq,nb,split))
            for before, after, mask, phase in lanes[name]:
                f.write(before.to_bytes((nq+7)//8,"little"))
                f.write(after.to_bytes((nq+7)//8,"little"))
                f.write(mask.to_bytes((nb+7)//8,"little"))
                f.write(bytes([phase]))
    with (out/"legal_cases.csv").open("w",newline="",encoding="ascii") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(("shot","weight","mode","chart_intersection","pivot","first_right_u",
                         "first_right_v","selected_row","right_infinities","full_mask_phase",
                         "roots","amplitudes","full_mask_hex"))
        writer.writerows(meta)
    info={"seed":SEED, "legal_per_weight":8, "shots":{k:len(v) for k,v in lanes.items()},
          "legal_zero_pivot":sum(row[4]==0 for row in meta),
          "legal_first_right_infinity":sum(row[5]==0 for row in meta),
          "legal_chart_intersection":sum(row[3] for row in meta),
          "legal_selected_rows":[sum(row[7]==j for row in meta) for j in range(2)],
          "legal_top_right_infinities":sum(row[8] for row in meta)}
    (out/"fixtures.json").write_text(json.dumps(info,indent=2)+"\n",encoding="ascii")
    print(json.dumps(info),flush=True)


if __name__=="__main__":
    main()
