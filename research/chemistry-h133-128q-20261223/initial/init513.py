import sys, os, random, time, subprocess
from pathlib import Path

from inner import *

import json, itertools
SCR = Path(__file__).resolve().parent
TARGET_EXE=str(SCR/'target_step_omp')
SOLVE_S2=str(SCR/'s4')
N1219=1219
BANK = int(sys.argv[1]) if len(sys.argv) > 1 else 7
SEED_START = int(sys.argv[2]) if len(sys.argv) > 2 else 1
t0 = time.time()
N = 1219; MALL = (1 << N) - 1
wk = getwords(BANK); wp = getwords(BANK - 1)
dk = [wk[i] ^ wp[i] for i in range(35)]
data30 = [dk[i] for i in range(35) if i % 7 < 6]
tags = [wk[i*7 + 5] ^ wk[i*7 + 6] for i in range(5)]
assert tags == [wp[i*7 + 5] ^ wp[i*7 + 6] for i in range(5)]

a_bits = [sum(((a >> b) & 1) << a for a in range(N)) for b in range(11)]
B_hi = [MALL, *a_bits[:4], *a_bits[7:]] + tags
p1_mask=513
lin_p1 = 0
for i in range(len(B_hi)):
    if (p1_mask >> i) & 1: lin_p1 ^= B_hi[i]
cube=tags[0] & a_bits[2]
p1_1219 = a_bits[10] & (MALL ^ cube)
p2_1219 = p1_1219 & a_bits[5]
p3_1219 = p1_1219 & a_bits[6]

rm = {}
for a in range(N):
    hi = a & ~((1 << 4) | (1 << 5) | (1 << 6))
    v1 = (p1_1219 >> a) & 1
    v2 = (p2_1219 >> a) & 1
    v3 = (p3_1219 >> a) & 1
    lo = ((a >> 4) & 1) | ((((a >> 5) & 1) ^ v2) << 1) | ((((a >> 6) & 1) ^ v3) << 2)
    rm.setdefault((hi, v1, v2, v3), {})[lo] = a

sorted_items = sorted(rm.items(), key=lambda it: ({8: 0, 4: 1, 2: 2, 1: 3}[len(it[1])], it[0]))
rows = [d for _, d in sorted_items]
nr = len(rows)
n_f8, n_s4, n_s2, n_s1 = 130, 2, 84, 3
assert (sum(len(d)==8 for d in rows), sum(len(d)==4 for d in rows), sum(len(d)==2 for d in rows), sum(len(d)==1 for d in rows)) == (n_f8, n_s4, n_s2, n_s1)
rng=random.Random(SEED_START)
def log(*a):print('bank',BANK,round(time.time()-t0,2),*a,flush=True)
M_f8 = []
for r in range(n_f8):
    d = rows[r]; row210 = 0
    for j in range(30):
        v0 = (data30[j] >> d[0]) & 1
        for lo in range(1, 8):
            if (((data30[j] >> d.get(lo,d[0])) & 1) ^ v0):
                row210 |= (1 << (7*j + (lo - 1)))
    M_f8.append(row210)
diffs = [r ^ M_f8[0] for r in M_f8[1:]]
V_perp = orth(diffs, 210)

def solve_gf2(A_rows, b_bits, n_vars):
    piv = {}
    for row, rhs in zip(A_rows, b_bits):
        r = row; y = rhs
        while r:
            bl = r.bit_length()
            if bl in piv: pr, py = piv[bl]; r ^= pr; y ^= py
            else: piv[bl] = (r, y); break
        else:
            if y: return None, None
    rref = {}
    for c in sorted(piv.keys()):
        r, y = piv[c]
        for c2 in list(rref.keys()):
            if (r >> (c2 - 1)) & 1:
                r2, y2 = rref[c2]; r ^= r2; y ^= y2
        rref[c] = (r, y)
    x0 = 0
    for c, (r, y) in rref.items():
        if y: x0 |= (1 << (c - 1))
    piv_set = {c - 1 for c in rref.keys()}
    nulls = []
    for f in range(n_vars):
        if f in piv_set: continue
        v = 1 << f
        for c, (r, _) in rref.items():
            if (r >> f) & 1: v |= (1 << (c - 1))
        nulls.append(v)
    return x0, nulls

def to_rows(v1219, m_rows): return sum((((v1219 >> rows[r][0]) & 1) << r) for r in range(m_rows))
fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
fix14_f8 = [to_rows(v, n_f8) for v in fix14_1219]
fix14_136 = [to_rows(v, n_f8 + n_s4) for v in fix14_1219]
fix14_211 = [to_rows(v, nr) for v in fix14_1219]

def eval_vec(xv, hu_f8, hv_f8, coeff_H_f8):
    hu = sum((((hu_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    hv = sum((((hv_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    cH = sum((((coeff_H_f8[j] & xv).bit_count() & 1) << j) for j in range(30))
    return hu, hv, cH

lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]


import functools
@functools.lru_cache(maxsize=32768)
def tensor(u,t):return sum(u<<(7*j) for j in ids(t))
