#!/usr/bin/env python3
"""G6 care-set multiplicative complexity certificate, using only stdlib.
Run: python g6_plucker_certificate.py PATH/TO/invsqrt36_1420_5000_bundle.zip
Also accepts spec_G6.h directly. No KMB-level equivalence claim.
"""
import argparse, itertools, json, re, statistics, time, zipfile
from pathlib import Path

PAIRS = list(itertools.combinations(range(6), 2))
NAMES = 'CPKUVD'

def solve(columns, target):
    piv, kernel = {}, []
    for j, col in enumerate(columns):
        mask = 1 << j
        while col:
            i = col.bit_length() - 1
            if i not in piv:
                piv[i] = col, mask
                break
            v, w = piv[i]
            col ^= v; mask ^= w
        if not col:
            kernel.append(mask)
    sol = 0
    while target:
        i = target.bit_length() - 1
        if i not in piv:
            raise ValueError('No degree <= 4 completion')
        v, w = piv[i]
        target ^= v; sol ^= w
    return sol, kernel, len(piv)

def bilinear(poly, u, v):
    out = 0
    for i, j in PAIRS:
        m = 63 ^ (1 << i) ^ (1 << j)
        if (poly >> m) & 1:
            out ^= (((u >> i) & (v >> j)) ^ ((u >> j) & (v >> i))) & 1
    return out

def analyze(O, X, G):
    # Evaluation of square-free monomials on the 52 care rows.
    M = [O] * 64
    for i in range(1, 64):
        b = i & -i
        M[i] = M[i ^ b] & X[b.bit_length() - 1]
    cols = [i for i in range(64) if i.bit_count() <= 4]
    base, ker, rank = solve([M[i] for i in cols], G)
    def expand(mask):
        return sum(1 << m for j, m in enumerate(cols) if mask >> j & 1)
    base, ker = expand(base), [expand(k) for k in ker]
    C, K, D = 1, 4, 32
    h = 31 # e_C+e_P+e_K+e_U+e_V
    tests = [(h,C), (h,K), (h,D), (C,K)]
    fixed = [bilinear(base, u, v) for u, v in tests]
    variations = [[bilinear(k, u, v) for u, v in tests] for k in ker]
    assert fixed == [0, 0, 1, 1] and not any(map(any, variations))
    # Pfaffian on (h,C,K,D) is 1, independent of unknown B(C,D), B(K,D).
    # Any degree-four ANF computed with <=3 ANDs has decomposable top form;
    # its Hodge-dual alternating 2-form has rank <=2 and Pfaffians zero.
    # Proof is given in the accompanying answer, not in this finite checker.
    C,P,K,U,V,D = X
    p1 = P & V
    p2 = (C ^ U) & (C ^ D)
    p3 = (C ^ V ^ D ^ p1) & (O ^ K)
    p4 = (O ^ K ^ V ^ p3) & (V ^ D ^ p2)
    assert G == V ^ p4
    assert K & (O ^ V) & (O ^ C ^ P ^ U) == 0
    return {'care_rows': O.bit_count(), 'degree4_eval_rank': rank,
            'affine_completion_dim': len(ker), 'completion_count': 1<<len(ker),
            'fixed_B_hC_hK_hD_CK': fixed, 'kernel_variations': variations,
            'pfaffian': 1, 'and_lower_bound': 4, 'four_AND_witness_verified': True,
            'scope': 'G6 on supplied care rows with the six affine inputs; not a paid or KMB lower bound'}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source'); p.add_argument('--repeat', type=int, default=1)
    a = p.parse_args(); path = Path(a.source)
    if path.suffix.lower() == '.zip':
        with zipfile.ZipFile(path) as z:
            s = z.read('proofs_13527/spec_G6.h').decode()
    else:
        s = path.read_text()
    O = int(re.search(r'ONE_M\s*=\s*(\d+)',s)[1]); G = int(re.search(r'G_TARGET\s*=\s*(\d+)',s)[1]); X = list(map(int,re.findall(r'(\d+)ULL',s.split('X_G[6] = {')[1].split('}')[0])))
    assert len(X) == 6 and len({tuple((x>>i)&1 for x in X) for i in range(O.bit_count())}) == O.bit_count()
    times = []
    for _ in range(max(a.repeat,1)):
        t = time.perf_counter_ns(); result = analyze(O, X, G); times.append(time.perf_counter_ns()-t)
    result['median_analysis_ms'] = statistics.median(times)/1e6
    result['repeats'] = len(times)
    print(json.dumps(result,indent=2))
if __name__ == '__main__': main()
