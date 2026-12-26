"""Exact equality test for a small fiber table. Input: {"k":k, "f":[s][u][v]}.

Checks admissibility of the ANCHORED mixed part, not of discarded local phases.
No trigonometric floating point comparisons enter the equality decision.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
import argparse
import json


def bits(n):
    if n <= 0 or n & (n-1):
        raise ValueError('each table dimension must be a positive power of two')
    return n.bit_length()-1


def assess(k, f):
    if not isinstance(k, int) or not 1 <= k <= 64:
        raise ValueError('expected 1 <= k <= 64')
    if not f or not f[0] or not f[0][0]:
        raise ValueError('expected nonempty [label][left][right] array')
    R, U, V = len(f), len(f[0]), len(f[0][0])
    r, left, right = map(bits, (R, U, V))
    if any(len(block) != U or any(len(row) != V or not all(isinstance(x, int) for x in row)
                                   for row in block) for block in f):
        raise ValueError('ragged table or noninteger entry')
    if R*(U*V)**2 > 10**7:
        raise ValueError('demo limited to 10^7 ordered rectangles')
    q = 1 << k
    coeff = [(z-row[0]-block[0][v]+block[0][0]) % q
             for block in f for row in block for v,z in enumerate(row)]
    for i in range(r+left+right):
        for mask in range(len(coeff)):
            if mask >> i & 1:
                coeff[mask] = (coeff[mask]-coeff[mask ^ (1 << i)]) % q
    for index, value in enumerate(coeff):
        if value and value % (1 << (index.bit_count()-1)):
            raise ValueError(f'mixed coefficient at mask {index} violates the degree condition')
    t = gcd(q, *coeff).bit_length()-1
    if t == k:
        return {'status': 'separable', 'gap': '0', 't': t}
    hist = Counter()
    for block in f:
        for a, b in product(block, repeat=2):
            diff = Counter((x-y) % q for x,y in zip(a,b))
            for x, y in product(diff, repeat=2):
                hist[(x-y) % q] += diff[x]*diff[y]
    def J(a): return 2*Q(1, 1 << a)*(1-Q(1, 1 << a))
    L = min(J(a)*J(b)/(1 << c) for a,b,c in product(range(1,left+1), range(1,right+1), range(r+1))
            if a+b+c <= t+1)
    mass = Q(sum(count for x,count in hist.items() if (x >> t) & 1), hist.total())
    step = 1 << t
    tight = mass == L and set(hist) <= {0, step, q-step}
    m = k-t
    exponent = max(2*t+4, k*(2*m+1), k*(m+3))
    return {'status': 'extremal' if tight else 'nonextremal', 't': t, 'm': m,
            'first_layer_mass': str(mass), 'L': str(L), 'D_star': exponent,
            'excess_over_lambda_at_least': str(0 if tight else Q(1, 1 << exponent)),
            'rectangle_histogram': dict(sorted(hist.items()))}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', help='file containing a JSON object with k and f')
    args = parser.parse_args()
    print(json.dumps(assess(**json.loads(Path(args.source).read_text())), indent=2))
