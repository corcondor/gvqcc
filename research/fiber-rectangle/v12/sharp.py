"""Sharp universal witness orders for dimensions 1 through 9.
Run after proof_disk.py: python3 sharp.py cases.txt paths.txt
"""
from functools import reduce
from itertools import zip_longest
from math import gcd
import sys
from rotation import verify

# Row d uses pairs 01,23,... and fixes the last symbol for odd d.
# Multiplicities are primitive, before imposing even order.
examples = [
    ('000', (1,)),
    ('001 111', (3, 1)),
    ('002 111', (3, 2)),
    ('022 333 112', (6, 5, 3)),
    ('022 333 114', (6, 4, 3)),
    ('044 255 333 114', (12, 15, 5, 6)),
    ('024 556 333 114', (12, 9, 4, 6)),
    ('066 277 444 335 116', (24, 30, 5, 15, 12)),
    ('046 277 555 337 118', (30, 12, 10, 6, 15)),
]


def det(A):
    if not A:
        return 1
    return sum((-1)**i * a * det([r[:i]+r[i+1:] for r in A[1:]])
               for i, a in enumerate(A[0]))


def lower(d, triples, multiplicity):
    types = [list(map(int, t)) for t in triples.split()]
    assert len(types) == len(multiplicity) == 1+d//2
    assert len({tuple(sorted(t)) for t in types}) == len(types)
    assert all(len(t) == 3 for t in types)
    assert {c for t in types for c in t} == set(range(d))
    A = [[t.count(i)-t.count(i+1) for t in types] for i in range(0, d-1, 2)]
    assert det([row[1:] for row in A]) != 0
    assert all(sum(a*n for a, n in zip(row, multiplicity)) == 0 for row in A)
    assert min(multiplicity) > 0 and reduce(gcd, multiplicity) == 1
    # Any contributing graph has integer counts in this 1D kernel, hence
    # a positive integral multiple of the given vector. Cubic order is even.
    n = sum(multiplicity)
    return n if n % 2 == 0 else 2*n


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require assertions')
    rows = [0]*10
    maxima = [0]*10
    with open(sys.argv[1]) as cases, open(sys.argv[2]) as paths:
        for case, path in zip_longest(cases, paths):
            order = verify(case, path)
            m, p, _, *symbols = map(int, case.split())
            used = set(symbols)
            assert all((x ^ 1) in used for x in used if x < 2*p)
            d = len(used)
            rows[d] += 1
            maxima[d] = max(maxima[d], order)
    assert sum(rows) == 30536
    print('dimension / cases with this many symbols / sharp order / example / counts')
    for d, (triples, multiplicity) in enumerate(examples, 1):
        # Include the singleton balanced supports, witnessed by two vertices.
        upper = max(2, max(maxima[:d+1]))
        assert upper == lower(d, triples, multiplicity)
        print(d, rows[d], upper, triples, multiplicity)
