"""Inspect the final 94-address-function cut of Chemistry bank zero.

Pass the JSON array [L, W, P, x, y, z] used by terminal9.generate.
"""
import json
import sys
from pathlib import Path
from terminal9 import decompose, combine, add

def check(job):
    L, W, P, x, y, z = job
    Y, _, start, _, flags = decompose(L, P, x, y, z)
    assert start == 91 and flags == [1, 2, 3] and len(W) >= len(Y) == 94
    V = [combine(L, m) for m in Y]
    F = V[:start]
    R = V[start:]
    A, B, C = R
    basis = {}
    for j, t in enumerate(F):
        for s in F[:j + 1]:
            add(basis, s & t)
    def extend(base, live, new):
        ext = dict(base)
        for t in live:
            add(ext, new & t)
        return ext
    def inside(base, elt):
        return not add(base, elt, install=False)[0]
    assert all(inside(basis, a ^ b) for a, b in zip(
        R, [P & x & y, P & x & z, (P ^ F[0]) & x & y & z]))
    assert not any(inside(basis, combine(R, i)) for i in range(1, 8))
    print('F', len(F), 'Q(F)', len(basis))
    for b in [0, 1]:
        w = x & (y ^ b * P)
        T = extend(basis, F, w)
        U = extend(T, F + [w], A)
        assert inside(T, A)
        assert inside(U, C)
        assert not inside(U, C ^ B)
        print('w=x(y+bP)', b, 'A in Q(F,w)', inside(T, A),
              'C+bB in Q(F,w,A)', inside(U, C ^ b * B))
    # Adding a constant to a factor changes w only by a member of F.
    # A change of basis in the factor plane has the same property.
    forms = [combine([x, y, z, P], i) for i in range(16)]
    planes = [(i, j) for j in range(2, 16) for i in range(1, j) if j < i ^ j]
    assert len(planes) == 35
    for d in (1, 2, 3):
        D = combine(R, d)
        accepted = set()
        for i, j in planes:
            w = forms[i] & forms[j]
            T = extend(basis, F, w)
            if inside(T, D):
                U = extend(T, F + [w], D)
                accepted.update(r for r in range(4, 8) if inside(U, combine(R, r)))
        print('retained D', d, 'C-containing corrections', sorted(accepted))
        assert accepted == {1: {4, 5}, 2: {4, 6}, 3: {5, 6}}[d]

if __name__ == '__main__':
    check(json.loads(Path(sys.argv[1]).read_text()))
