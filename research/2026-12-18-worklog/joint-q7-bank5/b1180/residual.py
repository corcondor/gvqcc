"""Test full low-degree residuals after the two leading-term filters."""
import sys
from functools import reduce
from itertools import combinations
from probe import read, extract, compress


def insert(basis, value):
    while value:
        i = value.bit_length()
        if i not in basis:
            basis[i] = value
            return True
        value ^= basis[i]
    return False


def span(rows, more=()):
    basis = dict(more)
    for v in rows:
        insert(basis, v)
    return basis


def contained(basis, value):
    while value:
        i = value.bit_length()
        if i not in basis:
            return False
        value ^= basis[i]
    return True


def monomials(rows, degree):
    return [reduce(int.__and__, r) for r in combinations(rows, degree)]


def forms(rows):
    out = [0]
    for y in rows:
        out += [x ^ y for x in out]
    return out


def splits():
    # Pick a plane and an arbitrary complementary plane in a four-space.
    for a in range(1, 16):
        for b in range(a + 1, 16):
            if b > (a ^ b):
                continue
            ab = [0, a, b, a ^ b]
            c = next(i for i in range(1, 16) if i not in ab)
            abc = ab + [i ^ c for i in ab]
            d = next(i for i in range(1, 16) if i not in abc)
            for j in ab:
                for k in ab:
                    yield a, b, c ^ j, d ^ k


def run(data, candidates):
    W, F, H, M, _ = data
    Z = forms(W)
    late = span([M] + [u & v for row in H for u, v in combinations(row, 2)])
    total = hits = 0
    for line in sorted(candidates):
        a, b, c, d, e, _ = map(int, line.split())
        P = Z[a] & Z[b]
        T = Z[c] & Z[d] & Z[e]
        U = [M] + W + [P]
        cubic = span(monomials(U, 3) + monomials(U, 2), late)
        keep = [j for j, t in enumerate(Z) if contained(cubic, F ^ ((P ^ t) & T))]
        done = set()
        before = total
        for j in keep:
            D = forms([Z[c], Z[d], Z[e], P ^ Z[j]])
            key = tuple(sorted(D))
            if key in done:
                continue
            done.add(key)
            for r, s, t, u in splits():
                Q = D[r] & D[s]
                mn = D[t] & D[u]
                base = span(monomials(U + [Q], 2) + [mn & v for v in U], late)
                total += 1
                if contained(base, F ^ (Q & mn)):
                    hits += 1
                    print('candidate', a, b, c, d, e, j, r, s, t, u)
        print('plane', a, b, c, d, e, 'offsets', keep, 'tested', total-before)
    print('residual tests',total,'survivors',hits)


if __name__ == '__main__':
    with open(sys.argv[2]) as f:
        run(compress(*extract(read(sys.argv[1]))), f)
