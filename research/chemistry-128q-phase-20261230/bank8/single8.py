"""Exact product test at the 44 -> 46 step. Run beside check_mixed8.py."""
from pathlib import Path
import json
from check_mixed8 import rank, combine


def project(x):
    # Column 0 (77 rows) followed by column 10 (76 rows).
    a = sum(((x >> (16*i)) & 1) << i for i in range(77))
    b = sum(((x >> (16*i + 10)) & 1) << i for i in range(76))
    return a | b << 77


MASK = (1 << 76) - 1


def difference(x):
    return (x ^ (x >> 77)) & MASK


def solve(columns, target):
    """Solve a binary linear system. Return a solution and kernel basis."""
    pivots = {}
    kernel = []
    for j, x in enumerate(columns):
        s = 1 << j
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x, s
                break
            a, b = pivots[i]
            x ^= a
            s ^= b
        else:
            kernel.append(s)
    s = 0
    while target:
        i = target.bit_length()
        if i not in pivots:
            return None, kernel
        a, b = pivots[i]
        target ^= a
        s ^= b
    return s, kernel


def check(current, following, mixed):
    assert rank(current) == len(current) == 44
    assert rank(following) == len(following) == 46
    assert rank(current + following) == 46
    u = list(map(project, current))
    v = list(map(project, following))
    assert rank(u) == 30 and rank(u + v) == 32
    z = []
    for x in v:
        if rank(u + z + [x]) > 30 + len(z):
            z.append(x)
    assert len(z) == 2
    k = [combine(u, hex(r)) for r in solve(list(map(difference, u)), 0)[1]]
    basis = []
    for x in k:
        if rank(basis + [x]) > len(basis):
            basis.append(x)
    k = basis
    e, p = MASK << 77, project(mixed)
    assert rank(k) == 28 and rank(k + [e, p]) == rank(u + [e, p]) == 30
    assert rank([difference(x) for x in u + z]) == 4
    # The products need not lift from the extra two projected dimensions
    # if no individual product can even hit either of them in this projection.
    counts = [0, 0]
    for w in [z[0], z[1], z[0] ^ z[1]]:
        for shift in [0, e, p, e ^ p]:
            target = w ^ shift
            for a, b in [(0, e), (0, p), (0, e ^ p), (e, p)]:
                # (a+x)(b+y) with x,y in K. The difference kills xy.
                cols = [t & difference(b) for t in k] + [t & difference(a) for t in k]
                base, kernel = solve(cols, difference(target ^ (a & b)))
                if base is None:
                    continue
                assert a == e and b == p and len(kernel) == 2
                counts[0] += 1
                for j in range(1 << len(kernel)):
                    s = base ^ combine(kernel, hex(j))
                    x = combine(k, hex(s & ((1 << len(k)) - 1)))
                    y = combine(k, hex(s >> len(k)))
                    r = ((a ^ x) & (b ^ y)) ^ target
                    assert not difference(r)
                    assert rank(k + [r]) > 28
                    counts[1] += 1
    assert counts == [12, 48]
    print('44 -> 46: rank-one difference 0/36, rank-two difference 12/12, full hits 0/48')


if __name__ == '__main__':
    import argparse
    import check_mixed8 as proof
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('submission', type=Path)
    path = parser.parse_args().submission
    raw = json.loads(Path(proof.__file__).with_name('mixed8.json').read_text())
    assert len(raw['routes']) == 1
    original = proof.quadratic_step
    tested = []

    def observe(columns, target):
        following = original(columns, target)
        if len(columns) == 44:
            check(columns, following, target[37])
            tested.append(1)
        return following

    proof.quadratic_step = observe
    proof.verify(path)
    assert tested == [1]
