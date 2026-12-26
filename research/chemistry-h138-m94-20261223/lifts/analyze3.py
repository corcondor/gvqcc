"""Measure the quotient needed to share four Stage 3A projections."""
from collections import Counter
from operator import xor
from functools import reduce
from pathlib import Path
import sys


def rank(columns):
    pivots = {}
    for x in columns:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def main(path):
    f = iter(Path(path).read_bytes().split())
    n3, n2, nt, _, _, _ = (int(next(f), b) for b in [10]*5+[16])

    def read(n):
        return [int(next(f), 16) ^ (int(next(f), 16) << 64) for _ in range(n)]

    rows = [read(n3) for _ in range(n2)]
    p2 = read(n2)
    p3 = read(n3)
    terms = []
    for _ in range(nt+1):
        read(1)
        ap = read(1)[0]
        read(n3)
        bp = read(1)[0]
        ak = read(n2)
        read(nt+1)
        terms.append([ap, bp] + ak)
    assert next(f, None) is None
    j = min(range(n2), key=lambda k: rank(rows[k]))
    print(f"rank(p1*K2)={rank(p2)}, rank(p1*K3)={rank(p3)}, rank(K2[{j}]*K3)={rank(rows[j])}")
    assert nt <= 16, "rank report limited to 65536 targets"
    stats = Counter()
    for tm in range(1 << nt):
        support = [q for q in range(nt+1) if (1 | (tm << 1)) >> q & 1]
        ap, bp, ak = [reduce(xor, (terms[q][k] for q in support)) for k in (0, 1, 2+j)]
        w = p3+p2+[ap,bp]
        stats[rank(w),rank(w+rows[j]+[ak])] += 1
    print(f"(base, extended) rank counts {dict(stats)}")


if __name__ == "__main__":
    main(sys.argv[1])
