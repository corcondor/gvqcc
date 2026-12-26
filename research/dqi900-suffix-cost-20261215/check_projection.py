"""Project the six-variable phase of the six repeated inverse windows.
Bits 0..9 of t are HMR outcomes in chronological order.
"""
from collections import Counter
from check_suffix import basis, products, linear

output = [
    0xb24e348187df259e,
    0x1b7fc821d11e4a6e,
    0x2dcc4746d0863fda,
    0x02681f97c9e3eae4,
    0x0676f29a748ab72c,
    0x73b66fa0e3e69c00,
    0x0bd082b39935f670,
    0x010cb69dca882f40,
]
inputs = [
    0xaaaaaaaaaaaaaaaa,
    0xcccccccccccccccc,
    0xf0f0f0f0f0f0f0f0,
    0xff00ff00ff00ff00,
    0xffff0000ffff0000,
    0xffffffff00000000,
]
phase = [
    0xf00ff00f0ff00ff0,
    0xaaaa55555555aaaa,
    0xcc33cc3333cc33cc,
    0x6666666666666666,
    0x8e68c2458d428144,
    0x0f8ff0d01f0bf4f0,
    0x0080ffdfeffb0400,
    0x425bf1894171b288,
    0xc29d82f7ae88bf0a,
    0xbb60e8435c49b7ea,
]

checks = [656, 608, 912]


def reduce_mod(row, pivots):
    for k in sorted(pivots, reverse=True):
        if row >> (k-1) & 1:
            row ^= pivots[k][0]
    return row


def main():
    quads = products([2**64-1] + output)
    assert len(basis(quads)) == 30
    assert len(basis(quads + phase)) == 38
    span = basis(quads + inputs)
    assert len(span) == 35
    projected = [reduce_mod(v, span) for v in phase]
    assert len(basis(projected)) == len(basis(checks)) == 3
    a, b, c = (projected[i] for i in (4, 5, 8))
    table = {}
    counts = Counter()
    for t in range(1024):
        h = sum(((m & t).bit_count() & 1) << i for i, m in enumerate(checks))
        y = reduce_mod(linear(phase, t), span)
        assert y == linear([a ^ c, b, c], h)
        assert table.setdefault(h, y) == y
        counts[h] += 1
    assert len(set(table.values())) == 8
    assert set(counts.values()) == {128}
    print("1024 histories, 8 distinct phase classes, 128 histories per class")


if __name__ == "__main__":
    main()
