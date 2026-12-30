"""Verify the conditional Bank 8 constructions directly from angle_words.

This is NOT an executable KMB. Each list called 'missing' contains independent
truth tables for which no circuit is supplied. A mask in the other lists uses
bit i for the i-th available function. All sums are in GF(2).
"""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np

N = 1219
FULL = (1 << N) - 1
TARGET_SHA = '1f83fa82a8ce8c6d2725a28519caffac54e36e4e21d105085c090fad282768c6'


def rank(columns):
    b = {}
    for v in columns:
        while v:
            j = v.bit_length()
            if j not in b:
                b[j] = v
                break
            v ^= b[j]
    return len(b)


def combine(columns, coefficient):
    v = 0
    c = int(coefficient, 16)
    if c < 0 or c >> len(columns):
        raise ValueError("out-of-range control or output mask")
    while c:
        i = (c & -c).bit_length() - 1
        v ^= columns[i]
        c ^= 1 << i
    return v


def product(columns, pair):
    x, y = pair
    return combine(columns, x) & combine(columns, y)


def pack(bits):
    return int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), 'little')


def quadratic_step(columns, target):
    # Solve for target combinations in the span of all pairwise products.
    basis = {}
    found = []

    def insert(x, image):
        while x:
            j = x.bit_length()
            if j not in basis:
                basis[j] = x, image
                return
            b, y = basis[j]
            x ^= b
            image ^= y
        if image:
            found.append(image)

    for i, x in enumerate(columns):
        for y in columns[:i+1]:
            insert(x & y, 0)
    for z in target:
        insert(z, z)
    assert len(found) == rank(found)
    assert rank(columns + found) == len(found)
    return found


def verify(path, pure=None):
    if not __debug__:
        raise ValueError("run without -O")
    proof = json.loads((pure or Path(__file__).with_name('mixed8.json')).read_text())
    assert proof['bank'] == 8 and proof['cb'] == 10
    with np.load(path, allow_pickle=False) as data:
        table = data['angle_words'].astype(np.uint8)
    assert table.shape == (N, 75)
    assert hashlib.sha256(table.tobytes()).hexdigest() == TARGET_SHA

    def bank(k):
        return [pack((table[:, 5*k + j//7] >> (j%7)) & 1) for j in range(35)]

    before, after = bank(7), bank(8)
    tags = [before[i] ^ before[i+1] for i in range(5, 35, 7)]
    assert tags == [after[i] ^ after[i+1] for i in range(5, 35, 7)]
    expected = [a ^ b for i, (a, b) in enumerate(zip(before, after)) if i % 7 != 6]
    prefix = [FULL] + [pack((np.arange(N) >> j) & 1) for j in range(11)] + tags
    for pair in proof['prefix']:
        prefix.append(product(prefix, pair))
    assert len(prefix) == rank(prefix) == 35
    low = [FULL] + prefix[1:5] + prefix[12:23]
    assert rank(low + [sum(1 << i for i in range(x, N, 16)) for x in range(16)]) == 16
    for index, case in enumerate(proof['routes']):
        g = prefix.copy()
        # The first 16 dimensions (including the constant) span low functions.
        # Recover the 20 high directions separately.
        high = [FULL] + g[5:12] + g[23:]
        assert len(high) == rank(high) == 20
        assert len(case['chain']) == 3
        for j, pair in enumerate(case['chain']):
            if j:
                assert any((int(c, 16) >> (len(g)-1)) & 1 for c in pair)
            p = product(g, pair)
            g.append(p)
            high.append(p)
        # On regular low column zero there are 77 available rows.
        regular = sum(1 << i for i in range(0, N, 16))
        assert rank([x & regular for x in high]) == 23
        assert len(case['missing']) == 29
        for hx, hy in case['missing']:
            u, v = int(hx, 16), int(hy, 16)
            assert 0 <= u < 1 << 77 and 0 <= v < 1 << 76
            w = sum((((v if i % 16 == 10 else u) >> (i//16)) & 1) << i for i in range(N))
            g.append(w)
            high.append(w)
        assert len(g) == rank(g) == 67
        assert rank([x & regular for x in high]) == 52
        assert len(case['middle']) == 28 and len(case['tail']) == 122
        for pair in case['middle']:
            g.append(product(g, pair))
        assert len(g) == rank(g) == 95
        values = g + [product(g, pair) for pair in case['tail']]
        assert len(values) == rank(values) == 217
        diffs = [sum((((z >> (16*i)) ^ (z >> (16*i + 10))) & 1) << i
                     for i in range(76)) for z in high[20:23]]
        assert diffs == [0, 0, 0 if pure else 0xf41e080983029ab509a]
        current = prefix[:17]
        dims = [len(current)]
        while len(current) < 217:
            current = quadratic_step(current, values)
            if len(current) == dims[-1]:
                break
            dims.append(len(current))
        if pure:
            assert dims[-1] == 44
        else:
            assert dims == [17, 26, 27, 28, 30, 39, 43, 44, 46, 68, 79, 97, 217]
        print("quadratic closure, relaxed", dims)
        delta = [combine(values, c) for c in case['outputs']]
        assert delta == expected
        zmask = sum(((int(c, 16) >> 216) & 1) << j for j, c in enumerate(case['outputs']))
        assert zmask == 0x2000006
        assert values[-1] & ~sum(1 << i for i in range(10, N, 16)) == 0
        # Bit 6 has the same change as bit 5 by the tag equalities.
        full_delta = [delta[6*(i//7) + min(5, i%7)] for i in range(35)]
        for a, b in [(before, after), (after, before)]:
            assert [x ^ d for x, d in zip(a, full_delta)] == b
        print(f"Bank 8 route {index+1}: 20 -> 23 / 52, 29 unbuilt, 1219 x 30 delta bits and both 35-bit transitions PASS (conditional)")


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('submission', type=Path)
    p.add_argument('--pure', type=Path, help='optional path to chain8.json')
    args = p.parse_args()
    verify(args.submission)
    if args.pure:
        verify(args.submission, args.pure)
