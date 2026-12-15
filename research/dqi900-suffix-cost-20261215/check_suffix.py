"""Boolean calculation for the DQI phase cut. Python 3.10+ with assertions."""
from functools import reduce
from itertools import combinations_with_replacement
from operator import xor


def basis(vectors):
    rows = {}
    for i, value in enumerate(vectors):
        path = 1 << i
        while value:
            k = value.bit_length()
            if k not in rows:
                rows[k] = value, path
                break
            pivot, edge = rows[k]
            value ^= pivot
            path ^= edge
    return rows


def solve(rows, value):
    path = 0
    while value:
        k = value.bit_length()
        if k not in rows:
            return None
        pivot, edge = rows[k]
        value ^= pivot
        path ^= edge
    return path


def linear(values, mask):
    return reduce(xor, (v for i, v in enumerate(values) if mask >> i & 1), 0)


def products(values):
    return [x & y for x, y in combinations_with_replacement(values, 2)]


def pay(values, observation):
    columns = products(values)
    terms = solve(basis(columns), observation)
    assert terms is not None and linear(columns, terms) == observation
    return len(basis(columns))


def closure(values, pending):
    # Compute the least subspace obtained by adding reachable linear
    # combinations of pending functions from pairwise products.
    live = list(values)
    while True:
        pivot = basis(live)
        quads = basis(products(live))
        for mask in range(1, 1 << len(pending)):
            value = linear(pending, mask)
            if solve(pivot, value) is None and solve(quads, value) is not None:
                live.append(value)
                break
        else:
            return len(pivot)


# Each bit gives the value on one assignment of the six local coordinates.
primary = [
    0xffffffffffffffff, 0xffff0000ffff0000, 0xcccccccccccccccc,
    0x5a5a5a5a5a5a5a5a, 0x9966669966999966, 0xaaaaaaaaaaaaaaaa,
    0xff00ff00ff00ff00,
]
work = [
    0x07663c5ea67990b6, 0xd1b3df10af6d2510, 0x5a60bea265f2378c,
    0xe75f5e48c3b25148, 0x4cd2543b7ad16566, 0x0820042c800240c2,
    0x0909099042424224, 0x7888788878887888, 0x7887877888888888,
]
change = [128, 256, 32, 64, 12, 1, 6, 18, 2]
incoming = 0x39882c21c7074826


def main():
    assert len(basis(change)) == len(work)
    assert len(basis(primary + work)) == 16
    initial = pay(primary + work, incoming)
    no_seed = closure(primary, work)
    seed = (primary[1] ^ primary[5]) & (primary[2] ^ primary[3])
    live = primary + [seed] + [linear(work, row) for row in change]
    ranks = []
    for _ in range(10):
        value = live.pop()
        ranks.append(pay(live, value))
    assert live == primary
    print("incoming rank", initial, "no-seed closure", no_seed, "of 16")
    print("ranks at successive erasures", ranks)
    for assignment in range(8):
        a, b, c = (assignment >> j & 1 for j in range(3))
        assert (58*a ^ 9*b ^ 51*c) == (51*(b ^ c) ^ 58*(a ^ b))
    # Only the local, unweighted history histogram is used here.
    print("local mean saving", (96 + 2*3984) / 4096 - 1)


if __name__ == "__main__":
    main()
