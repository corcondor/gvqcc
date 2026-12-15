"""Test whether two exceptional directions suffice in the fixed linear model.
All words below are truth tables on the six input bits, over F2.
"""
from check_suffix import primary, work, basis, linear, products, solve


def remainder(rows, v):
    for i in sorted(rows, reverse=True):
        if (v >> (i-1)) & 1:
            v ^= rows[i][0]
    return v


def extend(live, pending):
    # Add any combinations of pending in Q(live) that are independent of live.
    live = list(live)
    while True:
        n = len(live)
        rows = basis(products(live))
        extra = []
        for value in pending:
            v = remainder(rows, value)
            rem = basis([t for t, _ in extra])
            mask = solve(rem, v)
            if mask is None:
                extra.append((v, value))
                continue
            t = value ^ linear([t for _, t in extra], mask)
            if solve(basis(live), t) is None:
                live.append(t)
        if n == len(live):
            return n


def planes(n):
    for a in range(1, 1 << n):
        for b in range(a+1, 1 << n):
            if b < a ^ b:
                yield a, b, a ^ b


def main():
    live = primary + work[7:]
    pending = work[:7]
    assert extend(primary, work) == len(live) == 9
    assert all(solve(basis(products(primary)), v) is not None for v in work[7:])
    u = [linear(pending, i) for i in range(128)]
    for v in u[1:]:
        assert extend(live+[v], pending) == 10
    eligible = []
    trials = 0
    for a, b, c in planes(7):
        trials += 1
        if extend(live+[u[a], u[b]], pending) == 16:
            eligible.append((a, b, c))
    assert trials == 2667 and len(eligible) == 196

    # Any triple of linear forms has its first two factors in an enumerated
    # 2-plane, up to quadratic corrections and choices of the third factor.
    forms = [linear(live[1:], i) for i in range(256)]
    seeds = [forms[a] & forms[b] for a, b, c in planes(8)]
    assert len(seeds) == 10795
    q = products(live)
    quotient = basis(pending+q)
    assert len(quotient) == len(basis(q))+7
    last = set()
    for seed in seeds:
        independent = []
        contributions = {0}
        for x in live:
            t = x & seed
            v = remainder(quotient, t)
            coefficients = solve(basis([r for r, _ in independent]), v)
            if coefficients is None:
                independent.append((v, t))
                continue
            hit = t ^ linear([v for _, v in independent], coefficients)
            m = solve(quotient, hit) & 127
            contributions |= {a ^ m for a in contributions}
        last |= contributions
    assert last == {0, 32, 64, 96}
    pairs = [(a, min(i for i in triple if i != a))
             for triple in eligible for a in triple if a in last]
    assert sorted(pairs) == [(96, i) for i in (18, 40, 60, 63)]

    # Modulo terms of degree <=2 the triple is alternating. Change its
    # basis so only the last factor can involve the retained direction 96.
    visible = live + [u[96]]
    sub = basis(products(visible))
    wanted = [remainder(sub, u[i]) for _, i in pairs]
    for seed in seeds:
        space = basis([remainder(sub, x & seed) for x in visible])
        assert all(solve(space, t) is None for t in wanted)
    print(trials, "planes,", len(eligible), "eligible,", len(seeds), "products, no pair")


if __name__ == "__main__":
    main()
