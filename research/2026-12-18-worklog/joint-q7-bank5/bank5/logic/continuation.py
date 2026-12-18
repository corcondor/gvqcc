"""Verify an adjusted tail and test a necessary quadratic-closure condition.

Run in the search working directory. This is not a physical KMB verifier.
"""

from search import *
from itertools import combinations


def unique(rows):
    B = {}
    return [x for x in rows if add(B, x)[0]]


def intersection(left, right):
    return unique([apply(right, h >> len(left)) for h in null(left + right)])


def quad(rows):
    return rows + [a & b for a, b in combinations(rows[1:], 2)]


def closure(rows, base):
    # Restrict quadratic combinations of the two possible output words to
    # the common address function space. HMR is then tested backwards.
    paired = lambda x: x | (x << N)
    A = [paired(x) for x in base]
    for t, (a, b) in enumerate(zip(getwords(4), getwords(5))):
        if t % 7 != 6:
            A.append(a | (b << N))
    target = list(map(paired, rows))
    span = bs(A)
    assert len(span) == 47
    size = len(base)
    trace = [size]
    while size < len(rows):
        Q = quad(A)
        # A basis of Q is sufficient to compute the intersection.
        sub = intersection(target, unique(Q))
        extra = [x for x in sub if add(span, x)[0]]
        if not extra:
            break
        A += extra
        size += len(extra)
        trace.append(size)
    return trace


def test(n=7):
    orig = json.loads(Path("output0.json").read_text())
    fit = json.loads(Path("fit.json").read_text())
    plan = json.loads(
        Path(__file__)
        .with_name(f"p{n}.json" if n > 7 else "seed_witness.json")
        .read_text()
    )
    tr, T0, w, W, Y, U, free, base = data(5)
    A = orig["A"][:]
    if n > 7:
        A, L = plan["A"], plan["L"]
    else:
        old = A[145]
        A[145] = plan["a145"]
        assert not any(
            dot(t, old ^ A[145]) or dot(t, A[144] & (old ^ A[145])) for t in U
        )
        L = fit["L"]
    Z = plan["Z"]
    order = plan["order"]
    power = mat(L, 144)

    def evaluate(v):
        h = v & ((1 << 160) - 1)
        z = apply(Z, apply(power, h & ((1 << 144) - 1)))
        return (
            high(h)
            ^ maskk((v >> 160) << 1)
            ^ XX(((z >> (16 * t)) & 65535) << (80 + 128 * t) for t in range(9))
        )

    J = [t << 160 for x, y, s in w for t in (y, x)]
    T = [evaluate(v ^ u) for v, u in zip(A, J)]
    D = [F] + addr + [getwords(4)[7 * i + 5] ^ getwords(4)[7 * i + 6] for i in range(5)]

    def carry(seq):
        return [v for j in seq for v in T[2 * j : 2 * j + 2]]

    initial = D + [row[-1] for row in tr[:81]]
    assert rank(initial + T[2:58]) == len(initial) == 98
    allrows = unique(initial + T[2:])
    assert len(allrows) == 151
    out = delta(5)
    for j in range(1, 95):
        for h in ids(W[j]):
            out[h] ^= T[2 * j] & T[2 * j + 1]
    assert rank(allrows + out) == 151
    for a, b in [(4, 5), (5, 4)]:
        q = getwords(a)
        for h, v in enumerate(out):
            q[7 * (h // 6) + h % 6] ^= v
        for j in range(1, 95):
            for h in ids(W[j]):
                q[7 * (h // 6) + h % 6] ^= T[2 * j] & T[2 * j + 1]
        for j in range(5):
            q[7 * j + 6] ^= getwords(a)[7 * j + 5] ^ q[7 * j + 5]
        assert q == getwords(b)
    print("Adjusted high functions, full output expression matches both directions.")
    live = initial[:]
    prior = initial[:]
    remaining = list(range(29, 95))
    removed = 0
    for i, j in enumerate(order):
        future = D + carry(remaining)
        need = intersection(live, future)
        assert len(need) == len(intersection(prior, future))
        keep = unique(need + [maskk(32)] + live)[:97]
        assert rank(keep + live) == len(live)
        phi = bs(quad([F] + [v for v in keep if v != F]))
        assert all(not red(phi, t)[0] for t in live)
        removed += len(live) - len(keep)
        live = keep
        for tag, r, s in plan["plans"][2 * i : 2 * i + 2]:
            x, y = evaluate(r), evaluate(s)
            assert tag == j and rank(live + [x, y]) == len(live)
            live.append(x & y)
            prior.append(x & y)
        assert len(live) == rank(live + carry([j])) == 99
        remaining.remove(j)
        print("Term", j, "live rank", len(live), "discarded dimensions", removed)
    assert (len(remaining), rank(live + carry(remaining))) == (66 - n, 152 - 2 * n)
    assert rank(live + D) == len(live)
    context = unique(live + carry(remaining))
    assert not red(bs(context), tr[4][-1])[0]
    trace = closure(context, D)
    print("Backward quadratic closure with final outputs", trace)
    print(
        "At this boundary",
        rank(context) - len(live),
        "additional directions and",
        len(remaining),
        "tails remain.",
    )
    print("The test does not schedule or synthesize those operations.")


if __name__ == "__main__":
    import argparse

    args = argparse.ArgumentParser(description=__doc__)
    group = args.add_mutually_exclusive_group()
    group.add_argument("--ten", dest="count", action="store_const", const=10)
    group.add_argument("--eleven", dest="count", action="store_const", const=11)
    group.add_argument("--twelve", dest="count", action="store_const", const=12)
    test(args.parse_args().count or 7)
