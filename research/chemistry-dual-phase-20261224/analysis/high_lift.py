"""PR #702: high-space changes on the last three addresses.

Use inner.py, rebuild.py, and ordinary_bound.py from the same release.
All calculations are over GF(2); the 30 output flags fit in uint32.
"""
import json
import numpy as np
from inner import add, apply, bs, ids, null, orth, rank, red, word
from ordinary_bound import cases, column, trace, transpose


BANKS = (2, 3, 4, 6, 8, 9, 10, 12, 13, 14)
ROWMASK = (1 << 76) - 1


def quadratic_values(basis, f):
    """Evaluate a degree-at-most-two vector on a full Boolean cube."""
    n = len(basis)
    y = np.zeros(1 << n, dtype=np.uint32)
    y[0] = v = f(0)
    linear = [f(x) ^ v for x in basis]
    for i, x in enumerate(basis):
        h = y[1 << i:2 << i]
        h[:] = y[:1 << i]
        h ^= linear[i]
        for j, z in enumerate(basis[:i]):
            c = f(x ^ z) ^ v ^ linear[i] ^ linear[j]
            if c:
                h.reshape(-1, 2 << j)[:, 1 << j:] ^= c
    assert all(f(apply(basis, j)) == int(y[j]) for j in (0, 3, 0x5a1, len(y)-1))
    return y


def audit_lift(k):
    normal, W, S, special, head, gates, exclusive = trace(k, wires=True)
    assert normal[:3] == [0, 1, 2]
    D = [a ^ b for i, (a, b) in enumerate(zip(word(k), word(k-1))) if i % 7 < 6]
    values = [column(v, 0) for v in D]
    H = [column(v, 0) for v in head]
    reference, = orth(H, 77)
    assert reference >> 76 == 1
    # Every lift annihilates initial high inputs and the derivative tables
    # on low columns 1, 2. The constant function is among those inputs.
    constraints = H[:17] + [column(v, x) ^ column(v, 0) for x in (1, 2) for v in D]
    assert all((reference & v).bit_count() % 2 == 0 for v in constraints)
    basis = orth([v & ROWMASK for v in constraints], 76)
    controls = [(column(f, 0) & ROWMASK, column(g, 0) & ROWMASK, s) for f, g, s in gates if s != special]
    def residual(change):
        L = reference ^ change
        y = sum(((v & L).bit_count() & 1) << i for i, v in enumerate(values))
        for f, g, s in controls:
            prod = (f & L).bit_count() & (g & L).bit_count()
            y ^= ((prod ^ (f & g & L).bit_count()) & 1) * s
        return y
    assert residual(0) == special
    rows = quadratic_values(basis, residual)
    assert not np.any(rows == 0)
    # Restrict to the overall output span. Projection is exact.
    def project(v, G):
        for i in sorted(G, reverse=True):
            v ^= ((v >> i) & 1) * G[i][0]
        return v
    admissible = np.flatnonzero(project(rows.copy(), bs(S)) == 0)
    y = rows[admissible]
    rank_one = bs([s for i, s in enumerate(S) if bool(W[2*i]) ^ bool(W[2*i+1])])
    assert not np.any(project(y.copy(), rank_one) == 0)
    # The broader necessary test uses the affected-output sets in
    # ordinary_bound.py. Membership alone gives no decomposition.
    _, _, _, _, affected, extra = cases(W, S)
    G = bs(affected)
    u = project(y.copy(), G)
    passed = set([0])
    for change in extra:
        z = [v for v, _ in bs(project(t, G) for t in change).values()]
        passed.update(apply(z, j) for j in range(1 << len(z)))
    ii = np.flatnonzero(np.isin(u, list(passed)))
    hits = [int(admissible[i]) for i in ii]
    lifts = [reference ^ apply(basis, i) for i in hits]
    assert all(residual(L ^ reference) == int(rows[j]) for j, L in zip(hits, lifts))
    audit = exceptional(normal, head, D, gates, exclusive, special,
                        affected, extra, [int(rows[j]) for j in hits])
    return dict(bank=k, lift_dimension=len(basis), lifts=len(rows), in_output_space=len(y),
                fixed_split=0, fixed_split_rank1_relaxed=0, affected_only=int(np.sum(u == 0)),
                all_affected_cases=len(lifts), exceptional=audit)


def exceptional(normal, head, D, gates, exclusive, special, affected, extra, gaps):
    """Test one exceptional column after relaxing the selected output directions."""
    A = bs(head + [f & g for f, g, s in gates] + exclusive)
    Z = transpose([red(A, v)[1] >> (len(head) + len(gates)) for v in D],
                  len(exclusive))
    ordinary = sum(1 << i for i in range(1216) if i % 16 in normal)
    core = [v & ordinary for v in head]
    kernel = [apply(head, s) for s in null(core)]
    product, = [f & g for f, g, s in gates if s == special]
    r, m = red(bs(core), product & ordinary)
    assert not r
    delta = product ^ apply(head, m)
    assert not delta & ordinary
    X = [x for x in range(16) if x not in normal]
    x = min(X, key=lambda x: rank(column(v, x) for v in kernel))
    d = [v for v, _ in bs(column(v, x) for v in kernel).values()]
    assert not red(bs(d), (1 << 76) - 1)[0]
    low = [a & b for a in d for b in d]
    mixed = [(column(v, x) & h, s) for f, g, s in gates if s != special
             for v in (f, g) for h in d]

    def pack(s):
        # Each output bit indexes its own disjoint block of 76 rows.
        return sum(1 << (76*j) for j in ids(s))

    def quotient(G, s):
        for j in sorted(G, reverse=True):
            if s >> j & 1:
                s ^= G[j][0]
        return s

    def feasible(directions):
        V = bs(list(directions) + Z)
        L = bs([v << (76*j) for v in low for j in range(30)])
        for v, s in mixed:
            add(L, v * pack(quotient(V, s)))
        rhs = column(delta, x) * pack(quotient(V, special))
        return not red(L, rhs)[0]

    tested = 0
    seen = set()
    for change in [set()] + extra:
        G = bs(affected | change)
        key = tuple(quotient(G, 1 << i) for i in range(30))
        if key in seen:
            continue
        seen.add(key)
        if not any(not red(G, z)[0] for z in gaps):
            continue
        tested += 1
        assert not feasible(affected | change)
    assert bool(tested) == bool(gaps)
    return dict(column=x, kernel_rank=len(d), exclusive=[hex(s) for s in Z],
                direction_spaces_tested=tested, surviving=0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    results = [audit_lift(k) for k in BANKS]
    print(json.dumps(results, indent=2))
