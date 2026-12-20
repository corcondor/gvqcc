"""Independent check of the local parity-transfer metric and its extension to three accumulators."""
from collections import deque
from itertools import product


def dist_from(start, neighbors):
    dist = {start: 0}
    queue = deque([start])
    while queue:
        state = queue.popleft()
        for nxt in neighbors(state):
            if nxt not in dist:
                dist[nxt] = dist[state] + 1
                queue.append(nxt)
    return dist


def local(a, b):
    def cx(v, t):
        u, w = v
        return (u ^ w, w) if t == 0 else (u, w ^ u)
    # CNOT words of lengths 0,1,2,3 cover GL(2,2).
    x, y = b
    best = (a[0] ^ x).bit_count() + (a[1] ^ y).bit_count()
    for steps in (1, 2, 3):
        for start in (0, 1):
            cur = a
            for i in range(steps):
                cur = cx(cur, start ^ (i % 2))
            best = min(best, steps + ((cur[0] ^ x) | (cur[1] ^ y)).bit_count())
    return min(best, 2 + ((a[0] ^ x) | (a[1] ^ y)).bit_count())


def general(k, n):
    # Grow the suffix in reverse physical time. Its columns tell us which
    # residual vectors can be supplied by one parity toggle at the current cut.
    base = tuple(1 << j for j in range(k))
    updates = [(i, j) for i in range(k) for j in range(k) if i != j]

    def paths(q):
        g, allowed = q
        for i, j in updates:
            new = g[i] ^ g[j]
            yield g[:i] + (new,) + g[i+1:], allowed | {new}

    table = dist_from((base, frozenset(base)), paths)
    distance = {s: dist_from(0, lambda z: (z ^ m for m in s)) for _, s in table}
    states = list(product(range(1 << n), repeat=k))

    def physical(a):
        for i, j in updates:
            yield a[:i] + (a[i] ^ a[j],) + a[i+1:]
        for i in range(k):
            for j in range(n):
                yield a[:i] + (a[i] ^ (1 << j),) + a[i+1:]

    def columns(a):
        return tuple(sum(((z >> h) & 1) << i for i, z in enumerate(a)) for h in range(n))

    columns_by_state = {a: columns(a) for a in states}
    m = (1 << k) - 1
    prices = {}
    # Precompute the cheapest coefficient-change walk for each matrix and
    # each multiset of required residual columns.
    for (g, allowed), steps in table.items():
        row = prices.setdefault(g, {})
        dp = distance[allowed]
        for t in product(range(m + 1), repeat=n):
            cost = steps + sum(dp[z] for z in t)
            row[t] = min(row.get(t, 1000), cost)
    for a in states:
        actual = dist_from(a, physical)
        best = {}
        for g, row in prices.items():
            def image(v):
                z = 0
                for i in range(k):
                    if v >> i & 1:
                        z ^= g[i]
                return z
            c = tuple(image(v) for v in columns_by_state[a])
            for b, bcol in columns_by_state.items():
                t = tuple(x ^ y for x, y in zip(c, bcol))
                best[b] = min(best.get(b, 1000), row[t])
        if actual != best:
            raise ValueError((a, 'general metric mismatch'))
        if k == 2 and not all(local(a, b) == d for b, d in actual.items()):
            raise ValueError((a, 'two-row formula mismatch'))
    print('PASS', k, 'accumulators,', n, 'input columns,', len(table),
          'walk states,', len(states)**2, 'ordered transitions')


if __name__ == '__main__':
    general(2, 4)
    general(3, 2)
