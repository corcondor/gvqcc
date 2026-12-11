"""ANF address partitioning and persistent parity pivot for short QROM slices."""

from functools import lru_cache
from itertools import combinations


@lru_cache(None)
def splits(n):
    all_idx = range(n)
    plans = []
    for low in combinations(all_idx, 3):
        order = low + tuple(i for i in all_idx if i not in low)
        masks = [0]
        for z in order:
            masks += [x | (1 << z) for x in masks]
        plans.append((order, masks))
    return plans


def score(anf, n, w):
    # Optimize a translated ANF address frame over all three-variable
    # partitions and all affine bit flips, grouping dependent outputs.
    import numpy as np

    q = 1 << n
    data = np.array(anf, dtype=np.uint8)[None, :]
    for j in range(n):
        b = (np.arange(q) & (1 << j)) == 0
        other = data.copy()
        other[:, b] ^= data[:, ~b]
        data = np.vstack((data, other))
    weights = 1 << np.arange(8)
    pop = np.array([i.bit_count() for i in range(256)])
    best = None
    for order, masks in splits(n):
        tiles = data[:, masks].reshape(q, q // 8, 8)
        rows = [((tiles >> i) & 1) @ weights for i in range(w)]
        u, v, z = [r[:, 1:] >> 1 for r in rows] + [0] * (3 - w)
        rank = (
            (u != 0).astype(np.uint8)
            + ((v != 0) & (v != u))
            + ((z != 0) & (z != u) & (z != v) & (z != (u ^ v)))
        )
        live = np.logical_or.reduce(rows)
        # A prefix is needed only if it contributes or has a used descendant.
        for j in range(n - 4, 0, -1):
            live[:, 1 : 1 << j] |= live[:, (1 << j) + 1 : 2 << j]
        paid = rank.sum(axis=1) + live[
            :, [i for i in range(q // 8) if i.bit_count() >= 2]
        ].sum(axis=1)
        score = (
            paid.astype(np.int64) * 10000
            + sum(pop[r].sum(axis=1) for r in rows)
            + 2 * pop[:q]
        )
        flip = int(score.argmin())
        if best is None or score[flip] < best[0]:
            best = (
                int(score[flip]),
                order,
                [list(map(int, t)) for t in zip(*(r[flip] for r in rows))],
                flip,
                live[flip].tolist(),
            )
    return best[1:]


def load(g, addr, outputs, table, *, measure=True):
    """XOR table[addr] into arbitrary outputs. Use only 26..(25+n) for scratch."""
    n = len(addr)
    assert n in (7, 8) and n + len(outputs) <= 10
    release = g.erase if measure else g.ccx
    a = list(table)
    for i in range(n):
        for j in range(1 << n):
            if j & (1 << i):
                a[j] ^= a[j ^ (1 << i)]
    order, blocks, flip, live = score(a, n, len(outputs))
    for i, x in enumerate(addr):
        if (flip >> i) & 1:
            g.x(x)
    ar = [addr[i] for i in order]
    low = [None, ar[0], ar[1], 26, ar[2], 27, 28, 29]
    basis = [
        (ar[0], ar[1], 26),
        (ar[0], ar[2], 27),
        (ar[1], ar[2], 28),
        (26, ar[2], 29),
    ]
    for t in basis:
        g.ccx(*t)
    for mask, dst in zip(blocks[0], outputs):
        for i in range(8):
            if mask & (1 << i):
                g.cx(low[i], dst) if i else g.x(dst)

    # Maintain one low-bank wire as a parity of the base products.
    # It is never used by the high-bank recursion or any erasure.
    pivot = residual = 0

    def toggle(mask):
        while mask:
            b = mask & -mask
            g.cx(low[b.bit_length() - 1], low[pivot])
            mask ^= b

    def visit(head, nxt, h, fresh):
        nonlocal pivot, residual
        groups = {}
        if h:
            for row, dst in zip(blocks[h], outputs):
                if row & 1:
                    g.cx(head, dst)
                if row & ~1:
                    groups.setdefault(row & ~1, []).append(dst)
        if len(groups) == 3:
            s1, s2, s3 = sorted(groups, key=int.bit_count)
            if s1 ^ s2 == s3:
                target = groups.pop(s3)
                groups[s1] += target
                groups[s2] += target
        while groups:
            # Keep the pivot in use when possible, reducing CX count.
            def dist(mask, pivot=pivot, residual=residual):
                if pivot and mask & (1 << pivot):
                    return (mask ^ residual ^ (1 << pivot)).bit_count()
                return residual.bit_count() + mask.bit_count() - 1

            mask = min(groups, key=dist)
            if not (mask & (1 << pivot)):
                toggle(residual)
                residual = 0
                pivot = mask.bit_length() - 1
            new = mask ^ (1 << pivot)
            toggle(residual ^ new)
            residual = new
            dest = groups.pop(mask)
            for q in dest[1:]:
                g.cx(dest[0], q)
            g.ccx(low[pivot], head, dest[0])
            for q in dest[1:]:
                g.cx(dest[0], q)
        for i in range(nxt, n):
            m = h | (1 << (i - 3))
            if not live[m]:
                continue
            if head is None:
                visit(ar[i], i + 1, m, fresh)
            else:
                g.ccx(head, ar[i], fresh)
                visit(fresh, i + 1, m, fresh + 1)
                release(head, ar[i], fresh)

    visit(None, 3, 0, 30)
    toggle(residual)
    for t in reversed(basis):
        release(*t)
    for i, x in enumerate(addr):
        if (flip >> i) & 1:
            g.x(x)
