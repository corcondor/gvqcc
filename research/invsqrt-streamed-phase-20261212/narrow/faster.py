"""ANF tensor contraction using live ancestor products and GF(2) row cancellation."""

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


def candidates(anf, n, w):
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
    choices = []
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
        choices.append(
            (
                int(score[flip]),
                order,
                [list(map(int, t)) for t in zip(*(r[flip] for r in rows))],
                flip,
                live[flip].tolist(),
            )
        )
    for _, order, blocks, flip, live in sorted(choices):
        yield order, blocks, flip, live
        reverse_order = order[:3] + order[:2:-1]
        blocks2 = [
            blocks[int(format(j, f"0{n - 3}b")[::-1], 2)] for j in range(len(blocks))
        ]
        active = [any(row) for row in blocks2]
        for i in reversed(range(1, len(active))):
            if active[i]:
                active[i ^ (1 << (i.bit_length() - 1))] = True
        yield reverse_order, blocks2, flip, active


def solve(target, vecs):
    basis = {}
    null = []
    for i, v in enumerate(vecs):
        mask = 1 << i
        while v:
            t = v.bit_length()
            if t not in basis:
                basis[t] = (v, mask)
                break
            w, b = basis[t]
            v ^= w
            mask ^= b
        if not v:
            null.append(mask)
    mask = 0
    while target:
        t = target.bit_length()
        if t not in basis:
            return None
        w, b = basis[t]
        target ^= w
        mask ^= b
    # Reduce correction weight by small nullspace exchanges.
    for _ in range(3):
        original = mask
        for k in null:
            if (mask ^ k).bit_count() < mask.bit_count():
                mask ^= k
        if mask == original:
            for i, b in enumerate(null):
                for c in null[:i]:
                    if (mask ^ b ^ c).bit_count() < mask.bit_count():
                        mask ^= b ^ c
            if mask == original:
                break
    return mask


def split(rows):
    out = {}
    for j, mask in enumerate(rows):
        if mask:
            out[mask] = out.get(mask, 0) | (1 << j)
    if len(out) == 3:
        a, b, c = sorted(out, key=int.bit_count)
        if a ^ b == c:
            m = out.pop(c)
            out[a] |= m
            out[b] |= m
    return list(out.items())


def contract(rows, previous, w):
    base = split(rows)
    if not previous or not base:
        return base, 0

    def relation(k):
        u = 0
        for i, row in enumerate(rows):
            if k >> i & 1:
                u ^= row
        return u

    def attempt(keys):
        target = sum(relation(k) << (8 * i) for i, k in enumerate(keys))
        vecs = [
            sum(x << (8 * i) for i, k in enumerate(keys) if (y & k).bit_count() & 1)
            for x, y in previous
        ]
        sol = solve(target, vecs)
        if sol is not None:
            fixed = rows[:]
            for i, (x, y) in enumerate(previous):
                if sol >> i & 1:
                    for j in range(w):
                        if y >> j & 1:
                            fixed[j] ^= x
            return split(fixed), sol

    v = attempt([1 << i for i in range(w)])
    if v:
        return v
    if len(base) == 1:
        return base, 0
    best = None
    for target in range(1, 1 << w):
        if w == 2:
            keys = [target]
        else:
            keys = [i for i in range(1, 8) if not (i & target).bit_count() % 2][:2]
        v = attempt(keys)
        if v and (not best or v[1].bit_count() < best[1].bit_count()):
            best = v
    if best:
        return best
    if len(base) == 3:
        for target in range(1, 8):
            v = attempt([target])
            if v and (not best or v[1].bit_count() < best[1].bit_count()):
                best = v
    return best if best else (base, 0)


def load(g, addr, outputs, table, *, measure=True, paid_weight=5):
    """XOR table[addr] into arbitrary outputs using available q26..q35 spare slots."""
    assert len(addr) in (7, 8) and 1 <= len(outputs) <= 10 - len(addr)
    assert tuple(outputs) == tuple(range(36 - len(outputs), 36))
    n = len(addr)
    w = len(outputs)
    a = list(table)
    for i in range(n):
        for j in range(1 << n):
            if j & (1 << i):
                a[j] ^= a[j ^ (1 << i)]

    class Tape:
        def __init__(self):
            self.ops = []
            self.paid = 0

        def x(self, *t):
            self.ops.append(("x", t))

        def cx(self, *t):
            self.ops.append(("cx", t))

        def ccx(self, *t):
            self.ops.append(("ccx", t))
            self.paid += 1

        def erase(self, *t):
            self.ops.append(("erase", t))

    best = None
    for candidate in candidates(a, n, w):
        t = Tape()
        emit(t, addr, outputs, *candidate, measure)
        key = (
            t.paid * paid_weight + len(t.ops) + sum(k == "erase" for k, x in t.ops),
            t.paid,
        )
        if best is None or key < best[0]:
            best = (key, t.ops)
    for op, args in best[1]:
        getattr(g, op)(*args)


def emit(g, addr, outputs, order, blocks, flip, live, measure):
    n, w = len(addr), len(outputs)
    release = g.erase if measure else g.ccx
    for i, x in enumerate(addr):
        if flip >> i & 1:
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
    blocks = [row[:] for row in blocks]

    def wasted(t):
        return 2 * t.bit_count() + sum(
            (row & 1) ^ (((row >> 1) & t).bit_count() & 1)
            for group in blocks[1:]
            for row in group
        )

    offset = min(range(128), key=wasted)
    for i in range(7):
        if offset >> i & 1:
            g.x(low[i + 1])
    for z in range(1, len(blocks)):
        for i, a in enumerate(blocks[z]):
            blocks[z][i] ^= ((a >> 1) & offset).bit_count() & 1
    terms = []
    plan = []
    single = {1 << i: ar[3 + i] for i in range(n - 3)}
    prior = {k: [] for k in range(len(blocks))}

    def process(h, head, live_now):
        for row, dst in zip(blocks[h], outputs):
            if row & 1:
                plan.append(("cx", head, dst))
        ids = prior[h]
        groups, mask = contract(
            [v & ~1 for v in blocks[h]], [(terms[i][0], terms[i][1]) for i in ids], w
        )
        for j, index in enumerate(ids):
            if mask >> j & 1:
                terms[index][3].append(head)
        for x, y in groups:
            for k in live_now:
                if k != h:
                    prior[k].append(len(terms))
            plan.append(("use", len(terms)))
            terms.append((x, y, head, []))

    # Execute the monomial tree in postorder. Hoist generation into vacant
    # slots so that future high terms can enter earlier rank-one products.
    queue = []

    def tree(h, nxt):
        for i in range(nxt, n):
            m = h | (1 << (i - 3))
            if not live[m]:
                continue
            queue.append(("create", h, i, m))
            tree(m, i + 1)
            queue.append(("close", h, i, m))

    for h in single:
        tree(h, h.bit_length() + 3)
    active = single.copy()
    free = list(range(26 + n - 1, 29, -1))
    creation = [event[1:] for event in queue if event[0] == "create"]

    def fill():
        while free and creation and creation[0][0] in active:
            h, i, m = creation.pop(0)
            active[m] = free.pop()
            plan.append(("ccx", active[h], ar[i], active[m]))

    fill()
    for op, h, i, m in queue:
        if op == "create":
            continue
        t = active.pop(m)
        process(m, t, active)
        plan.append(("erase", active[h], ar[i], t))
        free.append(t)
        fill()
    for h in list(single):
        head = single.pop(h)
        process(h, head, single)
    # Cancel affine low terms by complementing selected high controls.
    pending = blocks[0][:]
    ones = set()
    while True:
        best = 0
        for idx, (x, y, _, _) in enumerate(terms):
            x ^= ((x >> 1) & offset).bit_count() & 1
            save = sum(
                a.bit_count() - (a ^ x).bit_count()
                for j, a in enumerate(pending)
                if y >> j & 1
            ) + (2 if idx in ones else -2)
            if save > best:
                best, chosen = save, idx
        if best <= 0:
            break
        ones.symmetric_difference_update([chosen])
        x, y = terms[chosen][:2]
        x ^= ((x >> 1) & offset).bit_count() & 1
        for j in range(w):
            if y >> j & 1:
                pending[j] ^= x
    # Find a cheapest sequence of parity pivots. At a pivot change
    # the old carrier is restored before writing the next one.
    states = {0: (0, 0, ())}
    for mask, _, _, _ in terms:
        rest = {}
        for i in range(1, 8):
            if mask >> i & 1:
                new = mask ^ (1 << i)
                cost, path = min(
                    (
                        c
                        + (
                            (r ^ new).bit_count()
                            if j == i
                            else r.bit_count() + new.bit_count()
                        ),
                        p,
                    )
                    for j, (c, r, p) in states.items()
                )
                rest[i] = (cost, new, path + (i,))
        states = rest
    pivots = min((c + r.bit_count(), p) for c, r, p in states.values())[1]
    pivot = residual = 0

    def toggle(mask):
        while mask:
            b = mask & -mask
            g.cx(low[b.bit_length() - 1], low[pivot])
            mask ^= b

    prev = set()
    for at, (op, *args) in enumerate(plan):
        if op == "erase":
            release(*args)
        elif op != "use":
            getattr(g, op)(*args)
        else:
            mask, output, head, extra = terms[args[0]]
            if pivot != pivots[args[0]]:
                toggle(residual)
                residual = 0
                pivot = pivots[args[0]]
            new = mask ^ (1 << pivot)
            toggle(residual ^ new)
            residual = new
            dest = [t for i, t in enumerate(outputs) if output >> i & 1]
            curr = set(extra)
            for q in sorted(curr ^ prev):
                g.cx(q, head)
            for q in dest[1:]:
                g.cx(dest[0], q)
            if args[0] in ones:
                g.x(head)
            g.ccx(low[pivot], head, dest[0])
            if args[0] in ones:
                g.x(head)
            for q in dest[1:]:
                g.cx(dest[0], q)
            if (
                at + 1 < len(plan)
                and plan[at + 1][0] == "use"
                and terms[plan[at + 1][1]][2] == head
            ):
                prev = curr
            else:
                for q in extra:
                    g.cx(q, head)
                prev = set()
    toggle(residual)
    for i in range(7):
        if offset >> i & 1:
            g.x(low[i + 1])
    for mask, dst in zip(pending, outputs):
        for i in range(8):
            if mask >> i & 1:
                g.cx(low[i], dst) if i else g.x(dst)
    for t in reversed(basis):
        release(*t)
    for i, x in enumerate(addr):
        if flip >> i & 1:
            g.x(x)
