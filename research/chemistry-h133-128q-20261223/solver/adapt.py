"""Choose a common interpolation and up to two additional products.

The first n rows contain the full and four-point fibers. Each remaining
row has a list of admissible interpolation masks over the complete fibers.
A product is usable precisely when its restriction belongs to T and its
other values can be interpolated with the same masks as the other products.
"""
import random
from inner import *


def _products(U, T, n, a):
    """Select independent products in T with left control a."""
    limit = (1 << n) - 1
    left = apply(U, a)
    quotient = {}
    for t in T:
        add(quotient, t & limit, 0)
    independent = bs([u & limit for u in U])
    products = []
    for i, ui in enumerate(U):
        residue, b = add(quotient, (left & ui) & limit, 1 << i)
        if residue:
            continue
        z = left & apply(U, b)
        if add(independent, z & limit)[0]:
            products.append((b, z))
    # Each Python integer in the next step stores up to 131072 bits.
    return products[:17]


def _planes(d):
    size = 1 << d
    all_bits = (1 << size) - 1
    masks = []
    for i in range(d):
        step = 1 << (1 << i)
        masks.append((all_bits // (step + 1)) * step)
    return all_bits, masks


def _choices(K, n, options, cache):
    """Bit-slice all combinations of the right controls in a small kernel."""
    d = len(K)
    if not d:
        return
    if d not in cache:
        cache[d] = _planes(d)
    full, masks = cache[d]
    live = full ^ 1  # exclude the zero product
    limit = (1 << n) - 1
    test = []
    for row, values in options:
        accepted = 0
        for bit, x in values:
            check = 0
            for i, (_, z) in enumerate(K):
                check |= ((((z & limit & x).bit_count() ^ (z >> row)) & 1) << i)
            accepted |= full ^ apply(masks, check)
            test.append((bit, check))
        live &= accepted
        if not live:
            return
    for subset in ids(live):
        ok = sum(bit for bit, check in test if not ((check & subset).bit_count() & 1))
        yield subset, ok


def augment(U, gg, T, n, xold, solutions, max_steps=300, seed=314):
    """Return (extended basis, gate list on n rows, updated masks).

    The budget bounds random left controls, so failure to add two products
    is not a proof of infeasibility. Neither U nor gg nor xold is mutated.
    """
    if rank([u & ((1 << n) - 1) for u in U]) != len(U):
        raise ValueError("U must be independent on the prefix")
    rows = sorted(solutions, key=lambda r: (len(solutions[r]), r))
    # Give each row a section of one large integer with an empty sentinel
    # at the top. A common assignment exists if each section of the bitwise
    # intersection is nonempty. Subtracting low clears a sentinel exactly
    # when there were no shared options for its row.
    options = []
    low = high = pos = 0
    for row in rows:
        if row < n or not solutions[row]:
            raise ValueError("expected nonempty choices on suffix rows")
        values = [(1 << (pos + j), x) for j, x in enumerate(solutions[row])]
        options.append((row, values))
        low |= 1 << pos
        pos += len(values)
        high |= 1 << pos
        pos += 1
    cache = {}
    active = []
    lookup={}
    best = []
    rng = random.Random(seed)
    limit = (1 << n) - 1
    parent = bs([v & limit for v in U])
    pivots = sorted(parent, reverse=True)
    for turn in range(max_steps):
        if turn%5000==0:print(turn,len(active),flush=True)
        a = rng.randrange(1 << len(U))
        K = _products(U, T, n, a)
        for subset, ok in _choices(K, n, options, cache):
            b = XX(K[i][0] for i in ids(subset))
            z = XX(K[i][1] for i in ids(subset))
            residue = z & limit
            for j in pivots:
                if residue >> j & 1:
                    residue ^= parent[j][0]
            if not residue:
                continue
            item = (a, b, z)
            candidates=(1<<len(active))-1
            for row,values in options:
                if not candidates: break
                if len(values)<=1:continue
                entries=0
                for bit,_ in values:
                    if ok&bit:entries|=lookup.get(bit,0)
                candidates&=entries
            for slot in ids(candidates):
                previous,prev_residue,prev_item=active[slot]
                if residue!=prev_residue:
                    shared=previous&ok
                    assert (((high | shared) - low) & high) == high
                    best,winner=[prev_item,item],shared
                    break
            ind=1<<len(active)
            w=ok
            while w:
                bit=w&-w;lookup[bit]=lookup.get(bit,0)|ind
                w^=bit
            if len(best) == 2:
                break
            if not best:
                best, winner = [item], ok
            active.append((ok, residue, item))
        if len(best) == 2:
            break
    if not best:
        return U, gg, xold
    xp = dict(xold)
    for row, values in options:
        xp[row] = next(x for bit, x in values if winner & bit)
    for a, b, z in best:
        assert (apply(U, a) & apply(U, b)) == z
        for r, x in xp.items():
            assert not (((z & x).bit_count() ^ (z >> r)) & 1), (r, a, b)
    out = list(U) + [z for _, _, z in best]
    assert rank([u & limit for u in out]) == len(out)
    return out, list(gg) + [(a, b, z & limit) for a, b, z in best], xp
