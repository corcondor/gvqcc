from reorder import *
import reorder as mod
basis=bs
eliminate=red
U=(8,16,24,32,64,96)
import functools
@functools.lru_cache(maxsize=80)
def oker(x):return orth(x,30)
def intersection(X, Y):
    """Find 90 elements independent in both binary vector matroids."""
    n = len(X)
    I = 0
    A, B = {}, {}
    for i in range(n):
        if eliminate(A, X[i])[0] and eliminate(B, Y[i])[0]:
            eliminate(A, X[i], 1 << i, True)
            eliminate(B, Y[i], 1 << i, True)
            I |= 1 << i
    while I.bit_count() < 90:
        free = ((1 << n) - 1) ^ I
        to_y, to_x = {}, {i: 0 for i in ids(I)}
        src, sink = 0, 0
        for i in ids(free):
            x, u = eliminate(A, X[i])
            y, v = eliminate(B, Y[i])
            if x:
                src |= 1 << i
            if y:
                sink |= 1 << i
            to_y[i] = v
            for j in ids(u):
                to_x[j] |= 1 << i
        # A shortest alternating path exchanges selected and unselected items.
        S = seen = src
        path = {i: 0 for i in ids(src)}
        while S and not (S & sink):
            nxt = 0
            for i in ids(S):
                W = (to_x[i] if I >> i & 1 else to_y[i]) & ~seen
                for j in ids(W):
                    path[j] = path[i] | (1 << i)
                nxt |= W
                seen |= W
            S = nxt
        if not S:
            break
        j = next(ids(S & sink))
        I ^= path[j] | (1 << j)
        A, B = {}, {}
        for i in ids(I):
            x = eliminate(A, X[i], 1 << i, True)[0]
            y = eliminate(B, Y[i], 1 << i, True)[0]
            assert x and y
    return list(ids(I))


def complete(prefix, pt, rng):
    T = basis(tensor(p, t) for u, v, t in prefix for p in (u, v))
    assert len(T) == 180
    for _ in range(15):
        B, extra = T.copy(), []
        pairs = list(itertools.combinations(U, 2))
        rng.shuffle(pairs)
        for u, v in pairs:
            if len(extra) == 4:
                return prefix + extra
            ker = oker(tuple(pt[u]+pt[v]))
            trials = [apply(ker, rng.randrange(1 << len(ker))) for _ in range(12)]
            for t in ker + trials:
                x, y = tensor(u, t), tensor(v, t)
                if all(eliminate(B, w)[0] for w in (x, y, x ^ y)):
                    eliminate(B, x, add=True)
                    eliminate(B, y, add=True)
                    extra.append((u, v, t))
                    break
        if len(extra) == 4:
            return prefix + extra
    return None


