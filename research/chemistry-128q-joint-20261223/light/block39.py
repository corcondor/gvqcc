"""Find and certify a 39-product block without fixing its rank-one span."""
import json
from collections import Counter
from inner import add, apply, bs, ids, null, rank, red, word
from ordinary_bound import trace, transpose


def block(S):
    directions = set(S)
    B = {}
    for v in sorted(S, key=lambda s: sum((s ^ t) in directions for t in S), reverse=True):
        if add(B, v)[0] and len(B) == 8:
            break
    return [i for i, v in enumerate(S) if not red(B, v)[0]]


def rectangles(k, normal):
    target = [a ^ b for i, (a, b) in enumerate(zip(word(k-1), word(k))) if i % 7 != 6]
    Y = transpose(target, 1219)
    return [sum((Y[16*y+x] ^ Y[16*y] ^ Y[x] ^ Y[0]) << (30*j)
                for j, x in enumerate(normal[1:])) for y in range(1, 76)]


def certificate(k):
    normal, W, S, _ = trace(k)
    I = block(S)
    assert len(I) == 39 and rank(S[i] for i in I) == 8
    selector = sum(3 << (2*i) for i in I)
    F = bs(W)
    rows = []
    for t in rectangles(k, normal):
        r, m = red(F, t)
        assert not r
        rows.append(apply(W, m & selector))
    T = bs(rows)
    assert len(T) == 75
    pivots = sorted(T, reverse=True)
    def quotient(t):
        for j in pivots:
            if (t >> j) & 1:
                t ^= T[j][0]
        return t
    outputs = [0]
    for s, _ in bs([S[i] for i in I]).values():
        outputs.extend([v ^ s for v in outputs])
    hits, dims = Counter(), Counter()
    for s in outputs[1:]:
        # The image of low directions under v -> (s tensor v) mod T.
        U = bs([quotient(s << (30*l)) for l in range(12)])
        d = 12-len(U)
        assert 0 <= d <= 2
        dims[d] += 1
        if d == 1:
            values = [0]
            for v, _ in U.values():
                values.extend([w ^ v for w in values])
            hits.update(values[1:])
    maximum = max(hits.values(), default=0)
    assert dims[2] < 37 and dims[2] + maximum < 38
    return dict(bank=k, indices=I, dimension=len(T), one=dims[1], two=dims[2],
                overlap=maximum, max_pairs=maximum+dims[2], minimum=len(I))


if __name__ == "__main__":
    print(json.dumps([certificate(k) for k in (2, 3, 4, 6, 8, 9, 10, 12, 13, 14)], indent=2))
