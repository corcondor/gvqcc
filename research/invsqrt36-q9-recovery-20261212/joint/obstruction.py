"""Two-product obstruction for restoring q10 after preserving q10 XOR q33.
Original circuit by Syed Asad Ali. See ../NOTICE.
"""
import json
import sys
from itertools import combinations
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "space"))
from transport import X, SHA, s, n, sym, insert, reduce, span, positions


def test(t):
    X.apply(s[X.clock:t])
    assert not any(any(v) for v in X.q)
    q = [w.get(frozenset(), 0) for w in X.q]
    f = q[10]
    q[33] ^= f
    q[10] = 0
    # Form a basis of the available signals modulo the constant.
    D = {}
    insert(sym.ALL, D)
    ids = [i for i, w in enumerate(q) if insert(w, D) is None]
    for i, j in combinations(ids, 2):
        insert(q[i] & q[j], D)
    d2 = len(D)
    assert reduce(f, D)[0]
    # Nullspace of g -> f g modulo D_2. Bit 36 represents 1.
    kernel = []
    for i in ids + [36]:
        v = f if i == 36 else f & q[i]
        rel = insert(v, D, 1 << i)
        if rel is not None:
            kernel.append(rel)
    assert kernel == [68]
    g = q[2] ^ q[6]
    slices = []
    for label, mask in [(1, g), (0, sym.ALL ^ g)]:
        B = {}
        insert(mask, B)
        wires = [i for i in ids if insert(q[i] & mask, B) is None]
        affine_rank = len(B)
        assert reduce(f & mask, B)[0]
        terms = list(combinations(wires, 2))
        relations = []
        for j, (a, b) in enumerate(terms):
            rel = insert(mask & q[a] & q[b], B, 1 << j)
            if rel is not None:
                relations.append(rel)
        rem, first = reduce(mask & f, B)
        def polar_rank(z):
            M = [0] * 36
            for j in positions(z):
                a, b = terms[j]
                M[a] ^= 1 << b
                M[b] ^= 1 << a
            rows = {}
            for v in M:
                insert(v, rows)
            return len(rows)
        rank = None if rem else min(polar_rank(first ^ z) for z in span(relations))
        assert (label == 1 and rank == 4) or (label == 0 and rank is None)
        slices.append(dict(g=label, inputs=mask.bit_count(), affine_rank=affine_rank,
                           affine=False, quadratic=not rem, quadratic_rank=len(B),
                           quadratic_relations=len(relations), minimum_polar_rank=rank))
    return dict(cut=t, basis_mod_constant=ids, quadratic_rank=d2, target_in_D2=False,
                kernel_basis=kernel, slices=slices, minimum_paid_at_least=3)


if __name__ == "__main__":
    print(json.dumps(dict(sha256=SHA, sample=n, cases=[test(t) for t in [17075, 17091]]), indent=2))
