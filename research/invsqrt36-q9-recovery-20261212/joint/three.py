"""Rule out three data products by a split test and two coupled kernels."""
from obstruction import X, SHA, s, n, sym, insert, reduce, span, positions, combinations, json


def split(q, f, mask):
    B = {}
    insert(mask, B)
    ids = [i for i, v in enumerate(q) if insert(mask & v, B) is None]
    terms = list(combinations(ids, 2))
    rels = []
    for j, (a, b) in enumerate(terms):
        z = insert(q[a] & q[b] & mask, B, 1 << j)
        if z is not None:
            rels.append(z)
    rem, start = reduce(f & mask, B)
    if rem:
        return None
    def rank(z):
        M = [0] * 36
        for j in positions(z):
            a, b = terms[j]
            M[a] ^= 1 << b
            M[b] ^= 1 << a
        R = {}
        for row in M:
            insert(row, R)
        return len(R)
    return min(rank(start ^ w) for w in span(rels))


def test(t):
    X.apply(s[X.clock:t])
    assert not any(any(v) for v in X.q)
    mask = sym.ALL ^ X.q[29].get(frozenset(), 0)
    q = [w.get(frozenset(), 0) & mask for w in X.q]
    f = q[10]
    q[33] ^= f
    q[10] = 0
    B = {}
    insert(mask, B)
    ids = [i for i, y in enumerate(q) if insert(y, B) is None]
    V = [mask] + [q[j] for j in ids]
    for a, b in combinations(ids, 2):
        if insert(q[a] & q[b], B) is None:
            V.append(q[a] & q[b])
    d2 = len(B)
    assert reduce(f, B)[0] and len(V) == d2
    for a, b, c in combinations(ids, 3):
        insert(q[a] & q[b] & q[c], B)
    d3 = len(B)
    assert not reduce(f, B)[0]
    # Basis for the kernel of multiplication by f modulo D3.
    K = []
    affine = []
    for j, v in enumerate(V):
        rel = insert(v & f, B, 1 << j)
        if rel is None:
            continue
        x = 0
        for k in positions(rel):
            x ^= V[k]
        K.append(x)
        if j <= len(ids):
            affine.append(sum(1 << (36 if k == 0 else ids[k-1]) for k in positions(rel)))
    assert len(affine) == 3 and affine[0] == 1 << 36
    tests = []
    for g in sorted(span(affine)):
        if not (g & ((1 << 36)-1)):
            continue
        M = 0
        for k in positions(g):
            M ^= mask if k == 36 else q[k]
        r = split(q, f, M)
        assert r is None or r >= 4
        tests.append(dict(g=g, support=M.bit_count(), minimum_polar_rank=r))
    assert [v['g'] for v in tests if v['minimum_polar_rank'] is not None] == [68]
    S = mask ^ q[2] ^ q[6]
    D = {}
    W = [S & v for v in K if insert(S & v, D) is None]
    C = {}
    for v in V[:len(ids)+1]:
        insert(S & v, C)
    ds = len(C)
    for a in W:
        for b in W:
            insert(a & b, C)
    assert reduce(f & S, C)[0]
    return dict(cut=t, inputs=mask.bit_count(), dim_D2=d2, dim_D3=d3, dim_K=len(K),
                affine_kernel=affine, splits=tests, projected_inputs=S.bit_count(),
                projected_dim_X=ds, projected_dim_K=len(W), projected_dim_X_plus_KK=len(C),
                target_in_X_plus_KK=False, minimum_paid_at_least=4)


if __name__ == "__main__":
    print(json.dumps(dict(sha256=SHA, sample=n, cases=[test(t) for t in [17075, 17091]]), indent=2))
