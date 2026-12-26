"""Fixed ordinary-column subspaces for Chemistry ANGLE.

Run next to inner.py and rebuild.py. Input is given by ANGLE_PARENT.
A candidate must keep both H and W as spaces, not specific bases.
The exceptional columns need not satisfy any condition in this test.
"""
import json
from collections import defaultdict
from inner import M, add, addresses, apply, bs, ids, null, rank, red, root, word
from rebuild import NativeKMB, check


def column(f, x):
    return sum(((f >> (16*y + x)) & 1) << y for y in range(77))


def transpose(columns, n):
    return [sum(((v >> i) & 1) << j for j, v in enumerate(columns)) for i in range(n)]


def trace(k, *, wires=False):
    circuit = NativeKMB.read(root / f"angle_k_{k}.kmb")
    check(k, circuit)
    old, new = word(k-1), word(k)
    q = addresses + old + [0]*82
    start = [M] + addresses + [old[i+5] ^ old[i+6] for i in range(0, 35, 7)]
    scratch, direct = [], []
    measured = False
    for op in circuit.ops:
        w = op.wires
        if op.raw == 17:
            q[w[0]] ^= M
        elif op.raw == 33:
            q[w[1]] ^= q[w[0]]
        elif op.raw == 49:
            assert not measured
            f, g = q[w[0]], q[w[1]]
            q[w[2]] ^= f & g
            if w[2] >= 46:
                scratch.append(f & g)
            else:
                direct.append((f, g))
        elif op.raw == 80:
            measured = True
    B = start + scratch
    B0 = bs(B)
    assert all(not red(B0, v)[0] for pair in direct for v in pair)
    all_products = B + [f & g for f, g in direct]
    P = bs(all_products)
    assert len(P) == len(all_products)
    target = [a ^ b for i, (a, b) in enumerate(zip(old, new)) if i % 7 != 6]
    coeffs = [red(P, v) for v in target]
    assert all(r == 0 for r, _ in coeffs)
    outputs = transpose([m >> len(B) for _, m in coeffs], len(direct))

    # On these columns all scratch and input directions are h(y) xor l(x).
    C = (1 << 76)-1
    normal = [x for x in range(16)
              if all(((column(v, x) ^ column(v, 0)) & C) in (0, C) for v in B)]
    assert len(normal) == 13 and normal[:3] == [0, 1, 2]
    for x in (1, 2):
        assert all(((column(v, x) ^ column(v, 0)) >> 76) == (((v >> x) ^ v) & 1) for v in B)
    H = [column(v, 0) for v in B]
    assert rank(H) == rank(v & C for v in H) == 76
    H0 = bs(H)
    triples, exclusive = [], []
    for (f, g), s in zip(direct, outputs):
        if all(column(f & g, x) == 0 for x in normal):
            exclusive.append(f & g)
            continue
        assert s
        triples.append((f, g, s))
    W, S = [], []
    for f, g, s in triples:
        S.append(s)
        for t in (f, g):
            W.append(sum(s << (30*j) for j, x in enumerate(normal[1:]) if ((t >> x) ^ t) & 1))
    assert rank(W) == sum(v != 0 for v in W)
    assert len(S) == len(set(S))
    special, = [i for i in range(len(S)) if W[2*i] == W[2*i+1] == 0]
    f, g, _ = triples[special]
    assert red(H0, column(f & g, 0))[0]
    if wires:
        return normal, W, S, S[special], B, triples, exclusive
    return normal, W, S, S[special]


def rank_one(W, S):
    # For each low l, solve v tensor l in W. Here v is necessarily
    # in span(S), seen by reading any nonzero low slot of that tensor.
    output_basis = []
    B = {}
    for s in S:
        if add(B, s)[0]:
            output_basis.append(s)
    F = bs(W)
    pivots = sorted(F, reverse=True)

    def quotient(v):
        for j in pivots:
            if (v >> j) & 1:
                v ^= F[j][0]
        return v

    residual = [[quotient(v << (30*j)) for v in output_basis] for j in range(12)]
    matrix = [0]*len(output_basis)
    masks = defaultdict(list)
    for a in range(1, 4096):
        j = (a & -a).bit_length()-1
        matrix = [p ^ q for p, q in zip(matrix, residual[j])]
        low = a ^ (a >> 1)
        kernel = null(matrix)
        for t in range(1, 1 << len(kernel)):
            s = apply(output_basis, apply(kernel, t))
            tensor = sum(s << (30*j) for j in ids(low))
            r, mask = red(F, tensor)
            assert not r
            masks[s].append(mask)
    return masks


def cases(W, S):
    masks = rank_one(W, S)
    # A gate of low rank two always contributes vectors in U.
    U = bs([v for sub in masks.values() if len(sub) >= 3 for v in sub])
    r = rank(W)
    q = r - len(U)
    slack = 2*(len(S)-1) - r - q
    assert slack in (0, 1)
    affected = set()
    for j, s in enumerate(S):
        if bool(W[2*j]) ^ bool(W[2*j+1]):
            affected.add(s)
    def support(s, sub):
        return {s} | {S[i//2] for v in sub for i in ids(v)}
    extra = []
    for s, sub in masks.items():
        assert rank(sub) == (len(sub)+1).bit_length()-1
        if len(sub) >= 3:
            if s not in S or len(sub) > 3 or any(S[i//2] != s for v in sub for i in ids(v)):
                affected.update(support(s, sub))
            elif slack:
                extra.append(support(s, sub))
        elif red(U, sub[0])[0]:
            affected.update(support(s, sub))
        elif slack:
            extra.append(support(s, sub))
    return masks, r, q, slack, affected, extra


def certificate(k):
    normal, W, S, special = trace(k)
    masks, r, q, slack, affected, extra = cases(W, S)
    # Outside this set the two low controls at every original full-rank
    # gate are forced up to a change of basis. Project onto a component
    # killing the set but retaining the special product at y=76.
    gaps = []
    for change in [set()] + extra:
        E = bs(affected | change)
        assert red(E, special)[0] != 0
        gaps.append(len(E))
    return dict(bank=k, exceptional=sorted(set(range(16))-set(normal)),
                mixed=len(S), output_rank=rank(S), r=r, q=q, slack=slack,
                rank_one=sum(map(len, masks.values())), extra_cases=len(extra),
                affected_rank=gaps[0], max_affected_rank=max(gaps),
                special=hex(special), certified_minimum=len(S))


if __name__ == "__main__":
    print(json.dumps([certificate(k) for k in (2, 3, 4, 6, 8, 9, 10, 12, 13, 14)], indent=2))
