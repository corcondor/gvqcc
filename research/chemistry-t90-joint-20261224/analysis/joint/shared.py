"""Four independent changes of tail controls are needed on two columns."""
from collections import Counter
import json
from inner import M, addresses, apply, bs, ids, null, red, root, word, XX
from rebuild import NativeKMB, check, transpose


def audit(bank):
    old = word(bank-1)
    goal = [a ^ b for i, (a, b) in enumerate(zip(old, word(bank))) if i%7 != 6]
    q = addresses + old + [0]*82
    head = [M] + addresses + [old[i+5] ^ old[i+6] for i in range(0, 35, 7)]
    pairs = []
    circuit = NativeKMB.read(root / f'angle_k_{bank}.kmb')
    check(bank, circuit)
    for op in circuit.ops:
        w = op.wires
        if op.raw == 17:
            q[w[0]] ^= M
        if op.raw == 33:
            q[w[1]] ^= q[w[0]]
        if op.raw == 49:
            a, b, t = w
            u, v = q[a], q[b]
            q[t] ^= u & v
            if t >= 46:
                assert not pairs
                head.append(u & v)
            else:
                pairs.append((u, v))
    P = bs(head + [a & b for a, b in pairs])
    assert len(P) == len(head) + len(pairs)
    R = [red(P, v) for v in goal]
    assert all(not r for r, m in R)
    S = transpose([m for r, m in R], len(P))[len(head):]
    T = bs(head)
    # Retrieve the one-column selector products, excluding pure low columns.
    selectors = {}
    for i, v in enumerate(head[17:], start=17):
        support = {a % 16 for a in ids(v)}
        if len(support) == 1 and 0 < v.bit_count() < 76:
            selectors.setdefault(next(iter(support)), []).append(i)
    (x1, p1), (x3, p3) = sorted(selectors.items(), key=lambda p: len(p[1]))
    assert len(p1) == 1 and len(p3) == 3 and min(x1, x3) >= 3
    frozen = ((1 << len(head))-1) ^ sum(1 << i for i in p1+p3)
    def strip(v):
        r, m = red(T, v)
        assert not r
        return apply(head, m & frozen)
    gates = [(strip(u), strip(v), s) for (u,v),s in zip(pairs,S)]
    err = [g ^ apply(head, m & frozen) for g, (_, m) in zip(goal,R)]
    for a,b,s in gates:
        for j in ids(s):
            err[j] ^= a & b

    def classes(x, bits, limit):
        addresses_x = [16*y+x for y in range(76)]
        labels = [sum(((head[i] >> a)&1) << j for j,i in enumerate(bits)) for a in addresses_x]
        order = [z for z, size in Counter(labels).most_common(limit)]
        return [[a for a,z in zip(addresses_x,labels) if z==c] for c in order]

    def solutions(group):
        # Differences within a class remove all class-specific constants.
        def encode(v):
            return sum(((((v >> a) ^ (v >> group[0]))&1) << (30*j))
                       for j,a in enumerate(group[1:]))
        A = [encode(f)*s for u,v,s in gates for f in (u,v)]
        rhs = sum(encode(v) << i for i,v in enumerate(err))
        r, vector = red(bs(A), rhs)
        assert not r
        return vector, null(A)

    groups = classes(x1,p1,2) + classes(x3,p3,4)
    assert len(groups) == 6
    spaces = [solutions(g) for g in groups]
    # Relative to their respective majority classes, take one shift at x1
    # and three at x3. A three-coordinate encoding forces a dependence.
    ranks = []
    for subset in range(1,16):
        selected = ([0,1] if subset&1 else []) + ([2] if (subset>>1).bit_count()&1 else [])
        selected += [i+2 for i in ids(subset & 14)]
        rhs = XX(spaces[j][0] for j in selected)
        B = bs(v for j in selected for v in spaces[j][1])
        assert red(B, rhs)[0]
        ranks.append(len(B))
    return dict(bank=bank, columns=[x1,x3], sizes=list(map(len,groups)),
                coefficients=2*len(pairs), kernel_ranks=ranks, possible_dependencies=0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print(json.dumps([audit(k) for k in (2,3,4,6,8,9,10,12,13,14)],indent=2))
