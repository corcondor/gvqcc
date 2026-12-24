"""Verify the four H129 plans, including each available product witness.

Invocation: ANGLE_PARENT=/path/to/submission python check.py 1
For stream replay, the full high space T at cut 35 is assumed.
The products extending the prefix to T are missing. Only a full synthesis and KMB validation would establish a score.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "solver"))
from inner import bs, add, red, orth, apply, rank, ids
from rebuild import preparekill, redx, word, addresses, M, N

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def complete(X, Y):
    B = bs(X)
    assert len(B) == len(X)
    return X + [v for v in Y if add(B, v)[0]]


def intersect(X, Y, n):
    return orth(orth(X, n) + orth(Y, n), n)


def verify(bank):
    d = json.loads((HERE / f"plan{bank}.json").read_text())
    assert d['bank'] == bank
    rows = [{int(k): a for k, a in r.items()} for r in d['rows']]
    assert len(rows) == d['nr'] == 236
    assert sum(len(r) == 8 for r in rows) == 125
    assert all(1 <= len(r) <= 2 for r in rows[125:])
    assert sorted(a for r in rows for a in r.values()) == list(range(N))
    assert N == 1219
    H, gates = d['H_199'], d['gates']
    assert len(H) == rank(H) == d['dimH'] == 129
    assert len(gates) == 94
    # Each short row has a linear mask on the 125 complete representatives.
    # Four independent directions are left after restriction to those rows.
    full = (1 << 125) - 1
    assert [v & full for v in H[:125]] == [1 << i for i in range(125)]
    assert all(not v & full for v in H[125:])

    def lift(v):
        assert 0 <= v < (1 << len(rows))
        return sum(1 << a for i in ids(v) for a in rows[i].values())

    target, before = word(bank), word(bank - 1)
    fixed = [M] + addresses[:4] + addresses[7:]
    fixed += [target[i] ^ target[i - 1] for i in range(6, 35, 7)]
    U = d['U81_199']
    assert U[:14] == d['fix14_199']
    assert list(map(lift, U[:14])) == fixed
    assert len(U) == 64 == 14 + len(d['U144_gates'])
    for n, (a, b) in enumerate(d['U144_gates'], 14):
        assert 0 <= min(a, b) <= max(a, b) < 1 << n
        assert apply(U, a) & apply(U, b) == U[n]
    p1, p2, p3 = (d[f'p{j}_199'] for j in (1, 2, 3))
    assert H[-4:] == [U[8], U[-1], p2, p3]
    assert lift(p1) == addresses[10] ^ lift(U[-1])
    assert lift(U[-1]).bit_count() == 24
    assert lift(p2) == lift(p1) & addresses[5]
    assert lift(p3) == lift(p1) & addresses[6]
    x, y, z = addresses[4], addresses[5] ^ lift(p2), addresses[6] ^ lift(p3)
    for r in rows:
        for lo, a in r.items():
            assert lo == sum(((v >> a) & 1) << i for i, v in enumerate([x, y, z]))
    L = [x, y, z, x & y, x & z, y & z, x & y & z]
    selectors = []
    for lo in range(1, 8):
        sel = M
        for j, v in enumerate(L[:3]):
            sel &= v if lo >> j & 1 else M ^ v
        selectors.append(sel)
    assert rank(selectors + L) == 7
    h, v = d['hu_199'], d['hv_199']
    C = d['coeff_H_199']
    assert rank(H + U + h + v + C) == 129
    A, B = [], []
    for i, (u0, v0, m) in enumerate(gates):
        assert 0 < m < 1 << 30
        A.append(lift(h[i]) ^ apply(selectors, u0))
        B.append(lift(v[i]) ^ apply(selectors, v0))
    changes = [a ^ b for i, (a, b) in enumerate(zip(target, before)) if i % 7 < 6]
    assert len(C) == len(changes) == 30
    for j, expected in enumerate(changes):
        out = lift(C[j]) ^ apply(selectors, d['coeff_L'] >> (7 * j) & 127)
        for i, (_, _, m) in enumerate(gates):
            if m >> j & 1:
                out ^= A[i] & B[i]
        assert out == expected, (bank, j)

    order = d['ord_full']
    assert sorted(order) == list(range(94))
    assert d['min_m0'] == 35 and d['n_tail_keep'] in (40,41)
    base = U + [p2, p3]
    T = complete(base, [w for i in order[:35] for w in (h[i], v[i])])
    assert len(T) == 91
    live, required = bs(base), bs(T)
    for a, b in d['prefix_stage3']:
        assert not red(live, a)[0] and not red(live, b)[0]
        assert not red(required, a & b)[0] and add(live, a & b)[0]
    prefix = len(live)
    assert len(live)==len(base)+len(d["prefix_stage3"])
    assert rank([x&full for x in T])==87
    assert rank([x&full for x in H])==125
    assert rank(base)==66
    assert 68 <= prefix <= 91

    # The live span includes 17 fixed inputs. The fixed inputs contain the
    # constant as a virtual wire. Thirty work outputs are outside this span.
    G = list(map(lift, H)) + L
    basis = bs(G)
    assert len(basis) == 136

    def coord(v):
        return redx(basis, v)

    def back(m):
        return apply(G, m)

    def high(V):
        hi = intersect(V, [1 << i for i in range(129)], 136)
        return [apply(H, m) for m in hi]

    f = list(map(coord, fixed + addresses[4:7]))
    ab = [(coord(a), coord(b)) for a, b in zip(A, B)]
    Q = complete(f, [coord(t) for t in L[3:] + list(map(lift, T))])
    peak = len(Q)
    attained = T
    cuts = 0
    pending = []
    progress = {int(i): v for i, v in d.get("stream_progress", {}).items()}
    witnessed = sum(map(len, progress.values()))
    for pos, i in enumerate(order):
        following = complete(Q, list(ab[i]))
        peak = max(peak, len(following))
        inc = len(following) - len(Q)
        if inc:
            assert pos >= 35
            U0, T0 = high(Q), high(following)
            assert len(T0) == len(U0) + inc
            assert rank(attained + T0) == len(attained) + inc
            pending.append([pos, U0, T0, attained])
            active = bs(U0)
            larger = bs(T0)
            previous = bs(attained)
            for lhs, rhs in progress.pop(pos, []):
                assert not red(active, lhs)[0] and not red(active, rhs)[0]
                product = lhs & rhs
                assert not red(larger, product)[0]
                assert add(previous, product)[0] and add(active, product)[0]
            assert len(active)==len(T0) and len(previous)==len(attained)+inc
            attained = complete(attained, T0)
        Q = following
        if 35 <= pos + 1 <= 94 - d["n_tail_keep"]:
            need = f + [w for j in order[pos + 1:] for w in ab[j]]
            keep = complete(f, intersect(Q, need, 136))
            if len(keep) < len(Q):
                ordered = complete(keep, Q)
                assert len(ordered) == len(Q)
                preparekill(list(map(back, ordered)), len(keep))
                cuts += 1
                Q = keep
    assert witnessed == 38
    assert not progress
    assert len(attained) == 129 and peak <= 99
    V = [back(m) * ((1 << N) + 1) for m in Q]
    outputs = [a | b << N for i, (a, b) in enumerate(zip(target, before)) if i % 7 < 6]
    preparekill(V[:17] + outputs + V[17:], 47)
    print(f"Bank {bank} | H=129 | 30 x {N} outputs | prefix {prefix}/91 | "
          f"{cuts} retirement checks + joint final check | planned peak {peak + 29}Q | "
          f"stream witnesses {witnessed}/38 | unresolved products {91 - prefix} + {38 - witnessed}")
    return pending


if __name__ == '__main__':
    jobs = verify(int(sys.argv[1]))
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(json.dumps(jobs) + '\n')
