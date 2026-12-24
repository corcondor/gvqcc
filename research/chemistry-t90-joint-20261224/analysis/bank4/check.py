"""Check an abstract 200-paid Bank 4 table, its 15-product prefix and the obstruction."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import subprocess

from inner import M, addresses, add, apply, bs, ids, null, orth, rank, red, root, word, XX
from rebuild import NativeKMB, check, transpose

HERE = Path(__file__).resolve().parent
N = 76
FULL = (1 << N) - 1
CB = 13
Z = 0x2000006
HIGH = list(range(6, 50))
S15, S9 = [67, 72, 76], [77]
M23 = sorted(set(range(50, 78)) - set(S15 + S9))
MIX = list(range(78, 199))
D = [u ^ v for i, (u, v) in enumerate(zip(word(3), word(4))) if i % 7 != 6]
E = sum(1 << (16*y + CB) for y in range(N))


def col(v, x=0):
    return sum(((v >> (16*y + x)) & 1) << y for y in range(77))


def embed(v):
    return sum(1 << (16*y + CB) for y in ids(v))


def read():
    source = root / 'angle_k_4.kmb'
    assert hashlib.sha256(source.read_bytes()).hexdigest() == '4fafc6e9f578dc100b0d5f4bb481fa3e270ff9087cbe167827b8d9c913f98345'
    bank = NativeKMB.read(source)
    check(4, bank)
    a = word(3)
    q = addresses + a + [0]*82
    G = [M] + addresses + [a[i+5] ^ a[i+6] for i in range(0, 35, 7)]
    controls = []
    for op in bank.ops:
        w = op.wires
        if op.raw == 17:
            q[w[0]] ^= M
        elif op.raw == 33:
            q[w[1]] ^= q[w[0]]
        elif op.raw == 49:
            u, v = q[w[0]], q[w[1]]
            controls.append((u, v))
            G.append(u & v)
            q[w[2]] ^= u & v
    assert len(controls) == 201 and rank(G) == len(G)
    B = G[:95]
    T = bs(B)
    uv = []
    for u, v in controls:
        r, m = red(T, u)
        s, n = red(T, v)
        assert not (r or s)
        uv.append((m, n))
    A = [red(bs(G), v) for v in D]
    assert not any(r for r, m in A)
    R = [m for r, m in A]
    S = transpose(R, len(G))[17:]
    assert S[-2:] == [0x2000002, 4]
    assert all(not (g & ~E) for g in G[-2:])
    return B, uv, R, S


def prefix(B, uv, R, S):
    case = json.loads((HERE / 'prefix.json').read_text())
    assert case['bank'] == 4 and case['z'] == Z and case['cb'] == CB
    H = [col(M)] + [col(v) for v in addresses[4:]] + [col(B[17+i]) for i in HIGH]
    assert rank(H) == 52
    Q = [col(apply(D, v)) for v in orth([S[i] for i in MIX], 30)]
    assert len(Q) == 6 and rank(Q+H) == 52
    U = H[:18]
    wires = B[:]
    for i in HIGH:
        v = case['lift_mask'][str(i)]
        assert not (v & ~FULL)
        wires[17+i] = (B[17+i] & ~E) ^ embed(v)
    assert B[:33] == wires[:33]
    assert rank(B[:33]) == 33
    for x in range(16):
        assert not red(bs(B[:33]), sum(1 << a for a in range(x, 1219, 16)))[0]
    for i in range(16):
        a, b = uv[i]
        assert apply(wires[:17+i], a) & apply(wires[:17+i], b) == wires[17+i]
    I = [col(M) & FULL] + [col(v, CB) for v in addresses[4:]] + [col(wires[17+i], CB) for i in HIGH]
    Hbasis = bs(H)
    for a, b in case['seeds']:
        v = apply(U, a) & apply(U, b)
        assert red(bs(U), v)[0]
        U.append(v)
    assert len(U) == 23 and rank(U+Q) == 29
    for v in U+Q:
        r, a = red(Hbasis, v)
        assert r == 0 and apply(I, a) == (v & FULL)
    for j, v in enumerate(H[8:], start=8):
        assert all((col(wires[17+HIGH[j-8]], x) == (v if x < 3 else v & FULL))
                   for x in range(16) if x != CB)
    for i in M23:
        a, b = uv[i]
        wires[17+i] = apply(wires[:17+i], a) & apply(wires[:17+i], b)
    out = wires + [apply(wires, uv[i][0]) & apply(wires, uv[i][1]) for i in MIX] + [0, 0]
    correction = apply(wires, case['control1']) & apply(wires, case['control2'])
    assert apply(wires, case['control2']) == E and correction
    for j, target in enumerate(D):
        assert target == apply(out, R[j]) ^ (correction if Z >> j & 1 else 0)
    # On x=15, the 24 later products and three selectors have independent
    # slopes. None of their combinations is in U. The same holds for x=9
    # once these 27 directions are removed.
    for x, group in [(15, M23 + S15), (9, S9)]:
        slopes = [(col(B[17+i], x) ^ col(B[17+i])) & FULL for i in group]
        assert rank([v & FULL for v in U] + slopes) == len(U) + len(group)
    return H, Q, U


def all_masks(B, uv, R, S, H, Q, U):
    A = bs(U+Q)
    for h in H:
        add(A, h, 1 << len(A))
    assert len(A) == 52
    # On column 13 only, a mask is a functional on H/(U+Q).
    J = [0] * len(B)
    for i in HIGH:
        J[17+i] = red(A, col(B[17+i]))[1] >> 29
    for j, i in enumerate(M23):
        J[17+i] = 1 << (23+j)
    # Values when the exceptional-column changes and m23 are zero.
    base = [col(v, CB) for v in B]
    for i in HIGH:
        base[17+i] = col(B[17+i]) & FULL
    for i in M23:
        base[17+i] = 0
    def encode(v):
        r, j = red(T, v)
        assert not r
        return (j >> 1) & ((1 << 23)-1)
    T = bs([Z] + [S[i] for i in MIX])
    assert len(T) == 24
    T = bs([v for v, c in T.values()] + [1 << i for i in range(30)])
    signals = [encode(S[i]) for i in MIX]
    Jout = [encode(s) for s in transpose(R, 218)[:95]]
    C = [apply(J, m) for i in M23+MIX for m in uv[i]]
    const = [apply(base, m) for i in M23+MIX for m in uv[i]]
    linear = [XX(f for f, s in zip(J, Jout) if (s >> j) & 1) for j in range(23)]
    products = transpose(signals, 23)
    F = [col(v, CB) ^ apply(base, m & ((1 << 95)-1)) for v, m in zip(D, R)]
    target = transpose(F, 76)
    lines = ['23 24 121 76', ' '.join(map(str, C)), ' '.join(map(str, linear)),
             ' '.join(f'{p & ((1 << 64)-1)} {p >> 64}' for p in products)]
    for y in range(76):
        lines.append(f'{y} {encode(target[y])} ' + ' '.join(str(v >> y & 1) for v in const))
    answer = subprocess.check_output([HERE / 'masks'], input='\n'.join(lines), text=True)
    choices = {}
    for line in answer.splitlines():
        y, *masks = map(int, line.split())
        choices[y] = []
        for x in sorted(masks):
            state = sum(((v >> y & 1) ^ ((x & j).bit_count() & 1)) << i
                        for i, (v, j) in enumerate(zip(base, J)))
            for i in M23+MIX:
                a, b = uv[i]
                state |= ((a & state).bit_count() & (b & state).bit_count() & 1) << (17+i)
            residual = sum((((v >> (16*y+CB)) ^ (state & m).bit_count()) & 1) << j
                           for j, (v, m) in enumerate(zip(D, R)))
            assert residual in (0, Z)
            choices[y].append(x | (int(bool(residual)) << 23))
    assert set(choices) == set(range(76)) and all(choices.values())
    # For any choice of the 76 masks, the correction cannot lie in U.
    fixed = [y for y, w in choices.items() if len({s >> 23 for s in w}) == 1]
    mask = sum(1 << y for y in fixed)
    z = sum((choices[y][0] >> 23) << y for y in fixed)
    assert rank([h & mask for h in U] + [z]) == 24
    return A, choices, len(fixed)


def next_product(U, H, A, choices):
    L = orth(H, 77)
    T = dict(A)
    for i in range(77):
        add(T, 1 << i, 0)
    def project(v):
        return sum(((h & v).bit_count() & 1) << i for i, h in enumerate(L)) | ((red(T, v)[1] >> 29) << 25)
    lines = [' '.join(str(project(a & b)) for b in U[1:]) for a in U[1:]]
    for y in sorted(choices, key=lambda y: (len(choices[y]), y)):
        state = sum((u >> y & 1) << j for j, u in enumerate(U[1:]))
        lines.append(' '.join(map(str, [state, len(choices[y])] + choices[y])))
    answer = subprocess.check_output([HERE / 'next'], input='\n'.join(lines), text=True)
    hits = answer.splitlines()
    count, in_base, surviving, extended = map(int, hits.pop().split())
    assert len(hits) == surviving == in_base and extended == 0
    basis = bs(U)
    for line in hits:
        _, a, b, flags, mask = line.split()
        assert int(flags) == int(mask) == 0
        v = apply(U[1:], int(a)) & apply(U[1:], int(b))
        assert not red(basis, v)[0]
    return count, surviving


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    inputs = read()
    H, Q, U = prefix(*inputs)
    A, choices, fixed = all_masks(*inputs, H, Q, U)
    count, surviving = next_product(U, H, A, choices)
    print(json.dumps(dict(bank=4, table_addresses=1219, table_bits=30*1219,
          high_generated=len(U)-8, high_remaining=len(H)-len(U),
          mask_tests=76*(1 << 23), masks=sum(map(len, choices.values())),
          choices_per_row=dict(sorted(Counter(map(len, choices.values())).items())),
          fixed_correction_rows=fixed, ordinary_planes=count, surviving=surviving,
          new_products=0, KMB=False), indent=2))
