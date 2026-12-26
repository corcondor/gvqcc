"""Generate diagnostic KMBs for the 991 ordinary addresses only.

Never submit these circuits. The 228 exceptional addresses are unimplemented.
"""
import hashlib
import json
from pathlib import Path
from inner import M, N, add, addresses, apply, bs, ids, red, root, word
from rebuild import NativeKMB, Op, cx, cz
from ordinary_bound import column, transpose
from ordinary_rotate import C, extend, form, solve


def high_basis(z):
    H = [column(v, 0) for v in [M]+addresses[4:]]
    B, pairs = bs(H), []

    def insert(t, limit):
        u = apply(H, t)
        other = None
        for j in range(1, limit):
            m = 1 << j
            if form(u, H[j], z):
                if other is None:
                    other = m
                    continue
                m ^= other
            f = u & apply(H, m)
            assert extend(f & C, z) == f
            if add(B, f)[0]:
                H.append(f)
                pairs.append((t, m))
    i = 1
    while i < len(H) and len(H) < 76:
        insert(1 << i, i)
        i += 1
    for i in range(2, 76):
        if i >= len(H) or len(H) == 76:
            break
        for j in range(1, i):
            insert((1 << i) ^ (1 << j), len(H))
    assert len(H) == 76 and len(pairs) == 68
    return H, pairs


def low_basis(k):
    old = word(k-1)
    tags = [old[7*i+5] ^ old[7*i+6] for i in range(5)]
    L = []
    for t in [M]+addresses[:4]+tags:
        assert t == sum((t & 65535) << (16*y) for y in range(77)) & M
        L.append(t & 65535)
    B, pairs = bs(L), []
    for i in range(2, 10):
        for j in range(1, i):
            f = L[i] & L[j]
            if add(B, f)[0]:
                L.append(f)
                pairs.append((1 << i, 1 << j))
    assert len(L) == 16 and len(pairs) == 6
    return L, pairs


def validate(k, normal, circuit):
    before, after = word(k-1), word(k)
    start = [x | (x << N) for x in addresses]
    q = start + [a | (b << N) for a, b in zip(before, after)] + [0]*76
    expected = [b | (a << N) for a, b in zip(before, after)]
    phase = 0
    for op in circuit.ops:
        w = op.wires
        if op.raw == 17:
            q[w[0]] ^= M | (M << N)
        elif op.raw == 33:
            q[w[1]] ^= q[w[0]]
        elif op.raw == 49:
            q[w[2]] ^= q[w[0]] & q[w[1]]
        elif op.raw == 80:
            assert not phase
            phase, q[w[0]] = q[w[0]], 0
        else:
            assert op.raw == 160 and op.condition == 0
            phase ^= q[w[0]] & q[w[1]]
    assert not phase and not any(q[46:]) and q[:11] == start
    errors = 0
    for a, b in zip(q[11:46], expected):
        errors |= a ^ b
    good = sum(1 << i for i in range(N) if i % 16 in normal)
    assert not errors & (good | (good << N))
    assert errors & M == errors >> N
    return (errors & M).bit_count()


def compile_diagnostic(k, normal, z, controls, hi, low):
    H, high = high_basis(z)
    L, ls = low_basis(k)
    HB, LB = bs(H), bs(L)
    out = [11+7*i+j for i in range(5) for j in range(6)]
    tags = [17+7*i for i in range(5)]
    hw = [None]+list(range(4, 11))+list(range(46, 114))
    lw = [None]+list(range(4))+tags+list(range(114, 120))
    tag_ops = [cx(w-1, w) for w in tags]
    ops = tag_ops.copy()
    A, B = 120, 121

    def xor(w, m, target):
        return [cx(w[i], target) for i in ids(m)]

    def control(a, u, target):
        x = sum(1 << normal[j] for j in ids(u))
        r, m = red(HB, a)
        q, n = red(LB, x)
        assert not r and not q
        return xor(hw, m, target)+xor(lw, n, target)

    stored = []
    for wires, pairs, offset in [(hw, high, 8), (lw, ls, 10)]:
        for i, (x, y) in enumerate(pairs):
            target = wires[offset+i]
            setup = xor(wires, x, A)+xor(wires, y, B)
            ops.extend(setup+[Op(49, (A, B, target))]+setup[::-1])
            stored.append((target, setup))
    for t, a, x in zip(out, transpose(hi, 30), transpose(low, 30)):
        ops.extend(control(a, x, t))
    for s, a, b, u, v in controls:
        p, *rest = ids(s)
        fan = [cx(out[p], out[j]) for j in rest]
        setup = fan+control(a, u, A)+control(b, v, B)
        ops.extend(setup+[Op(49, (A, B, out[p]))]+setup[::-1])
    for target, setup in reversed(stored):
        ops.extend([Op(80, (target,), 0)]+setup+[cz(A, B)]+setup[::-1])
    ops.extend(tag_ops)
    circuit = NativeKMB.blank(122)
    circuit.ops = ops
    raw = circuit.to_bytes()
    parsed = NativeKMB.parse(raw)
    assert raw == parsed.to_bytes()
    n = validate(k, normal, parsed)
    assert n > 0
    dest = Path("diagnostics_only")
    assert dest.resolve() != root.resolve()
    dest.mkdir(exist_ok=True)
    name = f"partial991_bank{k}.kmb"
    (dest / name).write_bytes(raw)
    return dict(bank=k, name=name, ordinary_each_way=991, exceptional_failures_each_way=n,
                sha256=hashlib.sha256(raw).hexdigest(), **parsed.stats())


if __name__ == "__main__":
    results = []
    def record(*args):
        results.append(compile_diagnostic(*args))
    for k in (2, 3, 6, 8, 9, 10, 13, 14):
        solve(k, record)
    assert len(results) == 8
    print(json.dumps(results, indent=2))
