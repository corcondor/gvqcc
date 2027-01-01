"""Data path adapted from PR #710 terminal/endproducts.py for A9R2."""
from pathlib import Path
import numpy as np
import kickmix as km

N = 1219
MASK = (1 << N) - 1


def bits(v):
    while v:
        yield (v & -v).bit_length() - 1
        v &= v - 1


def put(B, x, y=0):
    while x:
        p = x.bit_length() - 1
        if p not in B:
            B[p] = (x, y)
            return True, y
        a, b = B[p]
        x ^= a
        y ^= b
    return False, y


def basis(values):
    B = {}
    out = []
    for v in values:
        if put(B, v)[0]:
            out.append(v)
    return out


def rows(cols, height):
    width = (height + 7) // 8
    buf = b"".join(v.to_bytes(width, "little") for v in cols)
    arr = np.frombuffer(buf, np.uint8).reshape(len(cols), width)
    transposed = np.unpackbits(arr, axis=1, bitorder="little").T
    data = np.packbits(transposed, axis=1, bitorder="little")
    return [int.from_bytes(row.tobytes(), "little") for row in data[:height]]


def bitmap(a):
    return int.from_bytes(np.packbits(a, bitorder="little").tobytes(), "little")


def parse(path, words, k):
    c = km.Circuit.from_file(str(path))
    assert c.num_qubits <= 128
    assert {r: [x.id for x in v] for r, v in c.register_data.items()} == {
        "selection": list(range(11)),
        **{f"word_{i}": list(range(11 + 7*i, 18 + 7*i)) for i in range(5)}}
    old = words[:, 5*k-5:5*k] if k else np.zeros((N, 5), dtype=np.uint8)
    new = words[:, 5*k:5*k+5]
    data = np.vstack([old, new])
    vs = [MASK | MASK << N]
    vs += [bitmap(((np.arange(2*N) % N) >> j) & 1) for j in range(11)]
    vs += [bitmap((data[:, j // 7] >> (j % 7)) & 1) for j in range(35)]
    q = vs[1:] + [0] * 82
    wire = [1 << (j + 1) if j < 46 else 0 for j in range(128)]
    used = 0
    controls = []
    for line in str(c).splitlines():
        op, *args = line.split()
        if op in ("REGISTER", "APPEND_TO_REGISTER", "Z", "CZ", "CCZ", "NEG", "BIT_INVERT"):
            continue
        assert "if" not in args, line
        i = int(args[0][1:])
        if op == "HMR":
            wire[i] = q[i] = 0
        elif op == "X":
            q[i] ^= vs[0]
            wire[i] ^= 1
        elif op == "CX":
            j = int(args[1][1:])
            q[j] ^= q[i]
            wire[j] ^= wire[i]
        elif op == "CCX":
            j, t = [int(a[1:]) for a in args[1:]]
            used |= wire[i] | wire[j]
            controls.append((q[i], q[j]))
            wire[t] ^= 1 << len(vs)
            vs.append(q[i] & q[j])
            q[t] ^= vs[-1]
        else:
            raise ValueError(line)
    assert q[:11] == vs[1:12] and not any(q[46:])
    assert q[11:46] == [(v >> N) | ((v & MASK) << N) for v in vs[12:47]]
    F = vs[:47] + [v for i, v in enumerate(vs[47:], 47) if used >> i & 1]
    G = []
    for i, (x, y) in enumerate(controls, 47):
        if used >> i & 1:
            continue
        s = sum(((v >> i) & 1) << j for j, v in enumerate(wire))
        assert (x & MASK) == (x >> N) and (y & MASK) == (y >> N)
        assert 0 < s < (1 << 46)
        G.append((x & MASK, y & MASK, s))
    return len(controls), F, G


def split(F):
    # Kernel and image of the forward / reverse difference map on F.
    table, invariant, difference = {}, [], []
    for v in F:
        x, y = v & MASK, v >> N
        added, value = put(table, x ^ y, x)
        if added:
            difference.append(x ^ y)
        else:
            invariant.append(value)
    U = basis(invariant)
    assert U[0] == MASK and len(U) + len(difference) == len(basis(F))
    return U, difference
