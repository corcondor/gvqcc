"""Exact certificate on changes to controls of terminal ANGLE products.

Usage: python endproducts.py /path/to/S9 [--bank k ...] > observed.json
Requires rank2 compiled next to this file. Checks the data path and a necessary
condition, leaving width, implementation order and phase corrections free.
"""
import argparse
import collections
import hashlib
import json
import random
import struct
import subprocess
import sys
from pathlib import Path
import numpy as np
import kickmix as km

N = 1219
MASK = (1 << N) - 1
RANK = Path(__file__).resolve().with_name("rank2")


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


def fast_rank(A, width):
    size = 8 * ((width + 63) // 64)
    data = struct.pack("<II", len(A), width) + b"".join(x.to_bytes(size, "little") for x in A)
    return int(subprocess.check_output([RANK], input=data))


def self_test():
    rng = random.Random(3011)
    for n in (1, 7, 61, 64, 65, 125, 127, 256, 769):
        for dim in (n, n // 2, 10):
            cols = [rng.getrandbits(n) for _ in range(dim)]
            A = []
            for _ in range(n + 3):
                v = 0
                for j in bits(rng.getrandbits(dim)):
                    v ^= cols[j]
                A.append(v)
            assert fast_rank(A, n) == len(basis(A))


def bitmap(a):
    return int.from_bytes(np.packbits(a, bitorder="little").tobytes(), "little")


def parse(path, words, k, check_prefix=False):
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
            if check_prefix:
                assert (x & MASK) == (x >> N) and (y & MASK) == (y >> N)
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


def certify(B, G, invariant):
    # Basis B acts as both the shift space and the space of free corrections.
    # Suppress the constant shift for invariant rows: x, y already belong to B.
    d = len(B)
    skip = int(invariant)
    dim = d - skip
    width = dim * 2 * len(G)
    ranks, coord_basis, output_masks = [], {}, []
    for x, y, s in G:
        V = basis(B + [v & u for u in (x, y) for v in B[skip:]])
        ranks.append(len(V) - d)
        if invariant:
            assert len(basis(B + [x, y])) == d
            assert len(basis(B + [x & y])) > d
    # Only independent rows of the matrix of output directions are needed.
    for coord in rows([s for x, y, s in G], 46):
        if put(coord_basis, coord)[0]:
            output_masks.append(sum(3 << (2*j) for j in bits(coord)))
    H = rows([v for x, y, s in G for v in (x, y)], N)
    A = rows(B, N)
    equations = []
    for choose in output_masks:
        table = {}
        for w, z in zip(A, H):
            row = sum((w >> skip) << (dim * j) for j in bits(z & choose))
            independent, r = put(table, w, row)
            if not independent:
                equations.append(r)
        assert len(table) == d
    rank = fast_rank(equations, width)
    assert rank <= sum(ranks)
    return dict(basis_dim=d, output_rank=len(output_masks), equations=len(equations),
                columns=width, rank=rank, sum_local_ranks=sum(ranks),
                overlap=sum(ranks) - rank,
                local_ranks=dict(sorted(collections.Counter(ranks).items())))


def bank(folder, words, k):
    path = folder / f"angle_k_{k}.kmb"
    paid, F, G = parse(path, words, k)
    U, D = split(F)
    diff = certify(D, G, False)
    common = certify(U, G, True)
    ok = diff["columns"] == diff["rank"] and common["overlap"] == 0
    return dict(bank=k, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                ccx=paid, terminal=len(G), difference=diff, invariant=common,
                direct_sum_certified=ok)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("--bank", type=int, nargs="+", default=range(15))
    a = p.parse_args()
    self_test()
    words = np.load(a.folder / "submission.npz", allow_pickle=False)["angle_words"]
    assert words.shape == (N, 75) and words.dtype.kind in "ui" and words.max() < 128 and words.min() >= 0
    result = []
    for k in a.bank:
        r = bank(a.folder, words, k)
        result.append(r)
        print(k, r["terminal"], r["direct_sum_certified"], file=sys.stderr, flush=True)
    print(json.dumps(result, indent=2))
