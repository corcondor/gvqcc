"""Exhaustive logical Bank 5 check on all valid addresses. No scheduling claims."""

import argparse
import json
import struct
from hashlib import sha256
from pathlib import Path
from functools import reduce
from operator import xor
import numpy as np

N = 1219
F = (1 << N) - 1


def bits(mask):
    while mask:
        v = mask & -mask
        yield v.bit_length() - 1
        mask ^= v


def linear(rows, mask):
    assert 0 <= mask < 1 << len(rows)
    return reduce(xor, (rows[i] for i in bits(mask)), 0)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length()
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return len(pivots)


def pack(values):
    return int.from_bytes(np.packbits(values, bitorder="little"), "little")


def prefix(kmb, addr, words):
    # Read only the affine gates and products up to the first 81 CCX.
    p = 16 + struct.calcsize("<4I9Q")
    columns = {}
    while p < len(kmb):
        kind, size = struct.unpack_from("<QQ", kmb, p)
        p += 16
        columns[kind] = kmb[p : p + size]
        p += size
    pos = {i: iter(struct.iter_unpack("<I", columns[i])) for i in range(2, 8)}
    q = addr + words + [0] * 82
    tags = [words[7 * i + 5] ^ words[7 * i + 6] for i in range(5)]
    rows = [F] + addr + tags
    for op in columns[1]:
        if op == 17:
            q[next(pos[7])[0]] ^= F
        elif op == 33:
            q[next(pos[6])[0]] ^= q[next(pos[5])[0]]
        elif op == 49:
            a, b, c = [next(pos[j])[0] for j in (2, 3, 4)]
            assert rank(rows + [q[a], q[b]]) == len(rows)
            rows.append(q[a] & q[b])
            q[c] ^= rows[-1]
            if len(rows) == 98:
                return rows
        else:
            raise ValueError(("unexpected prefix opcode", op))
    raise ValueError("truncated prefix")


def check(root):
    witness = Path(__file__).with_name("extension.json")
    data = json.loads(witness.read_text())
    kmb = root / "angle_k_5.kmb"
    npz = root / "submission.npz"
    for file in (kmb, npz, witness):
        print(file.name, sha256(file.read_bytes()).hexdigest())
    words = np.load(npz)["angle_words"]
    assert words.shape[0] == N
    addr = [pack((np.arange(N) >> i) & 1) for i in range(11)]

    def bank(k):
        return [pack((words[:, 5 * k + i // 7] >> (i % 7)) & 1) for i in range(35)]

    rows = prefix(kmb.read_bytes(), addr, bank(4))
    assert len(data["pairs"]) == 53 and len(data["tail"]) == 94
    for a, b in data["pairs"]:
        rows.append(linear(rows, a) & linear(rows, b))
    assert len(rows) == rank(rows) == 151
    delta = [linear(rows, u) for u in data["affine"]]
    assert len(delta) == 30
    controls = []
    for i, (a, b, mask) in enumerate(data["tail"]):
        assert 0 < mask < 1 << 30
        if i < 28:
            assert (a | b) < 1 << 98
        controls.extend([a, b])
        t = linear(rows, a) & linear(rows, b)
        for j in bits(mask):
            delta[j] ^= t
    for start, end in ((4, 5), (5, 4)):
        q = bank(start)
        for j, v in enumerate(delta):
            q[7 * (j // 6) + j % 6] ^= v
        for i in range(5):
            q[7 * i + 6] ^= delta[6 * i + 5]
        assert q == bank(end)
        print(f"Bank {start} -> {end}: {N} addresses x 35 bits matched")
    early = [1 << j for j in range(98)]
    overlaps = []
    for j in range(56, len(controls), 2):
        p = early + controls[56 : j + 2]
        s = early[:17] + controls[j:]
        overlaps.append(rank(p) + rank(s) - rank(p + s))
    print("81 + 53 + 94 = 228 products. First 28 tail products in prefix span.")
    print("Peak control intersection rank", max(overlaps))
    print("Logical witness only. The full basis with outputs requires 180Q.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dfthcsos", type=Path)
    check(parser.parse_args().dfthcsos)
