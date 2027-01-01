"""Compile KMB data flow into packed, witness-address tests."""
import hashlib
import json
import sys
from pathlib import Path

import kickmix
import numpy as np

BANKS = tuple(range(15))
N = 1219
MASK = (1 << N) - 1


def bitset(values):
    return int.from_bytes(np.packbits(values, bitorder="little"), "little")


def build(folder, words, k, out):
    path = folder / f"angle_k_{k}.kmb"
    circuit = kickmix.Circuit.from_file(str(path))
    new = words[:, 5*k:5*k+5]
    old = words[:, 5*k-5:5*k] if k else np.zeros_like(new)
    address = np.arange(N)
    initial = [bitset((address >> j) & 1) for j in range(11)]
    initial += [bitset((old[:, j//7] >> (j % 7)) & 1) for j in range(35)]
    expected = [bitset((new[:, j//7] >> (j % 7)) & 1) for j in range(35)]
    q = initial + [0] * 82
    formal = [0] * 128
    controls = []
    used = 0
    ops = []
    for line in str(circuit).splitlines():
        op, *args = line.split()
        if op in ("APPEND_TO_REGISTER", "REGISTER", "Z", "CZ", "NEG"):
            continue
        assert "if" not in args
        a = int(args[0][1:])
        if op == "HMR":
            q[a] = formal[a] = 0
            ops.append((3, a, 0, 0))
        elif op == "X":
            q[a] ^= MASK
            ops.append((0, a, 0, 0))
        elif op == "CX":
            t = int(args[1][1:])
            q[t] ^= q[a]
            formal[t] ^= formal[a]
            ops.append((1, t, a, 0))
        else:
            assert op == "CCX"
            b, t = (int(x[1:]) for x in args[1:])
            used |= formal[a] | formal[b]
            formal[t] ^= 1 << len(controls)
            controls.append(q[a] & q[b])
            q[t] ^= controls[-1]
            ops.append((2, t, a, b))
    assert q[:46] == initial[:11] + expected and not any(q[46:])
    prefix = [i for i in range(len(controls)) if (used >> i) & 1]
    terminal = [i for i in range(len(controls)) if not ((used >> i) & 1)]
    order = prefix + terminal
    n = len(prefix)
    controls = [controls[i] for i in order]
    print(k, n, len(controls), len(ops), file=out)
    print(*(order.index(i) for i in range(len(order))), file=out)
    for op in ops:
        print(*op, file=out)
    # A 76 by 16 complete bipartite address grid, packed in groups of four rows.
    for value in initial + expected:
        print(*[(value >> (64*j)) & ((1 << 64)-1) for j in range(19)], file=out)
    selected = []
    for gate, truth in enumerate(controls[:n]):
        rows = [i for i in range(N) if (truth >> i) & 1]
        rng = np.random.default_rng(32213 + 100*k + gate)
        subset = rng.permutation(rows)[:16].tolist()
        assert len(subset) >= 7
        selected.append(subset)
        print(len(subset), file=out)
        for value in initial + expected:
            v = sum(15 << (4*i) for i, row in enumerate(subset) if (value >> row) & 1)
            print(v, file=out)
    return dict(bank=k, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                prefix=n, terminal=len(controls)-n, prefix_indices=prefix, witnesses=selected)


def main():
    folder = Path(sys.argv[1])
    path = folder / "submission.npz"
    words = np.load(path)["angle_words"]
    banks = tuple(map(int, sys.argv[3:])) or BANKS
    with Path(sys.argv[2]).open("w") as out:
        print(len(banks), file=out)
        records = [build(folder, words, k, out) for k in banks]
    print(json.dumps(dict(npz_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                          banks=records), separators=(",", ":")))


if __name__ == "__main__":
    main()
