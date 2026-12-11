"""Compare two native C45 families and measure the mixed-column ranks on the shared word table."""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from arch import read


def rank(matrix):
    pivots = {}
    for column in matrix.T:
        v = int.from_bytes(np.packbits(column, bitorder="little").tobytes(), "little")
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def frame(words, k, lo):
    addresses = np.arange(len(words))
    hi = [b for b in range(11) if b not in lo]

    def project(bits):
        return sum(((addresses >> bit) & 1) << pos for pos, bit in enumerate(bits))

    x = project(lo)
    y_values, y = np.unique(project(hi), return_inverse=True)
    grid = np.full((8, len(y_values)), -1, dtype=int)
    grid[x, y] = addresses
    full = (grid >= 0).all(axis=0)
    assert (grid[0] >= 0).all() and full[0]
    end = words[:, 5*k:5*k+5]
    start = words[:, 5*k-5:5*k] if k else np.zeros_like(end)
    delta = start ^ end
    output_bits = np.stack([(delta[:, j] >> b) & 1 for j in range(5) for b in range(6)])
    valid_grid = output_bits[:, grid[:, full]]
    mixed = valid_grid[:, 1:] ^ valid_grid[:, :1] ^ valid_grid[:, 1:, :1] ^ valid_grid[:, :1, :1]
    return {"low_bits": lo, "high_columns": len(y_values), "full_columns": int(full.sum()),
            "missing_cells": int((grid < 0).sum()), "full_column_mixed_rank": rank(mixed.reshape(210, -1))}


def bank(path):
    data = path.read_bytes()
    _, _, rows = read(data)
    c = Counter(op & 127 for op, *_ in rows)
    target = Counter("data" if 11 <= wires[-1] < 46 else "other"
                     for op, wires, *_ in rows if op & 127 in (48, 49, 50))
    return {"sha256": hashlib.sha256(data).hexdigest(), "instructions": len(rows),
            "paid": sum(c[i] for i in (48, 49, 50)), "HMR": c[80], "CX": c[33], "CZ": c[32], "Z": c[16],
            "paid_target_11_45": target["data"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("old", type=Path)
    ap.add_argument("new", type=Path)
    args = ap.parse_args()
    with np.load(args.old / "submission.npz") as old, np.load(args.new / "submission.npz") as new:
        assert set(old.files) == set(new.files)
        arrays = {key: {"shape": list(new[key].shape), "unequal": int(np.sum(old[key] != new[key]))} for key in new.files}
        words = new["angle_words"]
        assert arrays["angle_words"]["unequal"] == 0
        banks = []
        for k in range(15):
            path = f"angle_k_{k}.kmb"
            a, b = bank(args.old / path), bank(args.new / path)
            banks.append({"k": k, "old": a, "new": b, "identical": a["sha256"] == b["sha256"]})
        print(json.dumps({"arrays": arrays, "banks": banks, "head_frames": {
            k: [frame(words, k, lo) for lo in ([0,1,2],[4,5,6])] for k in (0,1,5,7,11)}}, indent=2))


if __name__ == "__main__":
    main()
