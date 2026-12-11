"""Independent odd-slice proof check with Python integers, no modular butterflies."""

import json
from math import isqrt
from pathlib import Path


def verify():
    ref = json.loads(Path("bounds.json").read_text())["odd"]
    # Build unwrapped 64-bit target values and the full tolerance sum.
    N = 2**20
    unit = 2**64
    vector = []
    budget = N
    for x in range(1, 2 * N, 2):
        r = isqrt(2**130 // x)
        vector.append((r + 1) // 2)
        budget += r // 2**25
    # Repeated even/odd reductions. Each sum and difference is unbounded.
    h = N // 2
    while h:
        for first in range(0, N, 2 * h):
            for i in range(first, first + h):
                u = vector[i]
                v = vector[i + h]
                vector[i] = u + v
                vector[i + h] = u - v
        h //= 2
    best, mask = min((min(v % unit, (-v) % unit), i) for i, v in enumerate(vector) if i)
    assert (best, mask, budget) == (
        ref["min_distance"],
        ref["minimum_mask"],
        ref["l1_error_budget"],
    )
    assert best > budget and ref["rotation_floor"] == N - 1
    print(
        f"All {N - 1:,} nonconstant masks required. Smallest gap {best - budget:,} ticks at mask {mask}."
    )


if __name__ == "__main__":
    verify()
