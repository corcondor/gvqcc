"""Read the serialized KMB, propagate affine masks, and test exact angles by FWHT.
Kickmix is used to decode the input only. No simulator, coefficient table or fit.
"""

import json
import math
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import kickmix as km
import numpy as np

from bound import MAX_X, U, fwht, ref

CHART = 1 << 16
BASE = 1 << 21


def read_angles(file):
    c = km.Circuit.from_file(str(file), format="kmb")
    assert c.num_qubits == 22
    lines = iter(str(c).splitlines())
    for q in range(22):
        assert next(lines) == f"APPEND_TO_REGISTER q{q} r0"
    assert next(lines) == 'REGISTER r0 "x"'
    masks = [1 << i for i in range(22)]
    angles = Counter()
    count = Counter()
    for line in lines:
        op, a, b = line.split()
        i = int(a[1:])
        assert 0 <= i < 22 and a[0] == "q"
        if op == "CX":
            j = int(b[1:])
            assert b[0] == "q" and i != j and 0 <= j < 22
            masks[j] ^= masks[i]
            count["cx"] += 1
        elif op == "Z_POW":
            theta = Fraction(b)
            kind = (
                "clifford"
                if (theta * 2).denominator == 1
                else ("T" if (theta * 4).denominator == 1 else "rotation")
            )
            count[kind] += 1
            half = theta * (1 << 62)
            if half.denominator != 1:
                raise ValueError("input outside the supported dyadic phase lattice")
            angles[masks[i]] += int(half) % U
        else:
            raise ValueError(line)
    assert masks == [1 << i for i in range(22)]
    assert sum(count.values()) == len(c)
    phases = np.zeros(1 << 22, dtype=np.uint64)
    phases[0] = sum(angles.values()) % U
    for m, a in angles.items():
        phases[m] = -a % U
    # All chart domains have q21=1. Collapse the conjugate high half
    # with a minus sign. This includes the single constant Walsh mode.
    projected = phases[:BASE] - phases[BASE:]
    support = np.flatnonzero(projected).tolist()
    split = Counter(str(m >> 16) for m in support)
    fwht(phases)
    return phases, dict(count), dict(split), len(c)


def audit(file, first, count):
    start = BASE + first * CHART
    end = start + count * CHART
    assert BASE <= start < end <= MAX_X + 1
    y, stats, split, ops = read_angles(file)
    blocks = []
    worst = (0, 1, 0)
    for j in range(first, first + count):
        a = BASE + j * CHART
        ref_phase, tol = ref(a, a + CHART)
        delta = y[a : a + CHART] - ref_phase
        err = np.minimum(delta, np.uint64(0) - delta)
        fail = int(np.sum(err > tol))
        margin = tol.astype(np.int64) - err.astype(np.int64)
        im = int(np.argmin(margin))
        top = (0, 1, a)
        for x, (e, t) in enumerate(zip(err.tolist(), tol.tolist()), a):
            if e * top[1] > t * top[0]:
                top = e, t, x
        if top[0] * worst[1] > top[1] * worst[0]:
            worst = top
        blocks.append(
            {
                "chart": j,
                "start": a,
                "end": a + CHART - 1,
                "failures": fail,
                "min_margin_2m64": int(margin[im]),
                "min_margin_x": a + im,
                "worst_x": top[2],
                "worst_error_over_tol": top[0] / top[1],
            }
        )
    minimum = min(row["min_margin_2m64"] for row in blocks)
    nrot = stats.get("rotation", 0)
    eps = math.pi * minimum / U / nrot if nrot and minimum > 0 else None
    cost = (
        22 * (stats.get("T", 0) + nrot * (0.56 * math.log2(1 / eps) + 5.3)) / 4
        if eps
        else None
    )
    return {
        "sha256": sha256(file.read_bytes()).hexdigest(),
        "domain": [start, end - 1],
        "inputs": end - start,
        "chart_results": blocks,
        "qubits": 22,
        "paid": 0,
        "operations": ops,
        "gate_counts": stats,
        "support_by_upper_mask": split,
        "all_cube_input_restored": True,
        "failures": sum(r["failures"] for r in blocks),
        "worst_x": worst[2],
        "worst_error_over_tol": worst[0] / worst[1],
        "min_margin_2m64": minimum,
        "rotation_eps": eps,
        "estimated_chart_cost": cost,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--first", type=int, default=0)
    parser.add_argument("--count", type=int, default=6)
    args = parser.parse_args()
    result = audit(args.file, args.first, args.count)
    print(json.dumps(result, indent=2))
    if result["min_margin_2m64"] <= 0:
        raise SystemExit(1)
