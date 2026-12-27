"""Attribute gates and the exact verifier cost to disjoint intervals of fused.kmb."""

import json
from collections import Counter
from fractions import Fraction
from math import isclose, log2
from pathlib import Path
from tempfile import TemporaryDirectory

import kickmix as km

from fused import linear, square
from oracle import Gates, normalize
from selectors_inv import A, coefficients, constant, load


def profile():
    root = Path(__file__).resolve().parent
    receipt = json.loads((root / "receipts/fused.full.json").read_text())
    t_rot = (0.56 * log2(1 / receipt["rotation_eps"]) + 5.3) / 4
    g = Gates()
    stages = {}

    def measure(key, func, *args):
        start = g.mark()
        func(*args)
        stats = stages.setdefault(key, Counter())
        for row in g.rows[start:]:
            op = row.split()[0]
            stats["ops"] += 1
            if op in {"CSWAP", "CCX", "CCZ"}:
                stats["paid"] += 1
            if op == "Z_POW":
                u = Fraction(row.split()[2])
                if (2 * u).denominator == 1:
                    continue
                if (4 * u).denominator == 1:
                    stats["T"] += 1
                else:
                    stats["rotation"] += 1

    origin = g.mark()
    measure("normalization", normalize, g)
    body = g.mark()
    for r, (b, w) in enumerate([(27, 3), (19, 2), (13, 2)]):
        addr = A + ((22,) if r == 2 else ())
        values = [coefficients(i, r, b) for i in range(1 << len(addr))]
        prev = [0] * len(values)
        target = list(range(36 - w, 36))
        n = max(values).bit_length()
        for start in range(0, n, w):
            count = min(w, n - start)
            cur = [(x >> start) & ((1 << count) - 1) for x in values]
            measure(
                "selector", load, g, addr, target, [x ^ y for x, y in zip(cur, prev)]
            )
            places = [b - start - i for i in range(count)]
            if r == 0:
                measure("constant", constant, g, target[:count], places)
            elif r == 1:
                measure("linear", linear, g, target[:count], places, 39)
            else:
                measure("quadratic", square, g, target[:count], places, 41)
            prev = cur
        measure("selector", load, g, addr, target, prev)
    measure("normalization", g.undo, origin, body)
    with TemporaryDirectory() as tmp:
        fn = Path(tmp) / "profile.kmb"
        km.Circuit("\n".join(g.rows) + "\n").to_file(str(fn), format="kmb")
        assert fn.read_bytes() == (root / "invsqrt.kmb").read_bytes()
    for s in stages.values():
        s["cost"] = 36 * (s["paid"] + s["rotation"] * t_rot + s["T"] / 4)
    for key, field in (
        ("ops", "num_ops"),
        ("paid", "toffoli_count"),
        ("rotation", "rotation_count"),
        ("T", "t_count"),
        ("cost", "score"),
    ):
        assert isclose(
            sum(s[key] for s in stages.values()),
            receipt[field],
            abs_tol=1e-7,
            rel_tol=0,
        )
    print(json.dumps(stages, indent=2))


if __name__ == "__main__":
    profile()
