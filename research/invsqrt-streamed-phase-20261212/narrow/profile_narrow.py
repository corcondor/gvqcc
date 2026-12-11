"""Price disjoint sections from the same gate tape and the same synthesis epsilon."""

import json
from contextlib import ExitStack
from fractions import Fraction
from math import isclose, log2
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import kickmix as km

import narrow as slim

root = Path(__file__).resolve().parent


def main():
    receipt = json.loads((root / "receipts/one.json").read_text())
    gates = slim.Gates()
    sections = {}

    def wrap(name):
        original = getattr(slim, name)

        def logged(g, *args):
            mark = g.mark()
            original(g, *args)
            sections.setdefault(name, []).extend(g.rows[mark:])

        return logged

    with ExitStack() as stack:
        for name in (
            "normalize",
            "load",
            "linear",
            "first_shift",
            "ternary",
            "constant",
            "square",
        ):
            stack.enter_context(patch.object(slim, name, wrap(name)))
        slim.normalize(gates)
        slim.emit(
            gates,
            json.loads((root / "coefficients.json").read_text()),
            (30, 18, 10),
            (38, 40),
            40,
        )
        slim.normalize(gates, True)
    with TemporaryDirectory() as d:
        file = Path(d) / "test.kmb"
        km.Circuit("\n".join(gates.rows) + "\n").to_file(str(file), format="kmb")
        assert file.read_bytes() == (root / "invsqrt.kmb").read_bytes()
    cost_rotation = (0.56 * log2(1 / receipt["rotation_eps"]) + 5.3) / 4
    result = {}
    for name, chunk in sections.items():
        paid = t = rotation = 0
        for row in chunk:
            fields = row.split()
            paid += fields[0] in ("CCX", "CSWAP", "CCZ")
            if fields[0] == "Z_POW":
                x = Fraction(fields[2])
                if (2 * x).denominator == 1:
                    continue
                if (4 * x).denominator == 1:
                    t += 1
                else:
                    rotation += 1
        result[name] = {
            "ops": len(chunk),
            "paid": paid,
            "T": t,
            "rotation": rotation,
            "cost": 34 * (paid + t / 4 + cost_rotation * rotation),
        }
    for key, field in (
        ("ops", "num_ops"),
        ("paid", "toffoli_count"),
        ("rotation", "rotation_count"),
        ("T", "t_count"),
        ("cost", "score"),
    ):
        assert isclose(
            sum(s[key] for s in result.values()),
            receipt[field],
            abs_tol=1e-7,
            rel_tol=0,
        )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
