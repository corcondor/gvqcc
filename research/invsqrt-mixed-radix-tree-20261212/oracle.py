"""Build a complete Kickmix InvSqrt phase oracle. Index q0 is the LSB."""

import argparse
import hashlib
import importlib
import json
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import kickmix as km


class Gates:
    def __init__(self):
        self.rows = ['REGISTER r0 "x"'] + [
            f"APPEND_TO_REGISTER q{i} r0" for i in range(22)
        ]
        self.bit = 0

    def x(self, t):
        self.rows.append(f"X q{t}")

    def cx(self, a, t):
        assert a != t
        self.rows.append(f"CX q{a} q{t}")

    def ccx(self, a, b, t):
        assert len({a, b, t}) == 3
        self.rows.append(f"CCX q{a} q{b} q{t}")

    def cswap(self, c, a, b):
        assert len({a, b, c}) == 3
        self.rows.append(f"CSWAP q{c} q{a} q{b}")

    def z(self, t, turns):
        # KMX takes HALF-turns. Round at 2^-78 turns before serialization.
        n = round(Fraction(turns) * (1 << 78)) % (1 << 78)
        if not n:
            return
        if n >= 1 << 77:
            n -= 1 << 78
        with localcontext() as ctx:
            ctx.prec = 110
            angle = format(Decimal(n) / Decimal(1 << 77), "f")
        if "." not in angle:
            angle += ".0"
        self.rows.append(f"Z_POW q{t} {angle}")

    def erase(self, a, b, t):
        self.rows.extend([f"HMR q{t} b{self.bit}", f"CZ q{a} q{b} if b{self.bit}"])
        self.bit += 1

    def mark(self):
        return len(self.rows)

    def undo(self, start, end=None):
        for op in reversed(self.rows[start:end]):
            if op.startswith("Z_POW "):
                continue
            assert op.split()[0] in ("X", "CX", "CCX", "CSWAP", "SWAP"), op
            self.rows.append(op)


def conjunction(g, src, out, work):
    """Toggle out by an AND of all source bits. Scratch comes back clean."""
    if len(src) == 2:
        g.ccx(*src, out)
        return
    if len(src) == 1:
        g.cx(src[0], out)
        return
    start = g.mark()
    if len(src) - 2 <= len(work):
        last = src[0]
        for i, x in enumerate(src[1:-1]):
            g.ccx(last, x, work[i])
            last = work[i]
        a, b = last, src[-1]
    else:
        a, b = work[:2]
        half = len(src) // 2
        conjunction(g, src[:half], a, work[2:])
        conjunction(g, src[half:], b, work[2:])
    end = g.mark()
    g.ccx(a, b, out)
    g.undo(start, end)


def normalize(g):
    # Count leading zero pairs. When active, descending swaps are a
    # left shift because all bits that leave the word are known zero.
    for i in (3, 2, 1, 0):
        n = 2 << i
        f = 22 + i
        src = list(range(22 - n, 22))
        for a in src:
            g.x(a)
        conjunction(g, src, f, list(range(26, 34)))
        for a in src:
            g.x(a)
        for a in range(21 - n, -1, -1):
            g.cswap(f, a, a + n)
    # q21=p. For even original exponents q20 is 1. Move the leading
    # one to q0 via an in-place rotation and remove that known one.
    g.x(21)
    for i in range(20, 0, -1):
        g.cswap(21, i, i - 1)
    g.cx(21, 0)
    g.x(21)


def build(method, dest):
    g = Gates()
    initial = g.mark()
    normalize(g)
    core = g.mark()
    importlib.import_module(method).emit(g)
    body_end = g.mark()
    g.undo(initial, core)
    path = Path(dest)
    path.with_suffix(".kmx").write_text("\n".join(g.rows) + "\n")
    c = km.Circuit.from_file(str(path.with_suffix(".kmx")))
    c.to_file(str(path.with_suffix(".kmb")), format="kmb")
    data = path.with_suffix(".kmb").read_bytes()
    stats = {
        "method": method,
        "sha256": hashlib.sha256(data).hexdigest(),
        "ops": len(c),
        "qubits": c.num_qubits,
        "bytes": len(data),
        "normalization_ops": 2 * (core - initial),
        "core_ops": body_end - core,
        "histogram": Counter(op.split()[0] for op in g.rows),
    }
    print(json.dumps(stats, indent=2))
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "method", choices=("initial", "cubic", "planes", "streamed", "reduced", "fused")
    )
    parser.add_argument("dest", nargs="?", default="rebuilt")
    args = parser.parse_args()
    build(args.method, args.dest)
