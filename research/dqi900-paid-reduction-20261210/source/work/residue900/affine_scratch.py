"""Prove unused clean ancillas by exact affine relations on local physical wires."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from body_read import read_body


class ValueTrace:
    """Each new atom stands for a Boolean expression, and XORs are kept exact."""

    def __init__(self, width):
        self.next = width + 1
        self.q = [1 << k for k in range(1, self.next)]
        self.stack = []
        self.products = {}

    def independent(self):
        word = 1 << self.next
        self.next += 1
        return word

    def product(self, a, b):
        if not a or not b or a ^ b == 1:
            return 0
        if a == 1 or a == b:
            return b
        if b == 1:
            return a
        key = (min(a, b), max(a, b))
        if key not in self.products:
            self.products[key] = self.independent()
        return self.products[key]

    def write(self, q, value, conditional):
        if conditional and value != self.q[q]:
            value = self.independent()
        self.q[q] = value

    def step(self, row):
        raw, a, b, t, _, _ = row
        op, cond = raw & 127, raw >= 128
        q = self.q
        if op == 1:
            if cond:
                self.stack.append(q.copy())
            elif self.stack:
                inactive = self.stack.pop()
                self.q = [x if x == y else self.independent() for x, y in zip(q, inactive)]
            else:
                self.q = [self.independent() for _ in q]
        elif op == 17:
            self.write(a, q[a] ^ 1, cond)
        elif op in (18, 80):
            self.write(a, 0, cond)
        elif op == 33:
            self.write(b, q[a] ^ q[b], cond)
        elif op == 34:
            left, right = q[a], q[b]
            self.write(a, right, cond)
            self.write(b, left, cond)
        elif op == 49:
            self.write(t, q[t] ^ self.product(q[a], q[b]), cond)
        elif op == 50:
            difference = self.product(q[a], q[b] ^ q[t])
            self.write(b, q[b] ^ difference, cond)
            self.write(t, q[t] ^ difference, cond)
        elif op not in (0, 16, 32, 48, 64, 65, 66):
            raise ValueError(f"unexpected opcode {op}")

    def zeroing(self, pinned):
        width = len(self.q)
        pivots = {0: (1, 1 << width)}
        extra = []
        for i in sorted(range(width), key=lambda j: (j not in pinned, j)):
            vector, read = self.q[i], 1 << i
            while vector:
                high = vector.bit_length() - 1
                if high not in pivots:
                    pivots[high] = vector, read
                    break
                a, b = pivots[high]
                vector, read = vector ^ a, read ^ b
            if not vector and i not in pinned:
                extra.append(dict(target=i, x=bool(read >> width),
                                  controls=[j for j in range(width) if j != i and (read >> j) & 1]))
        return extra


def prove(args):
    sys.path.insert(0, str(args.source.resolve()))
    import compact_charts
    from audit_basis import Tape
    from phase_projection import read_rows

    bank, _ = read_body(args.parent)
    t = Tape.__new__(Tape)
    t.ops = np.frombuffer(bank[0], np.uint8)
    t.operands = {i: np.frombuffer(raw, '<u4') for i, raw in enumerate(bank[1:], 2)}
    cuts = json.loads(args.layout.read_text(encoding="utf-8"))["cuts"]
    spans = [(max(0, cut["first"] - args.lookback), cut["first"]) for cut in cuts]
    marks = t.geometry(n for span in spans for n in span)
    rows = []
    for (left, right), cut in zip(spans, cuts, strict=True):
        trace = ValueTrace(900)
        for row in read_rows(t, left, right, marks):
            trace.step(row)
        pinned = set(cut["controls"]) | set(cut["quantum_work"])
        extra = trace.zeroing(pinned)
        rows.append(dict(pc=right, trace_start=left, extra=extra))
        print(right, [(r["target"], len(r["controls"]), r["x"]) for r in extra], flush=True)
    args.out.write_text(json.dumps(rows, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "parent", "layout", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--lookback", default=120000, type=int)
    prove(parser.parse_args())
