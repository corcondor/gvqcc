"""Recover and synthesize packed polynomial multiplication in the 900Q tape."""

from dataclasses import dataclass
from functools import reduce
from operator import xor

from half_bezout_karatsuba import bits


def parity_sum(vectors, selector):
    return reduce(xor, (vectors[i] for i in bits(selector)), 0)


@dataclass
class Basis:
    vectors: list
    pivots: dict

    def __init__(self):
        self.vectors = []
        self.pivots = {}

    def reduce(self, word):
        coordinates = 0
        for high, (remainder, coefficients) in self.pivots.items():
            if word >> high & 1:
                word ^= remainder
                coordinates ^= coefficients
        return word, coordinates

    def add(self, word):
        tail, coordinates = self.reduce(word)
        if tail:
            index = len(self.vectors)
            self.vectors.append(word)
            self.pivots[tail.bit_length() - 1] = tail, coordinates ^ (1 << index)

    def coordinates(self, word):
        remainder, coordinates = self.reduce(word)
        if remainder:
            raise ValueError("Vector outside span")
        return coordinates


def dual_vectors(basis):
    """Physical basis vectors on which independent bit forms restrict to I."""
    matrix = [[word, 1 << j] for j, word in enumerate(basis)]
    columns = []
    for j in range(len(matrix)):
        pivot = next(bits(matrix[j][0]), None)
        if pivot is None:
            raise ValueError("Dependent forms")
        columns.append(pivot)
        for i, row in enumerate(matrix):
            if i != j and row[0] >> pivot & 1:
                row[0] ^= matrix[j][0]
                row[1] ^= matrix[j][1]
    return tuple(
        sum(1 << pivot for pivot, (_, form) in zip(columns, matrix, strict=True) if form >> i & 1)
        for i in range(len(matrix))
    )


@dataclass
class Tensor:
    terms: tuple
    frames: tuple
    factors: tuple
    linear: list

    def value(self, left, right):
        return reduce(xor, (value for a, b, value in self.terms
                           if (left & a).bit_count() & (right & b).bit_count() & 1), 0)

    def lift(self, terms):
        left, right, result = (b.vectors for b in self.factors)
        return tuple((parity_sum(left, a), parity_sum(right, b), parity_sum(result, w))
                     for a, b, w in terms)


def parse(rows, width=900):
    """Extract the complete quadratic map on a CNOT/CCX window."""
    frame = [1 << i for i in range(width)]
    dirty = [False] * width
    controls = []
    for op, a, b, t, _, _ in rows:
        if op == 33:
            frame[b] ^= frame[a]
            dirty[b] |= dirty[a]
        elif op == 34:
            frame[a], frame[b] = frame[b], frame[a]
            dirty[a], dirty[b] = dirty[b], dirty[a]
        elif op == 49:
            if dirty[a] or dirty[b] or len({a,b,t}) != 3:
                raise ValueError("A product feeds another nonlinear control")
            controls.append((frame[a], frame[b]))
            dirty[t] = True
        else:
            raise ValueError(f"Unexpected instruction in polynomial product: {op}")

    effects = [1 << i for i in range(width)]
    outputs = []
    for op, a, b, t, _, _ in reversed(rows):
        if op == 33:
            effects[a] ^= effects[b]
        elif op == 34:
            effects[a], effects[b] = effects[b], effects[a]
        else:
            outputs.append(effects[t])
    physical = tuple((a, b, w) for (a, b), w in zip(controls, reversed(outputs), strict=True))
    spans = tuple(Basis() for _ in range(3))
    for term in physical:
        for basis, word in zip(spans, term, strict=True):
            basis.add(word)
    coords = tuple(tuple(b.coordinates(w) for b, w in zip(spans, row, strict=True))
                   for row in physical)
    return Tensor(coords, physical, spans, frame)


def rank(operators):
    result = Basis()
    for column in operators:
        result.add(column)
    return len(result.vectors)


def summarize(tensor):
    sizes = tuple(len(b.vectors) for b in tensor.factors)
    support = tuple(reduce(lambda a, b: a | b, basis.vectors, 0) for basis in tensor.factors)
    return dict(rank_terms=len(tensor.terms), sizes=sizes, support=[list(bits(s)) for s in support],
                left_unit_trials=[rank(tensor.value(1 << j, 1 << k) for k in range(sizes[1]))
                                  for j in range(min(8, sizes[0]))],
                right_unit_trials=[rank(tensor.value(1 << k, 1 << j) for k in range(sizes[0]))
                                   for j in range(min(8, sizes[1]))])


def physical_value(tensor, left, right):
    a, b, c = (basis.vectors for basis in tensor.factors)
    l = sum(((form & left).bit_count() & 1) << i for i, form in enumerate(a))
    r = sum(((form & right).bit_count() & 1) << i for i, form in enumerate(b))
    return parity_sum(c, tensor.value(l, r))


def probe_word_product(tensor):
    """Check the binary basis convention of a complete four-word product."""
    from residues import gf
    support = [list(bits(reduce(lambda a, b: a | b, forms.vectors, 0))) for forms in tensor.factors[:2]]
    if any(len(s) != 48 for s in support):
        return {}
    rect = []
    for i in range(4):
        row = []
        for j in range(4):
            a, b = support[0][12*i:12*i+12], support[1][12*j:12*j+12]
            value = tuple(physical_value(tensor, 1 << a[0], 1 << q) for q in b)
            agreement = sum(
                physical_value(tensor, 1 << x, 1 << y) == parity_sum(value, gf.m(1 << k, 1 << l))
                for k, x in enumerate(a) for l, y in enumerate(b)
            )
            row.append(dict(rank=rank(value), basis_matches=agreement, base_pattern=hex(value[0])))
        rect.append(row)
    return dict(blocks=rect)


def word_geometry(tensor):
    a = tuple(range(48))
    b = tuple(range(48, 96))
    c = (*range(121, 169), *range(96, 108))
    matrices = tuple(tuple(tuple(physical_value(tensor, 1 << (12*i), 1 << (48+12*j+l))
                                 for l in range(12)) for j in range(4)) for i in range(4))
    base = Basis()
    for v in matrices[0][0]:
        base.add(v)
    reduction = base.coordinates(physical_value(tensor, 1 << 11, 1 << 49))
    modulus = reduction | 4096
    return modulus, a, b, c, matrices


def audit(body, windows):
    import mmap
    from pathlib import Path
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fda-paid"))
    from audit_basis import Tape
    from phase_projection import read_rows

    with body.open("rb") as handle:
        storage = mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ)
        source = Tape(storage, len(storage))
        geometry = source.geometry([p for interval in windows for p in interval])
        for a, b in windows:
            yield a, b, parse(list(read_rows(source, a, b, geometry)))


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("body", type=Path)
    parser.add_argument("boundaries", type=int, nargs="+")
    parser.add_argument("--words", action="store_true")
    args = parser.parse_args()
    for a, b, tensor in audit(args.body, list(zip(args.boundaries[::2], args.boundaries[1::2], strict=True))):
        print(json.dumps(dict(begin=a, end=b, **(probe_word_product(tensor) if args.words else summarize(tensor)))), flush=True)
