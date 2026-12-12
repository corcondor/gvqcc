"""Generate 127 directional derivatives. Check every reported 5-product certificate."""
import sys
from pathlib import Path

F = 0x5fa07e85e85e0785e1e1e1871c719ccc
ONE = (1 << 64) - 1
VAR = [sum(((x >> i) & 1) << x for x in range(64)) for i in range(6)]


def split(d):
    pivot = 1 << (d.bit_length() - 1)
    reps = [(x % pivot) + 2 * (x // pivot) * pivot for x in range(64)]
    f = sum(((F >> x) & 1) << i for i, x in enumerate(reps))
    return f, f ^ sum(((F >> (x ^ d)) & 1) << i for i, x in enumerate(reps))


def span(v):
    table = [0]
    for x in v:
        table += [x ^ t for t in table]
    return table


def factors(g, values):
    # Actual factors, including constant offsets, in the current linear space.
    for i, a in enumerate(values):
        if (a & g) != g:
            continue
        for j, b in enumerate(values):
            if a & b == g:
                return i, j
    raise ValueError("No factorization for reported product")


def check(line):
    d, *gates = map(int, line.split())
    assert 0 < d < 128 and len(gates) == 5
    target, diff = split(d)
    signals = VAR + [ONE]
    witness = []
    for g in gates:
        values = span(signals)
        assert g not in values
        i, j = factors(g, values)
        assert values[i] & values[j] == g
        witness.append((i, j))
        signals.append(g)
    coeff = span(signals).index(diff)
    # Necessary linear-span filter. Does not imply 2 residual products suffice.
    basis = {}
    for a in signals:
        for b in signals:
            w = a & b
            while w and w.bit_length() in basis:
                w ^= basis[w.bit_length()]
            if w:
                basis[w.bit_length()] = w
    while target:
        target ^= basis[target.bit_length()]
    print(d, *witness, coeff)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(*(split(d)[1] for d in range(1, 128)))
    else:
        for line in Path(sys.argv[1]).read_text().splitlines():
            check(line)
