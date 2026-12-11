"""A rank-42 GF(4096) multiplier with quadratic Karatsuba at three CRT places."""

from functools import cache

from residues import gf


def apply(columns, value):
    out = 0
    while value:
        bit = value & -value
        out ^= columns[bit.bit_length() - 1]
        value ^= bit
    return out


def invert_columns(columns):
    size = len(columns)
    rows = [sum(((col >> i) & 1) << j for j, col in enumerate(columns)) | (1 << (size+i))
            for i in range(size)]
    for j in range(size):
        pivot = next((i for i in range(j, size) if rows[i] >> j & 1), None)
        if pivot is None:
            raise ValueError("The coefficient map is singular")
        rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(size):
            if i != j and rows[i] >> j & 1:
                rows[i] ^= rows[j]
    return tuple(sum(((row >> (size+j)) & 1) << i for i, row in enumerate(rows))
                 for j in range(size))


def gf4_multiply(a, b):
    out = 0
    for _ in range(2):
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7
    return out


def forms(columns, width):
    return tuple(sum(((col >> j) & 1) << i for i, col in enumerate(columns))
                 for j in range(width))


def horner(poly, point):
    value = 0
    for coefficient in reversed(poly):
        value = gf4_multiply(value, point) ^ coefficient
    return value


def remainder(poly, constant, linear):
    a = b = 0
    for coefficient in reversed(poly):
        a, b = gf4_multiply(constant, b) ^ coefficient, gf4_multiply(linear, b) ^ a
    return a | (b << 2)


@cache
def multiplication_terms():
    beta = next(x for x in range(2, 4096) if gf.m(x, x) ^ x ^ 1 == 0)
    embedding = (0, 1, beta, beta ^ 1)
    for theta in range(2, 4096):
        powers = [gf.pw(theta, i) for i in range(11)]
        basis = tuple(gf.m(power, x) for power in powers[:6] for x in (1, beta))
        try:
            coordinates = invert_columns(basis)
            break
        except ValueError:
            continue
    else:
        raise ValueError("Could not embed the degree-six field in GF(4096)")

    quadratics = [(d, c) for d in range(1, 4) for c in range(1, 4)
                  if all(gf4_multiply(x, x ^ c) ^ d for x in range(4))][:3]
    if len(quadratics) != 3:
        raise ValueError("Three distinct irreducible quadratic places are needed")

    def evaluation(value, length):
        poly = [(value >> (2*i)) & 3 for i in range(length)]
        scalars = [horner(poly, x) for x in range(4)] + [poly[-1]]
        return sum(x << (2*i) for i, x in enumerate(scalars)) | sum(
            remainder(poly, d, c) << (10+4*i) for i, (d, c) in enumerate(quadratics))

    interpolation = invert_columns(tuple(evaluation(1 << i, 11) for i in range(22)))
    lift = [gf.m(power, value) for power in powers for value in (1, beta)]
    output_columns = tuple(apply(lift, c) for c in interpolation)
    ec = tuple(evaluation(c, 6) for c in coordinates)
    terms = []
    # (u0 v0, u1 v1, (u0+u1)(v0+v1)) reassembled modulo T² + T + 1.
    base = ((1, 3), (2, 1), (3, 2))

    def add_local(offset, left_columns, output):
        for selector, weight in base:
            key = sum(((v & selector).bit_count() & 1) << i for i, v in enumerate(left_columns))
            terms.append((key, key, apply(output_columns, output(weight) << offset)))

    for offset in range(0, 10, 2):
        add_local(offset, [(c >> offset) & 3 for c in ec], lambda value: value)

    for i, (constant, linear) in enumerate(quadratics):
        offset = 10+4*i
        lo = [(c >> offset) & 3 for c in ec]
        hi = [(c >> (offset+2)) & 3 for c in ec]
        add_local(offset, lo, lambda value: value | (value << 2))
        add_local(offset, hi, lambda value: gf4_multiply(constant, value) |
                  (gf4_multiply(linear ^ 1, value) << 2))
        add_local(offset, [a ^ b for a, b in zip(lo, hi, strict=True)], lambda value: value << 2)

    if len(terms) != 42 or any(not a or not b or not c for a, b, c in terms):
        raise ValueError("Invalid GF(4096) product decomposition")
    for a in range(12):
        for b in range(12):
            observed = 0
            for left, right, direction in terms:
                if (left >> a) & (right >> b) & 1:
                    observed ^= direction
            if observed != gf.m(1 << a, 1 << b):
                raise ValueError("Karatsuba interpolation fails on a basis pair")
    return tuple(terms)
