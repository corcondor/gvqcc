"""Karatsuba over the packed two-term jet of the physical Forney map."""

from functools import cache

from polynomial_karatsuba import Basis, bits, parity_sum, physical_value, word_geometry


@cache
def multiply(a, b, modulus):
    degree = modulus.bit_length() - 1
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a >> degree:
            a ^= modulus
    return result


def power(a, n, product):
    answer = 1
    while n:
        if n & 1:
            answer = product(answer, a)
        a = product(a, a)
        n >>= 1
    return answer


@cache
def convolution4():
    """Nine binary products for GF(16), by two levels of Karatsuba."""
    def recurse(n):
        if n == 1:
            return [(1, 1)]
        half = n // 2
        rows = []
        for form, weight in recurse(half):
            rows.extend(((form, weight ^ (weight << half)),
                         (form << half, (weight << half) ^ (weight << n)),
                         (form ^ (form << half), weight << half)))
        return rows

    def reduce_word(w):
        while w >> 4:
            w ^= 0x13 << (w.bit_length() - 5)
        return w

    result = tuple((a, reduce_word(w)) for a, w in recurse(4))
    for i in range(4):
        for j in range(4):
            actual = 0
            for term, value in result:
                if term >> i & term >> j & 1:
                    actual ^= value
            if actual != multiply(1 << i, 1 << j, 0x13):
                raise ValueError("GF(16) Karatsuba coefficients differ")
    return result


def polynomials_at(points, multiply_small):
    count = len(points)
    result = []
    for x in points:
        coefficients, value = [1], 1
        for other in points:
            if x == other:
                continue
            updated = [0] * (len(coefficients) + 1)
            for i, c in enumerate(coefficients):
                updated[i] ^= multiply_small(c, other)
                updated[i + 1] ^= c
            coefficients = updated
            value = multiply_small(value, x ^ other)
        inverse = power(value, 14, multiply_small)
        result.append(tuple(multiply_small(c, inverse) for c in coefficients))
    if any(len(row) != count for row in result):
        raise ValueError("Invalid interpolation geometry")
    return result


@cache
def product24(modulus, delta):
    def small(a, b):
        return multiply(a, b, 0x13)

    def base(a, b):
        return multiply(a, b, modulus)

    def product(a, b):
        a0, a1 = a & 4095, a >> 12
        b0, b1 = b & 4095, b >> 12
        aa = base(a0, b0)
        bb = base(a1, b1)
        return (aa ^ base(bb, delta)) | ((base(a0 ^ a1, b0 ^ b1) ^ aa) << 12)

    beta = next(b for b in range(2, 4096) if power(b, 4, base) ^ b ^ 1 == 0)
    beta_powers = [power(beta, j, base) for j in range(4)]

    def embed(a):
        return parity_sum(beta_powers, a)

    for alpha in range(4096, 8192):
        basis = Basis()
        for i in range(6):
            for j in range(4):
                basis.add(product(beta_powers[j], power(alpha, i, product)))
        if len(basis.vectors) == 24:
            break
    else:
        raise ValueError("No six-term basis for the physical quadratic extension")

    coordinates = [basis.coordinates(1 << j) for j in range(24)]
    powers = [power(alpha, i, product) for i in range(11)]
    tensor = []
    for x, lagrange in enumerate(polynomials_at(range(11), small)):
        values = [power(x, i, small) for i in range(6)]

        def evaluate(a):
            answer = 0
            for i, v in enumerate(values):
                answer ^= small((a >> (4*i)) & 15, v)
            return answer

        columns = tuple(evaluate(a) for a in coordinates)
        interpolation = 0
        for c, p in zip(lagrange, powers, strict=True):
            interpolation ^= product(embed(c), p)
        for mask, weight in convolution4():
            form = sum(((mask & column).bit_count() & 1) << j for j, column in enumerate(columns))
            tensor.append((form, product(interpolation, embed(weight))))
    for i in range(24):
        for j in range(24):
            value = 0
            for mask, weight in tensor:
                if mask >> i & mask >> j & 1:
                    value ^= weight
            if value != product(1 << i, 1 << j):
                raise ValueError("Quadratic extension product differs from its reference")
    return tuple(tensor)


def jet_terms(tensor):
    """Return the exact projected 0th, 1st and 2nd jet coefficients."""
    modulus, left, right, output, matrices = word_geometry(tensor)
    delta = sum(((matrices[1][1][0] >> q) & 1) << j for j, q in enumerate(output[:12]))
    multiply24 = product24(modulus, delta)
    spill = (*matrices[2][2], *matrices[2][3])
    terms = []
    for form, word in multiply24:
        result0 = sum(1 << output[i] for i in bits(word))
        result1 = sum(1 << output[24+i] for i in bits(word))
        result2 = parity_sum(spill, word)
        for mask, value in ((form, result0 ^ result1),
                            (form ^ (form << 24), result1),
                            (form << 24, result1 ^ result2)):
            terms.append((sum(1 << left[i] for i in bits(mask)),
                          sum(1 << right[i] for i in bits(mask)), value))
    certify(tensor, terms, left, right)
    return tuple(terms), dict(modulus=modulus, delta=delta, input_bits=48, output_bits=60,
                              basis_checks=48*48)


def certify(tensor, terms, left, right):
    for a in left:
        for b in right:
            oracle = physical_value(tensor, 1 << a, 1 << b)
            actual = 0
            for row, col, value in terms:
                if row >> a & col >> b & 1:
                    actual ^= value
            if actual != oracle:
                raise ValueError(f"Packed Karatsuba map differs on basis pair {a}, {b}")
