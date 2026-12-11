"""In-place characteristic-two Padé quotient packing and independent fixtures."""
from functools import reduce
from operator import xor
from random import Random

BITS, SIZE, ORDER, MODULUS = 12, 4096, 4095, 0x1053


def polynomial_product(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & SIZE:
            a ^= MODULUS
    return result


EXP = [1]
for _ in range(ORDER - 1):
    EXP.append(polynomial_product(EXP[-1], 2))
assert len(set(EXP)) == ORDER
LOG = [0] * SIZE
for exponent, element in enumerate(EXP):
    LOG[element] = exponent
EXP *= 2


def mul(a, b):
    return EXP[LOG[a] + LOG[b]] if a and b else 0


def power(a, k):
    return EXP[(LOG[a] * k) % ORDER] if a else int(k == 0)


def parity_dot(a, b):
    return (a & b).bit_count() & 1


def xor_all(values):
    return reduce(xor, values, 0)


def grow(values, x):
    return [mul(values[0], x)] + [
        values[j - 1] ^ mul(values[j], x) for j in range(1, len(values))
    ] + [values[-1]]


def locator(points):
    result = [1]
    for x in points:
        result = grow(result, x)
    return result


def evaluate(poly, x):
    result = 0
    for value in reversed(poly):
        result = mul(result, x) ^ value
    return result


def fermat_strides(length):
    """The product of (1+stride) is 2**(2**k)-1 at k factors."""
    stride = 2
    while stride < length:
        yield stride
        stride *= stride


def reciprocal(block):
    """a[0] survives. Replace block by a[0]**2 / block modulo Y**len(block)."""
    lead = block[0]
    assert lead
    inv = power(lead, -1)
    for i in range(1, len(block)):
        block[i] = mul(block[i], inv)
    for stride in fermat_strides(len(block)):
        for i in range(len(block) - 1, 0, -1):
            update = 0
            for h in range(1, i // stride + 1):
                left = 1 if i == stride * h else block[i - stride * h]
                update ^= mul(left, power(block[h], stride))
            block[i] ^= update
    for i in range(1, len(block)):
        block[i] = mul(block[i], lead)
    return block


def first_block(words):
    """Totalized first quotient. The zero-prefix branch is the identity."""
    n = len(words) // 2
    d = next((i + 1 for i in range(n) if words[i]), 0)
    output = list(words)
    if d:
        output[d - 1:] = reciprocal(output[d - 1:])
    return output, d


def pack(words):
    """Overwrite the active prefix with its rational continued fraction.

    Every record lies in the original data bank, in newest-first order.
    A record has d coefficients, a nonzero lead, then d-1 zeros.
    """
    data = list(words)
    budget = len(words) // 2
    profile = []
    while budget:
        updated, d = first_block(data[:2 * budget])
        if not d:
            if any(updated):
                raise ValueError("nonzero tail beyond the bounded-distance contract")
            break
        record = updated[:2 * d]
        data[:2 * budget] = updated[2 * d:] + record[::-1]
        budget -= d
        profile.append(d)
    return data, budget, len(profile), tuple(profile)


def records(data, budget, count):
    """Read the stored quotient records from the end, earliest first."""
    end = len(data)
    for _ in range(count):
        pivot = end - 1
        while not data[pivot]:
            pivot -= 1
        d = end - pivot
        assert end - 2 * d >= 2 * budget
        yield tuple(data[end - 2 * d:end][::-1]), d
        end -= 2 * d
    assert end == 2 * budget


def unpack(data, budget, count):
    saved = list(records(data, budget, count))
    raw = list(data[:2 * budget])
    for record, d in reversed(saved):
        raw[:0] = record
        raw[d - 1:] = reciprocal(raw[d - 1:])
    return raw


def decode_records(data, budget, count):
    """Expand newest-first CF by packed reverse monic division."""
    p, numerator = [1], []
    for record, d in reversed(list(records(data, budget, count))):
        w = len(p) - 1
        lead = record[d - 1]
        inverse = power(lead, -1)
        # Packed dividend: scaled old remainder, then low coefficients of a0*Q.
        dividend = [mul(a, inverse) for a in numerator] + [
            mul(a, inverse) for a in record[d:2 * d][::-1]
        ]
        for i in range(d + 1):
            coefficient = dividend[w + i] if i < d else 1
            for j in range(w):
                dividend[i + j] ^= mul(coefficient, p[j])
        numerator = [mul(a, lead) for a in p] + [0] * (d - 1)
        p = dividend + [1]
    return p, numerator


def syndrome(n, errors):
    result = [0] * (2 * n)
    for idx, amp in errors.items():
        x = EXP[idx]
        for i in range(2 * n):
            amp = mul(amp, x)
            result[i] ^= amp
    return result


def phase(errors, masks):
    return xor_all(parity_dot(amp, masks[idx]) for idx, amp in errors.items())


def forney(p, numerator, indices=range(ORDER)):
    derivative = [a if i & 1 else 0 for i, a in enumerate(p)][1:]
    for i in indices:
        x = EXP[i]
        if not evaluate(p, x):
            denom = mul(x, evaluate(derivative, x))
            if not denom:
                raise ValueError("locator is not squarefree on the nonzero field")
            yield i, mul(evaluate(numerator, x), power(denom, -1))


def examples(n, repetitions, seed=20261211):
    """Input-independent random, maximal-gap and forced coset-intersection cases."""
    rng = Random(seed)
    for weight in range(n + 1):
        for rep in range(repetitions):
            selected = rng.sample(range(ORDER), weight)
            kind = "random"
            if rep % 4 == 1:
                amps = {}
                points = [EXP[j] for j in selected]
                for idx, x in zip(selected, points):
                    denom = x
                    for y in points:
                        if y != x:
                            denom = mul(denom, x ^ y)
                    amps[idx] = power(denom, -1)
                kind = "maximum-valuation"
            else:
                if rep % 4 == 2:
                    selected = [117 * (i // 2) + (i % 2) for i in range(weight)]
                    kind = "two-coset"
                amps = {idx: rng.randrange(1, SIZE) for idx in selected}
            yield kind, amp_order(amps)
    if n >= 35:
        yield "X^35+1", {117 * i: 1 for i in range(35)}


def amp_order(amps):
    return dict(sorted(amps.items()))
