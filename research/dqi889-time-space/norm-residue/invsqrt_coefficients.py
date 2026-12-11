"""Check fixed-point coefficient tables before circuit or cost claims."""

from decimal import Decimal, ROUND_HALF_EVEN, localcontext
import json
from math import comb
import numpy as np


LIMIT = 3_133_452
TARGET = Decimal(2) ** -24


def table(degree, intervals):
    d = Decimal
    half_width = d(1)/(2*intervals)
    centers = [1+(2*j+1)*half_width for j in range(intervals)]
    power = degree + 1
    taylor = [d(comb(2*power, power))/d(4)**power * half_width**power *
              (c-half_width)**(-power)/(c-half_width).sqrt() * (c+half_width).sqrt()
              for c in centers]
    values = [[d(comb(2*k, k))/d(4)**k * half_width**k/c**k/c.sqrt()
               for k in range(degree+1)] for c in centers]
    for precision in range(20, 33):
        scale = 2**precision
        words = [[int((x*scale).to_integral_value(rounding=ROUND_HALF_EVEN)) for x in row] for row in values]
        bound = max(t + (c+half_width).sqrt()*sum(abs(x-d(y)/scale) for x,y in zip(row, quantized))
                    for t,c,row,quantized in zip(taylor, centers, values, words))
        if bound + d("1e-49") <= TARGET:
            return precision, words, bound
    raise RuntimeError("No coefficient precision met the bound")


def affine_residual_rank(words):
    widths = [max(row[i].bit_length() for row in words) for i in range(len(words[0]))]
    packed = []
    for row in words:
        value = 0
        for width, coefficient in zip(widths, row):
            value = (value << width) | coefficient
        packed.append(value)
    columns = [packed[1 << j] ^ packed[0] for j in range(len(words).bit_length()-1)]
    basis = {}
    for j, value in enumerate(packed):
        value ^= packed[0]
        for k, column in enumerate(columns):
            if j >> k & 1:
                value ^= column
        while value and (lead := value.bit_length()-1) in basis:
            value ^= basis[lead]
        if value:
            basis[value.bit_length()-1] = value
    return widths, len(basis)


def check(degree, intervals):
    with localcontext() as ctx:
        ctx.prec = 62
        precision, words, upper = table(degree, intervals)
    coefficients = np.array(words, dtype=np.float64) / 2**precision
    worst = 0.0
    worst_x = 1
    for start in range(1, LIMIT+1, 1 << 17):
        x = np.arange(start, min(start+(1 << 17), LIMIT+1), dtype=np.float64)
        mantissa, _ = np.frexp(x)
        normalized = 2 * mantissa
        address = ((normalized-1) * intervals).astype(int)
        local_x = 2 * ((normalized-1) * intervals-address) - 1
        rows = coefficients[address]
        poly = rows[:, -1] * (-1)**degree
        for i in reversed(range(degree)):
            poly = poly * local_x + rows[:, i] * (-1)**i
        error = np.abs(poly * np.sqrt(normalized) - 1)
        location = int(np.argmax(error))
        if error[location] > worst:
            worst, worst_x = float(error[location]), int(x[location])
    assert worst <= float(upper) + 2e-15 and worst + 2e-15 < float(TARGET)
    widths, rank = affine_residual_rank(words)
    return dict(degree=degree, intervals=intervals, coefficient_fraction_bits=precision,
                encoded_coefficient_word_bits=widths, residual_rank=rank,
                legal_x_checked=LIMIT, quantized_relative_bound=str(upper),
                maximum_checked_relative_error=worst, input_at_maximum=worst_x)


if __name__ == "__main__":
    print(json.dumps([check(p, n) for p, n in ((2, 128), (3, 32), (4, 16))], indent=2))
