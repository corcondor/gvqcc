"""Independent polynomial-basis RS oracle for the #674 weight-33 witness.

Usage: python gf_reference.py weight33-witness.json [--output reference.json]
All polynomial and syndrome arrays are little-endian in coefficient order.
No generator, official verifier, KickMix, NumPy or lookup tables are required.
"""
import argparse
import json
import struct
from functools import reduce
from operator import xor
from pathlib import Path

MODULUS = 0x1053
ORDER = 4095
WORDS = 70


def mul(a, b):
    product = 0
    while b:
        if b & 1:
            product ^= a
        a <<= 1
        if a & 4096:
            a ^= MODULUS
        b >>= 1
    return product


def power(a, exponent):
    if exponent < 0:
        if not a:
            raise ZeroDivisionError("zero has no multiplicative inverse")
        exponent %= ORDER
    result = 1
    while exponent:
        if exponent & 1:
            result = mul(result, a)
        a = mul(a, a)
        exponent >>= 1
    return result


def dot(xs, ys):
    return reduce(xor, (mul(a, b) for a, b in zip(xs, ys, strict=True)), 0)


def evaluate(poly, x):
    value = 0
    for coefficient in reversed(poly):
        value = mul(value, x) ^ coefficient
    return value


def convolve(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] ^= mul(u, v)
    return out


def moments(positions, values, count=WORDS):
    xs = [power(2, position) for position in positions]
    running = values.copy()
    out = []
    for _ in range(count):
        running = [mul(t, x) for t, x in zip(running, xs, strict=True)]
        out.append(reduce(xor, running, 0))
    return out


def berlekamp_massey(series):
    # C(z) = product(1 + x_i z) for S_1,...,S_n.
    c, b = [1], [1]
    degree, shift, last = 0, 1, 1
    trace = []
    for n, sn in enumerate(series):
        discrepancy = sn ^ dot(c[1:degree + 1], series[n-degree:n][::-1])
        trace.append(dict(moment=n + 1, degree_before=degree, discrepancy=discrepancy))
        if not discrepancy:
            shift += 1
            continue
        old = c.copy()
        c += [0] * max(0, len(b) + shift - len(c))
        scale = mul(discrepancy, power(last, -1))
        for j, coefficient in enumerate(b):
            c[j + shift] ^= mul(scale, coefficient)
        if 2 * degree <= n:
            degree = n + 1 - degree
            last, b, shift = discrepancy, old, 1
        else:
            shift += 1
    return c[:degree + 1], trace


def roots_and_residues(series):
    c, trace = berlekamp_massey(series)
    degree = len(c) - 1
    product = convolve(c, series)[:len(series)]
    if any(product[degree:]):
        raise ValueError("key-equation residual")
    omega = product[:degree]
    # In characteristic two only odd powers survive differentiation.
    derivative = [v if i % 2 else 0 for i, v in enumerate(c) if i]
    hits = []
    inv_alpha = power(2, -1)
    z = 1
    for position in range(ORDER):
        if not evaluate(c, z):
            denominator = evaluate(derivative, z)
            hits.append((position, mul(evaluate(omega, z), power(denominator, -1))))
        z = mul(z, inv_alpha)
    return c, omega, hits, trace


def hankel_profile(series, size):
    """Leading minors and pivoted-elimination ranks of H_ij=S_(i+j+1)."""
    h = [[series[i+j] for j in range(size)] for i in range(size)]
    rank, determinant = 0, 1
    for j in range(size):
        pivot = next((r for r in range(rank, size) if h[r][j]), None)
        if pivot is None:
            continue
        h[rank], h[pivot] = h[pivot], h[rank]
        pivot_value = h[rank][j]
        determinant = mul(determinant, pivot_value)  # sign vanishes in characteristic two
        inverse = power(pivot_value, -1)
        for i in range(rank+1, size):
            factor = mul(h[i][j], inverse)
            if factor:
                for k in range(j, size):
                    h[i][k] ^= mul(factor, h[rank][k])
        rank += 1
    return dict(size=size, rank=rank, determinant=determinant if rank == size else 0)


def solve_locator(series, degree, *, scalar_only=False):
    """Solve H*a=(S_(d+1),...,S_(2d)) for a monic locator.

    Prefer contiguous 1x1 or invertible 2x2 leading blocks. A general row
    exchange covers longer gaps when the complete square matrix is invertible.
    This is a classical boundary oracle, with no claims about circuit wires.
    """
    if 2 * degree > len(series):
        raise ValueError("need at least 2*degree moments")
    h = [[series[i+j] for j in range(degree)] + [series[i+degree]]
         for i in range(degree)]
    i, blocks = 0, []
    while i < degree:
        a = h[i][i]
        if a:
            blocks.append(dict(offset=i, width=1, pivot=a))
            inverse = power(a, -1)
            h[i] = [mul(inverse, x) for x in h[i]]
            width = 1
        else:
            if scalar_only:
                raise ArithmeticError(f"zero scalar pivot at zero-based offset {i}")
            if i+1 >= degree:
                raise ArithmeticError("singular Hankel matrix")
            b, c, d = h[i][i+1], h[i+1][i], h[i+1][i+1]
            det = mul(a, d) ^ mul(b, c)
            if det:
                inverse = power(det, -1)
                r0, r1 = h[i], h[i+1]
                blocks.append(dict(offset=i, width=2, pivot=[[a,b],[c,d]],
                                   determinant=det, inverse_determinant=inverse))
                h[i] = [mul(inverse, mul(d,x) ^ mul(b,y))
                        for x,y in zip(r0,r1,strict=True)]
                h[i+1] = [mul(inverse, mul(c,x) ^ mul(a,y))
                          for x,y in zip(r0,r1,strict=True)]
                width = 2
            else:
                pivot = next((r for r in range(i+1, degree) if h[r][i]), None)
                if pivot is None:
                    raise ArithmeticError("singular Hankel matrix")
                blocks.append(dict(offset=i, row_exchange=pivot))
                h[i], h[pivot] = h[pivot], h[i]
                continue
        for row in range(i+width, degree):
            factors = h[row][i:i+width]
            for k in range(i, degree+1):
                h[row][k] ^= reduce(xor, (mul(factor,h[i+j][k])
                                          for j,factor in enumerate(factors)), 0)
        i += width
    coeff = [0] * degree
    for k in reversed(range(degree)):
        coeff[k] = h[k][-1] ^ dot(h[k][k+1:degree], coeff[k+1:])
    for k in range(len(series) - degree):
        if dot(coeff, series[k:k+degree]) != series[k+degree]:
            raise ValueError("recovered locator violates a supplied moment")
    return coeff + [1], blocks


def bit_indices(first, second):
    return [12 * k + b for k, (u, v) in enumerate(zip(first, second, strict=True))
            for b in range(12) if (u ^ v) >> b & 1]


def phase(mask, errors):
    return bool(sum((mask[p] & val).bit_count() for p, val in errors) & 1)


def describe(series):
    c, omega, hits, trace = roots_and_residues(series)
    reencoded = moments([p for p, _ in hits], [v for _, v in hits])
    return dict(degree=len(c)-1, locator_reciprocal=c, locator_monic=c[::-1],
                evaluator=omega, decoded_pairs=hits, root_count=len(hits),
                discrepancies=trace, reencoding_matches=(reencoded == series))


def reference(witness):
    data = witness['input']
    given = sorted(zip(data['positions'], data['values'], strict=True))
    if (len(set(data['positions'])) != len(given) or
            any(not (0 <= p < ORDER and 1 <= v <= ORDER) for p,v in given)):
        raise ValueError("malformed sparse error vector")
    syndrome = moments(data['positions'], data['values'])
    if syndrome != data['input_syndrome']:
        raise ValueError("witness syndrome does not match encoded positions/values")
    mask = struct.unpack('<4095H', bytes.fromhex(data['public_mask_uint16_le_hex']))
    expected = phase(mask, given)
    if expected != data['expected_phase_flipped']:
        raise ValueError("witness public-mask phase does not match independent parity")
    source = describe(syndrome)
    if source['decoded_pairs'] != given or not source['reencoding_matches']:
        raise ValueError("independent decoding failed on input")
    profile = [hankel_profile(syndrome, k) for k in range(1, 36)]
    rank = profile[-1]['rank']
    solved, blocks = solve_locator(syndrome, rank)
    if solved != source['locator_monic']:
        raise ValueError("Hankel and BM locators disagree")
    scaled_profiles = []
    for rotation in (0, 127, 1365):
        scaled = [mul(sj, power(2, (rotation * j) % ORDER))
                  for j, sj in enumerate(syndrome, 1)]
        rotated_locator, rotated_blocks = solve_locator(scaled, rank)
        if any(evaluate(rotated_locator, power(2, (position+rotation) % ORDER))
               for position, _ in given):
            raise ValueError("rotated Hankel locator disagrees with witness")
        scaled_profiles.append(dict(rotation=rotation,
                                    block_pivots=[b for b in rotated_blocks if b.get('width') == 2]))
    saved = []
    for item in witness['pair']:
        failure = next(row for row in item['errors'] if row['shot_zero_based'] == 7443)
        actual = failure['actual_syndrome']
        if len(actual) != WORDS:
            raise ValueError("wrong saved output length")
        differences = bit_indices(syndrome, actual)
        if differences != failure['quantum_bit_differences']:
            raise ValueError("saved mismatch indices inconsistent with output")
        delta = [u ^ v for u, v in zip(syndrome, actual, strict=True)]
        saved.append(dict(circuit=item['circuit'], wrong_words=sum(bool(d) for d in delta),
                          wrong_bits=len(differences), recorded_raw_phase=failure['actual_phase_flipped'],
                          recorded_workspace_error=failure['workspace_error'],
                          recorded_public_mask_error=failure['public_mask_error'],
                          output_diagnosis=describe(actual), xor_diagnosis=describe(delta)))
    return dict(source_syndrome=syndrome, field_modulus_hex=hex(MODULUS),
                expected_phase=expected, input_diagnosis=source, leading_hankel=profile,
                hankel_locator_monic=solved, hankel_blocks=blocks, frame_diagnostics=scaled_profiles,
                archived_outputs=saved)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('witness', type=Path)
    cli.add_argument('--output', type=Path)
    args = cli.parse_args()
    report = json.dumps(reference(json.loads(args.witness.read_text())), indent=2) + '\n'
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end='')
