"""Check square-root-coordinate phase reductions and price approximation errors."""

import argparse
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import comb
from pathlib import Path
import random
import sys
from zipfile import ZipFile

from archived_native import CAPTURE, ENTRY, gauge, sampled_mask_phase
from residues import (DEGREE_LIMIT, TRACE, build_moments, divide, dual_weights, euclid_from_moments,
                      eval_at, gf, product, scaled, sqrt, trim, xor)


def root_coefficients(poly):
    return trim([sqrt(coefficient) for coefficient in poly])


def phase_remainder(d, n, public):
    """Trace of the Laurent coefficient of Y^-1 after coefficientwise Frobenius."""
    degree = len(d) - 1
    if not n:
        return 0
    d, n = root_coefficients(d), root_coefficients(n)
    public_rest = divide(root_coefficients(public), d)[1]
    residue = divide(product(public_rest, n), d)[1]
    top = residue[degree - 1] if len(residue) == degree else 0
    phase = TRACE[gf.m(top, gf.pw(d[-1], -1))]
    # The same Laurent coefficient can be accumulated in the phase directly.
    dual_phase = 0
    for coefficient, weight in zip(n, dual_weights(d, public_rest)[:len(n)], strict=True):
        dual_phase ^= TRACE[gf.m(coefficient, weight)]
    if phase != dual_phase:
        raise ValueError("The dual phase contraction differs from direct reduction")
    return phase


def karatsuba_once(a, b):
    """One even/odd Karatsuba split of a GF(4096) polynomial product."""
    a_even, a_odd = a[::2], a[1::2]
    b_even, b_odd = b[::2], b[1::2]
    low = product(a_even, b_even)
    high = product(a_odd, b_odd)
    cross = xor(xor(low, high), product(xor(a_even, a_odd), xor(b_even, b_odd)))
    even = xor(low, [0] + high)
    result = [0] * max(2 * len(even) - 1, 2 * len(cross))
    for i, value in enumerate(even):
        result[2 * i] = value
    for i, value in enumerate(cross):
        result[2 * i + 1] = value
    return result


def polynomial_gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return scaled(a, gf.pw(a[-1], -1))


def bezout(a, b):
    u0, u1, v0, v1 = [1], [], [], [1]
    divisions = 0
    while b:
        quotient, remainder = divide(a, b)
        a, b = b, remainder
        u0, u1 = u1, xor(u0, product(quotient, u1))
        v0, v1 = v1, xor(v0, product(quotient, v1))
        divisions += 1
    if len(a) != 1:
        raise ValueError("The reduced locator is not squarefree")
    normalize = gf.pw(a[0], -1)
    return scaled(u0, normalize), scaled(v0, normalize), divisions


def square_root_amplitude(d, n):
    """Use half-degree Bezout cofactors and one product in Y = sqrt(X)."""
    common = polynomial_gcd(d, n)
    padding = len(common) - 1
    if not n:
        return [], padding, 0, 0, 0
    d, d_leftover = divide(d, common)
    n, n_leftover = divide(n, common)
    if d_leftover or n_leftover:
        raise ValueError("The common factor did not cancel")
    even, odd = root_coefficients(d[::2]), root_coefficients(d[1::2])
    u, v, divisions = bezout(even, odd)
    if xor(product(u, even), product(v, odd)) != [1]:
        raise ValueError("The half-degree Bezout relation is invalid")
    reciprocal_times_derivative = [0] * max(2 * len(v) - 1, 2 * len(u))
    for i, value in enumerate(v):
        reciprocal_times_derivative[2 * i] = value
    for i, value in enumerate(u):
        reciprocal_times_derivative[2 * i + 1] = value
    numerator = root_coefficients(n)
    result = karatsuba_once(numerator, reciprocal_times_derivative)
    if result != product(numerator, reciprocal_times_derivative):
        raise ValueError("The Karatsuba product differs from direct multiplication")
    return result, padding, divisions, len(numerator), len(reciprocal_times_derivative)


def phase_at_roots(amplitude, public, points):
    phase = 0
    for x in points:
        phase ^= TRACE[gf.m(sqrt(eval_at(public, x)), eval_at(amplitude, sqrt(x)))]
    return phase


def compare(archive, rng):
    with ZipFile(archive) as source:
        data = source.read(ENTRY)
    if sha256(data).hexdigest() != CAPTURE:
        raise ValueError("Expected the pinned physical D,N capture")
    captures = [row for row in json.loads(data) if row["category"] == "ordinary"]
    gauge_poly = list(map(int, gauge()))
    captures_with_padding = dense_checks = 0
    for row in captures:
        d, n = trim(row["D"]), trim(row["N"])
        amplitude, pad, _, _, _ = square_root_amplitude(d, n)
        captures_with_padding += bool(pad)
        points = [gf.E[(pos + row["shift"]) % 4095] for pos in row["positions"]]
        for _ in range(2):
            public = [rng.randrange(4096) for _ in range(4095)]
            expected = sampled_mask_phase(public, gauge_poly, row)
            if phase_remainder(d, n, public) != expected or phase_at_roots(amplitude, public, points) != expected:
                raise ValueError("An arbitrary mask on an actual DQI intermediate disagrees")
            dense_checks += 1
    return dict(capture_sha256=CAPTURE, captured_states=len(captures),
                captures_with_common_factor=captures_with_padding, dense_mask_checks=dense_checks,
                dual_trace_checked=True, mismatches=0)


def compare_weights(rng):
    samples = []
    for weight in range(DEGREE_LIMIT + 1):
        for _ in range(8):
            points = rng.sample(range(1, 4096), weight)
            values = [rng.randrange(1, 4096) for _ in points]
            public = [rng.randrange(4096) for _ in range(97)]
            _, _, d, n = euclid_from_moments(build_moments(points, values, 70))
            amplitude, _, divisions, a, b = square_root_amplitude(d, n)
            expected = 0
            for x, value in zip(points, values, strict=True):
                if eval_at(amplitude, sqrt(x)) != sqrt(value):
                    raise ValueError("The new normalization does not reproduce the root amplitude")
                expected ^= TRACE[gf.m(value, eval_at(public, x))]
            if phase_remainder(d, n, public) != expected:
                raise ValueError("The root-free phase map differs from the amplitude oracle")
            samples.append((weight, divisions, a, b))
    high = [record for record in samples if record[0] == DEGREE_LIMIT]
    return dict(shots=len(samples), all_weights=[0, DEGREE_LIMIT], mismatches=0,
                degree_35_max_numerator_words=max(r[2] for r in high),
                degree_35_max_cofactor_words=max(r[3] for r in high),
                degree_35_average_half_degree_euclid_divisions=sum(r[1] for r in high) / len(high))


def score_thresholds(verifier, reference):
    spec = spec_from_file_location("dqi_score_formula", verifier)
    official = module_from_spec(spec)
    sys.modules[spec.name] = official
    spec.loader.exec_module(official)
    kmb = json.loads(reference.read_text(encoding="utf-8"))
    assert kmb["value_errors"] == kmb["phase_errors"] == 0
    shots, mean, delta = kmb["shots"], kmb["mean_paid"], kmb["log2_delta"]
    penalties = []
    for errors in (0, 1, 2, 3, 5, 10):
        factor = official.repetition_overhead(official.clopper_pearson_upper_bound(errors, shots, delta))
        penalties.append(dict(errors=errors, repeat_factor=factor,
                              paid_savings_to_tie=mean * (1 - kmb["repetition_factor"] / factor)))
    return dict(sha256=kmb["sha256"], base_paid=mean, shots_per_salt=shots, results=penalties)


def resources():
    # A rank-one product for each fixed GF(4096) evaluation point. These
    # enumerate algebraic schedules and omit input lifetimes and cleanup.
    a, b = 35, 34
    product_slots = dict(schoolbook=a * b, karatsuba_once=18 * 17 + 17 * 17 + 18 * 17,
                         interpolation=a + b - 1)
    # A uniform public mask at 4095 points. Count a union over t specific
    # zero positions and all 4096^70 corrections in the raw syndrome space.
    mask_bounds = [dict(zeros=t, probability_at_most=comb(4095, t) / 4096**(t-70),
                        maximum_additional_zero_cells_below_threshold=t-1-69)
                   for t in (145, 147, 150, 152)]
    return dict(fixed_input_size_product_slots=product_slots, live_d_n_qubits=(36+35)*12,
                materialized_degree_35_cofactors_qubits=34*12,
                phase_scan_static_paid=4026*11, nominal_field_product_paid=42,
                nominal_product_budget_for_phase_scan=(4026*11)//42,
                public_mask_only_bounds=mask_bounds)


def run(args):
    rng = random.Random(202612111725)
    results = dict(ordinary_captures=compare(args.archive, rng), all_weights=compare_weights(rng),
                   resources=resources(), approximation=score_thresholds(args.verifier, args.reference))
    args.out.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "verifier", "reference", "out"):
        parser.add_argument(name, type=Path)
    run(parser.parse_args())
