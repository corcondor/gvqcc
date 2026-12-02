"""Explore column-at-a-time evaluation of the q36c #596 arithmetic model.

Only count variable GF(4096) products and the two stored transfer polynomials.
No qubit allocator, HMR cleanup or quantum-circuit equivalence is modeled.
"""
import json
import random

from model_test import Count, W, add, blocked, public, reference, sequential


def transfer_column(count, factors, public_weights, start):
    newer, older = [1], [0]
    for step in range(start, len(factors)):
        next_value = count.mul(factors[step], newer, known_b=(step == start))
        if step > start:
            next_value = add(next_value, public(public_weights[step], older))
        newer, older = next_value, newer
    return newer, older


def serial_columns(factors, public_weights, p, q):
    products = Count()
    top, bottom = transfer_column(products, factors, public_weights, 0)
    peak_coefficients = len(top) + len(bottom)
    build_products = products.n
    first = products.mul(top, p)
    second = products.mul(bottom, p)
    del top, bottom

    before = products.n
    top, bottom = transfer_column(products, factors, public_weights, 1)
    peak_coefficients = max(peak_coefficients, len(top) + len(bottom))
    build_products += products.n - before
    first = add(first, public(public_weights[0], products.mul(top, q)))
    second = add(second, public(public_weights[0], products.mul(bottom, q)))
    return first, second, build_products, products.n - build_products, peak_coefficients


def sweep():
    rng = random.Random(20261202)
    for steps in range(3, len(W) + 1):
        start_degree = 33 - steps
        public_weights = W[-steps:]
        trial_count = 256 if steps == len(W) else 64
        for trial in range(trial_count):
            factors = [[rng.randrange(4096) for _ in range(2)] for _ in range(steps)]
            p = [rng.randrange(4096) for _ in range(start_degree + 1)]
            q = [rng.randrange(4096) for _ in range(start_degree)]
            if trial % 13 == 0:
                factors[trial % steps] = [0, 0]
            if trial % 17 == 0:
                p[-1] = q[-1] = 0
            if trial % 19 == 0:
                p = [0] * len(p)
            if trial % 23 == 0:
                q = [0] * len(q)
            top, bottom, build, apply, words = serial_columns(factors, public_weights, p, q)
            a, b, existing_build, existing_apply = blocked(factors, public_weights, p, q)
            x, y, original = sequential(factors, public_weights, p, q)
            assert (top, bottom) == (a, b) == (x, y) == reference(factors, public_weights, p, q)
            assert (build, apply) == (existing_build, existing_apply)
            assert words == 2 * steps + 1
        yield {
            "terminal_steps": steps,
            "input_p_degree_bound": start_degree,
            "arithmetic_tests": trial_count,
            "original_field_products": original,
            "serial_build_field_products": build,
            "serial_apply_field_products": apply,
            "model_ccx_saving_before_cleanup": 42 * (original - build - apply),
            "model_ccx_saving_with_full_column_build_reversal": 42 * (original - 2 * build - apply),
            "serial_transfer_bits_at_application": 12 * words,
            "simultaneous_transfer_bits_at_application": 48 * steps,
        }


if __name__ == "__main__":
    print(json.dumps(list(sweep()), indent=2))
