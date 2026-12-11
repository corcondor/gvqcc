"""Whole-domain arithmetic experiments for the InvSqrt phase function."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json
import sys

import numpy as np

BITS = 22
LAST = 3_133_452
TOLERANCE = 2.0**-24
MANTISSA_LOW = 1 << 20


def largest_digit(x, y, residual, radix):
    """Find the largest feasible digit by a monotone binary search."""
    delta = np.zeros_like(y)
    for bit in reversed(range(radix.bit_length() - 1)):
        trial = delta + (1 << bit)
        feasible = x * trial * (2 * radix * y + trial) <= residual
        delta = np.where(feasible, trial, delta)
    return delta


def radix8(x, exponent, reference=None):
    """Use a truncated quotient and one exact feasibility correction per radix-8 digit."""
    unit = np.left_shift(np.uint64(1), (2 * exponent).astype(np.uint64))
    y = (x == unit).astype(np.uint64)
    residual = unit - x * y
    counts, widths, prefix_max = [], [], []

    for step, radix in enumerate([8] * 8 + [2]):
        expanded = residual * radix**2
        if step == 0 or radix == 2:
            digit = largest_digit(x, y, expanded, radix)
            corrections = np.zeros_like(digit)
        else:
            divisor = 16 * x * y
            # Keep seven top divisor bits and align the numerator to the same scale.
            shift = np.maximum(np.frexp(divisor.astype(np.float64))[1] - 7, 0).astype(np.uint64)
            divisor_top = np.right_shift(divisor, shift)
            numerator_top = np.right_shift(expanded, shift)
            estimate = np.minimum(numerator_top // divisor_top, 7)
            invalid = x * estimate * (16 * y + estimate) > expanded
            digit = estimate - invalid.astype(np.uint64)
            corrections = invalid
            prefix_max.append(int(numerator_top.max()))

        y_next = radix * y + digit
        remaining = expanded - x * digit * (2 * radix * y + digit)
        assert np.all(remaining <= expanded)
        assert np.all(remaining < x * (2 * y_next + 1)), step
        y, residual = y_next, remaining
        counts.append(int(np.sum(corrections)))
        widths.append(dict(y=int(y.max()).bit_length(), residual=int(residual.max()).bit_length()))

    actual = np.ldexp(y.astype(np.float64), -(25 + exponent))
    error = float(np.max(np.abs(actual * np.sqrt(x.astype(np.float64)) - 1.0)))
    assert error < TOLERANCE
    result = dict(fractional_bits=25, radix_schedule=[8] * 8 + [2], digit_corrections=counts,
                  maximum_truncated_numerator=max(prefix_max),
                  complete_domain_max_relative_error=error, explicit_register_bits=widths)
    if reference is not None:
        result["official_integer_phase_reference"] = check_phase_reference(x, exponent, y, reference)
    return result


def check_phase_reference(xs, exponent, y, validator_root):
    """Compare the mathematical phase to the pinned verifier in units of 2^-64 turns."""
    sys.path.insert(0, str(validator_root / "verifiers" / "invsqrt"))
    from verify_submission_invsqrt import ProblemSpecInvSqrt, reference_values

    spec = ProblemSpecInvSqrt.for_n_p(10, beta=Fraction(1), precision_bits=24)
    assert spec.width == BITS and spec.max_x == LAST
    margin = 1 << 64
    worst_ratio, worst_x, failures = 0.0, 1, 0
    block_size = 262_144
    for start in range(0, len(xs), block_size):
        section = slice(start, start + block_size)
        target, allowed = reference_values(spec, xs[section])
        phase = np.left_shift(y[section], (39 - exponent[section]).astype(np.uint64))
        used = np.abs((phase - target).view(np.int64)).view(np.uint64)
        accepted = used <= allowed
        failures += int(np.count_nonzero(~accepted))
        if np.any(accepted):
            margin = min(margin, int((allowed[accepted] - used[accepted]).min()))
        ratio = used.astype(np.float64) / allowed
        index = int(ratio.argmax())
        if ratio[index] > worst_ratio:
            worst_ratio, worst_x = float(ratio[index]), int(xs[start + index])
    assert failures == 0
    return dict(errors=failures, inputs=len(xs), worst_input=worst_x,
                largest_fraction_of_tolerance_used=worst_ratio,
                minimum_margin_in_units_of_2_to_minus_64_turns=margin)


def decompose(values, relative_budget):
    """Standard TT-SVD with an L2 error budget split over bipartitions."""
    budgets = relative_budget * float(np.linalg.norm(values)) / np.sqrt(BITS - 1)
    cores, rank, rest = [], 1, values.reshape(1, -1)
    for _ in range(BITS - 1):
        left, singular, right = np.linalg.svd(rest.reshape(2 * rank, -1), full_matrices=False)
        trailing_squared = np.append(np.cumsum(singular[::-1]**2)[::-1], 0.0)
        new_rank = int(np.flatnonzero(trailing_squared <= budgets**2)[0])
        new_rank = max(1, new_rank)
        cores.append(left[:, :new_rank].reshape(rank, 2, new_rank))
        rest = singular[:new_rank, None] * right[:new_rank, :]
        rank = new_rank
    cores.append(rest.reshape(rank, 2, 1))
    return cores


def expand(states, core):
    values = np.empty((2 * len(states), core.shape[2]), dtype=states.dtype)
    for bit in range(2):
        values[bit::2] = states @ core[:, bit, :]
    return values


def balance(cores):
    """Balance the magnitude at each bond by exact powers of two."""
    state = np.ones((1, 1))
    balanced, scale = [], 1.0
    for index, core in enumerate(cores):
        adjusted = core * scale
        computed = expand(state, adjusted)
        scale = 1.0
        if index < BITS - 1:
            scale = float(np.exp2(np.ceil(np.log2(np.max(np.abs(computed))))))
        balanced.append(adjusted / scale)
        state = computed / scale
    return balanced, state[:, 0]


def evaluate_integer(cores, precision, indices, normalization):
    unit = 1 << precision
    state = np.array([[unit]], dtype=np.int64)
    high = np.iinfo(np.int64).max
    bond_bits = []
    magnitudes = []
    for i, core in enumerate(cores):
        q = np.rint(core * unit).astype(np.int64)
        limit = int(np.max(np.abs(q).sum(axis=0))) * int(np.max(np.abs(state)))
        if limit + unit // 2 > high:
            return dict(fractional_bits=precision, overflow_bound_at_bond=i)
        state = (expand(state, q) + unit // 2) >> precision
        if i < BITS - 1:
            # Account for every component of the simultaneous signed state.
            widths = [int(np.max(np.abs(v))).bit_length() + 1 for v in state.T]
            bond_bits.append(sum(widths))
            magnitudes.append(widths)
    err = float(np.max(np.abs(state[indices, 0] * normalization / unit - 1.0)))
    return dict(fractional_bits=precision, maximum_relative_error=err, passes_numeric_target=err<TOLERANCE,
                peak_explicit_bond_bits=max(bond_bits), bond_component_bits=magnitudes)


def tensor_trial(values, indices, normalization):
    cores, reconstructed = balance(decompose(values, relative_budget=2.0**-31))
    error = float(np.max(np.abs(reconstructed[indices] * normalization - 1.0)))
    return dict(ranks=[c.shape[2] for c in cores[:-1]],
                core_entries=sum(c.size for c in cores),
                floating_maximum_relative_error=error,
                fixed_point=[evaluate_integer(cores, b, indices, normalization) for b in (22, 25, 28, 30)])


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--official-root", type=Path)
    args = cli.parse_args()
    x = np.arange(1, LAST + 1, dtype=np.uint64)
    exponent = (np.frexp(x.astype(np.float64))[1] - 1) // 2
    full = np.arange(1 << BITS, dtype=np.float64)
    result = dict(domain=[1, LAST], relative_tolerance=TOLERANCE,
                  radix8=radix8(x, exponent, args.official_root))
    result["raw_tensor_train"] = tensor_trial(1 / np.sqrt(np.maximum(full, 1)), x,
                                              np.sqrt(x.astype(np.float64)))
    normalized = np.left_shift(x, (20 - 2 * exponent).astype(np.uint64))
    result["normalized_tensor_train"] = tensor_trial(1024 / np.sqrt(np.maximum(full, MANTISSA_LOW)),
                                                     normalized, np.sqrt(normalized.astype(np.float64)) / 1024)
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="ascii")
    for k in ("raw_tensor_train", "normalized_tensor_train"):
        row=result[k]
        print(k, row["ranks"], row["floating_maximum_relative_error"],
              [(r["fractional_bits"], r.get("maximum_relative_error"), r.get("peak_explicit_bond_bits"))
               for r in row["fixed_point"]], flush=True)
    print("Radix-8", result["radix8"], flush=True)


if __name__ == "__main__":
    main()
