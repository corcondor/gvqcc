"""Exhaustively check centered Taylor and Chebyshev-corrected fixed-point phases."""

import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np


VERIFIER = "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a"
MANTISSA_BITS = 22
WORK_BITS = 38


@dataclass(frozen=True)
class Profile:
    name: str
    address_bits: int
    coefficient_bits: tuple[int, ...]
    offset_bits: tuple[int, ...]
    chebyshev: bool = False
    phase_bits: int = 35


PROFILES = (
    Profile("taylor-32-cubic", 5, (28, 28, 28, 28), (22, 22, 22)),
    Profile("taylor-32-cubic-34", 5, (28, 28, 28, 28), (22, 22, 22), phase_bits=34),
    Profile("taylor-32-cubic-variable", 5, (27, 21, 15, 10), (7, 13, 16)),
    Profile("chebyshev-16-cubic", 4, (29, 23, 17, 11), (9, 15, 17), True),
    Profile("chebyshev-16-cubic-short", 4, (28, 22, 16, 10), (8, 14, 17), True),
    Profile("chebyshev-16-cubic-36", 4, (29, 23, 17, 11), (11, 16, 17), True, 36),
    Profile("chebyshev-16-cubic-37", 4, (28, 22, 16, 10), (10, 16, 17), True, 37),
    Profile("chebyshev-32-cubic-34", 5, (29, 23, 17, 11), (8, 14, 16), True, 34),
    Profile("chebyshev-32-cubic-variable-34", 5, (27, 21, 15, 10), (7, 13, 16), True, 34),
    Profile("taylor-128-quadratic", 7, (28, 28, 28), (22, 22)),
    Profile("chebyshev-64-quadratic", 6, (29, 23, 16), (12, 15), True),
    Profile("chebyshev-64-quadratic-36", 6, (28, 22, 15), (11, 15), True, 36),
    Profile("chebyshev-64-quadratic-37", 6, (28, 21, 14), (10, 15), True, 37),
)


def table(profile):
    degree = len(profile.coefficient_bits) - 1
    n = 1 << profile.address_bits
    rows = []
    with localcontext() as context:
        context.prec = 80
        h = Decimal(1) / (2 * n)
        for parity in range(2):
            for segment in range(n):
                c = 1 + (2 * segment + 1) * h
                a0 = 1 / ((1 << parity) * c).sqrt()
                coeff = [a0, -a0 / (2 * c), 3 * a0 / (8 * c**2), -5 * a0 / (16 * c**3)]
                if profile.chebyshev:
                    # Leave the pure fourth Chebyshev polynomial as the truncation error.
                    a4 = 35 * a0 / (128 * c**4)
                    coeff[0] -= a4 * h**4 / 8
                    coeff[2] += a4 * h**2
                    if degree == 3:
                        # The two lower odd terms of the fifth power also fit a cubic.
                        a5 = -63 * a0 / (256 * c**5)
                        coeff[1] -= a5 * 5 * h**4 / 16
                        coeff[3] += a5 * 5 * h**2 / 4
                    else:
                        coeff[1] += coeff[3] * 3 * h**2 / 4
                rows.append([int(round(a * (1 << f))) << (WORK_BITS - f)
                             for a, f in zip(coeff, profile.coefficient_bits)])
    return np.array(rows, dtype=np.int64)


def phase(profile, rows, xs):
    e = np.frexp(xs)[1].astype(np.int64) - 1
    unit = 1 << MANTISSA_BITS
    mantissa = xs.astype(np.int64) << (MANTISSA_BITS - e)
    width = 1 << (MANTISSA_BITS - profile.address_bits)
    segment = (mantissa - unit) // width
    centered = mantissa - unit - segment * width - width // 2
    index = segment + ((e & 1) << profile.address_bits)
    intermediate = rows[index, -1]
    for i, bits in enumerate(profile.offset_bits):
        step = 1 << max(0, MANTISSA_BITS - profile.address_bits - bits)
        midpoint = (centered & -step) + step // 2
        # All available input bits are kept for the smaller exponents.
        d = np.where(e - profile.address_bits <= bits, centered, midpoint)
        shift = 1 << (MANTISSA_BITS - 1)
        intermediate = rows[index, -i-2] + ((intermediate * d + shift) >> MANTISSA_BITS)
    shift = WORK_BITS - profile.phase_bits + (e >> 1)
    phase_point = (intermediate + (np.int64(1) << (shift - 1))) >> shift
    return phase_point.astype(np.uint64) << (64 - profile.phase_bits)


def check(path, profile_names):
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != VERIFIER:
            raise ValueError("official verifier SHA-256 differs")
    module = importlib.util.spec_from_file_location("benchmark_invsqrt", path)
    judge = importlib.util.module_from_spec(module)
    sys.modules[module.name] = judge
    module.loader.exec_module(judge)
    spec = judge.ProblemSpecInvSqrt.for_n_p(10)
    profiles = [p for p in PROFILES if not profile_names or p.name in profile_names]
    exports = {}
    for profile in profiles:
        rows = table(profile)
        exports[profile.name] = dict(profile=profile.__dict__, rows=rows, checked=0,
                                     outside_tolerance=0, worst_ratio=0, worst_x=None, min_margin=None)
    for start in range(1, spec.max_x+1, 1 << 16):
        xs = np.arange(start, min(start+(1 << 16),spec.max_x+1), dtype=np.uint64)
        exact, tol = judge.reference_values(spec, xs)
        for record in exports.values():
            profile = Profile(**record["profile"])
            estimate = phase(profile, record["rows"], xs)
            distance = np.abs((estimate-exact).view(np.int64))
            ratio = distance / tol
            pick = int(np.argmax(ratio))
            if ratio[pick] > record["worst_ratio"]:
                record["worst_ratio"] = float(ratio[pick])
                record["worst_x"] = int(xs[pick])
            limit = int((tol.astype(np.int64) - distance).min())
            record["min_margin"] = limit if record["min_margin"] is None else min(limit, record["min_margin"])
            record["outside_tolerance"] += int(np.count_nonzero(distance > tol))
            record["checked"] += len(xs)
    for record in exports.values():
        rows = record.pop("rows")
        record["coefficient_rows"] = len(rows)
        record["coefficient_table_sha256"] = hashlib.sha256(rows.astype("<i8").tobytes()).hexdigest()
        if record["min_margin"] > 0:
            # Budget one generic rotation for each non-Clifford binary weight.
            rotations = record["profile"]["phase_bits"] - 3
            eps = np.pi * record["min_margin"] / 2**64 / rotations
            record["rotation_cost_equivalent"] = rotations * judge.rotation_t_count(eps) / judge.T_PER_TOFFOLI
    return dict(verifier_sha256=VERIFIER, accumulator_fraction_bits=WORK_BITS, protocols=list(exports.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--profile", action="append", choices=[p.name for p in PROFILES])
    args = parser.parse_args()
    receipt = check(args.verifier, set(args.profile or ()))
    args.out.write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")
    for row in receipt["protocols"]:
        print(row["profile"]["name"], row["checked"], row["outside_tolerance"],
              row["worst_ratio"], row["worst_x"], row.get("rotation_cost_equivalent"))
