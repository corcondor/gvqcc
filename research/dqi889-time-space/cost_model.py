"""Exact paid recurrence for the serial first step and explicit full upper bounds."""
from argparse import ArgumentParser
from math import comb, gcd
from pathlib import Path
import json

from kmb_step import checkpoint_plan, mcx_paid
from packed import BITS, ORDER, fermat_strides

MU = 42
INVERSE_PAID = 746


def leq_paid(bits, bound):
    if bound >= (1 << bits) - 1:
        return 0
    return mcx_paid(bits + 1) + sum(mcx_paid(bits - j + 1) for j in range(bits)
                                   if bound >> j & 1)


def first_paid(n, s):
    """Clean-row HMR variant. All CCX are unconditional in the physical KMB."""
    width_gap = (n - 1).bit_length()
    core = width_gap + 3 + 2 * BITS
    assert s >= core
    valuation, checkpoints = checkpoint_plan(n, s - core)
    size = 2 * n
    alignment = 2 * BITS * sum(size - gcd(size, 1 << j) for j in range(width_gap))
    rows = {}
    for stride in fermat_strides(size):
        rows[stride] = sum(2 * leq_paid(width_gap, size - 1 - i) + BITS
                           + MU * (i // stride - int(i % stride == 0))
                           for i in range(stride, size))
    normalize = 2 * (size - 1) * MU
    inverses = 2 * INVERSE_PAID
    return {"valuation": valuation, "checkpoints": checkpoints,
            "alignment": alignment, "normalization": normalize, "inverses": inverses,
            "factors": rows, "one_way_paid": valuation + alignment + normalize + inverses
            + sum(rows.values())}


def one_dirty_mcx(controls):
    """Two dirty subladders and their inverses, using opposite controls as loans."""
    if controls <= 2:
        return mcx_paid(controls)
    if controls == 3:
        return 4
    left = controls // 2
    return 2 * (mcx_paid(left) + mcx_paid(controls - left + 1))


def selector_paid(spent, trailing_zero_words=0):
    """One compute (erase costs the same). Keep all expanded cubes, even duplicates."""
    if not spent:
        return one_dirty_mcx(BITS * trailing_zero_words)
    return sum(comb(spent - 1, entries - 1) * comb(entries, include)
               * one_dirty_mcx(BITS * (spent - entries + include + trailing_zero_words))
               for entries in range(1, spent + 1) for include in range(entries + 1))


def selector_dp_paid(spent):
    """Alternative clean admission: compute all flags, copy the last, undo."""
    return 2 * sum(
        mcx_paid(int(u > 0) + BITS * (v - u - 1))
        + mcx_paid(int(u > 0) + BITS * (v - u))
        for v in range(1, spent + 1) for u in range(v)
    )


def expansion_upper(w):
    # Sum d_i = w; sum w'_i <= binom(w,2); sum d_i*w'_i <= binom(w,2).
    return 2 * (INVERSE_PAID + mcx_paid(BITS)) * w + 2 * MU * (w + 2 * comb(w, 2)) + MU * comb(w, 2)


def full_phase_upper(n, controlled_first_bounds):
    """Upper bound for the proof construction, with a unitary packing pass."""
    assert len(controlled_first_bounds) == n
    pack = sum(2 * selector_paid(r) + paid for r, paid in enumerate(controlled_first_bounds))
    scan = ORDER * (2 * mcx_paid(BITS + 1) + 2 * INVERSE_PAID + MU)
    phase = sum(2 * selector_paid(w, 2 * (n - w))
                + 2 ** (w - 1) * (2 * expansion_upper(w) + scan)
                for w in range(1, n + 1))
    return 2 * pack + phase


def check_manifest(directory):
    for entry in sorted(directory.glob("*.json")):
        m = json.loads(entry.read_text())
        if m.get("method") != "clean":
            continue
        predicted = first_paid(m["n"], m["s"])["one_way_paid"]
        assert m["paid"] == predicted * (2 if m["mode"] == "phase" else 1), entry
        print(m["n"], m["s"], m["mode"], m["paid"], "exact")


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--n", type=int, default=35)
    cli.add_argument("--s", type=int, default=49)
    cli.add_argument("--check-manifests", type=Path)
    args = cli.parse_args()
    if args.check_manifests:
        check_manifest(args.check_manifests)
    print(json.dumps(first_paid(args.n, args.s), indent=2))
    print("One prefix-admission computation at r=n-1:", selector_paid(args.n - 1))
    if args.s >= args.n:
        print("Same admission with prefix flags and uncomputation:", selector_dp_paid(args.n - 1))
    print("Full construction mask-phase bound without packing:",
          full_phase_upper(args.n, [0] * args.n)
          - 4 * sum(selector_paid(r) for r in range(args.n)))


if __name__ == "__main__":
    main()
