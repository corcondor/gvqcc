"""Find a two-product in-place tail while keeping the earlier carry alive."""

import argparse
from dataclasses import dataclass
from itertools import combinations
import json
from pathlib import Path

from circuit import add, affine_basis, domain, parents, parse, replay, sample, solve, unpack


@dataclass(frozen=True)
class Tail:
    before_erasure: int
    first_and: int
    second_and: int
    old_recompute: int
    incoming_wire: int
    digit_wire: int


TAILS = (
    Tail(19494, 19498, 19503, 19513, 30, 4),
    Tail(19744, 19748, 19753, 19763, 7, 19),
    Tail(19975, 19979, 19984, 19994, 7, 2),
    Tail(20152, 20156, 20161, 20171, 15, 11),
)


def quadratic(variables, full):
    span = {}
    add(span, full)
    for i, v in enumerate(variables):
        add(span, v)
        for u in variables[:i]:
            add(span, u & v)
    return span


def one_and(wires, target, full):
    """Enumerate physical one- and two-wire left factors, solving the right linearly."""
    basis = affine_basis(wires, full)
    if (fit := solve(basis, target)) is not None:
        return dict(left=[], right=[], linear=list(unpack(fit)))
    coords = [i for i, w in enumerate(wires) if w]
    left_choices = [(i,) for i in coords] + list(combinations(coords, 2))
    for left in left_choices:
        a = 0
        for i in left:
            a ^= wires[i]
        if a == 0 or a == full:
            continue
        system = basis.copy()
        for i in coords:
            add(system, a & wires[i], 1 << (37 + i))
        result = solve(system, target)
        if result is not None:
            return dict(left=left, right=list(unpack(result >> 37)),
                        linear=list(unpack(result & ((1 << 37) - 1))))
    return None


def snapshots(rows, panel):
    gates = list(map(parse, rows))
    cuts = {p for w in TAILS for p in (w.before_erasure, w.first_and, w.second_and + 3)}
    return gates, replay(gates, panel, cuts)


def arrays(row, gates, at):
    first = gates[row.first_and]
    old_recompute = gates[row.old_recompute]
    dst = gates[row.second_and].wires[-1]
    q = at[row.first_and].q.copy()
    hold = first.wires[-1]
    assert q[hold] == 0
    assert first.op == "CCX" and gates[row.second_and].op == "CCX"
    assert gates[row.second_and].wires[:2] == (hold, row.digit_wire)
    assert old_recompute.op == "CCX"
    q[hold] = at[row.before_erasure].q[hold]
    c9 = q[row.incoming_wire] ^ (q[first.wires[0]] & q[first.wires[1]])
    y = q[row.digit_wire] ^ c9
    out = q[dst] ^ y ^ (c9 & (y ^ -1))
    original = at[row.second_and + 3].q
    assert original[dst] == out and original[row.digit_wire] == y
    return q, hold, dst, c9, y, out


def check(row, gates, at, full):
    q, held, dst, c9, y, out = arrays(row, gates, at)
    digit = row.digit_wire

    # The first paid gate writes the needed outgoing digit. The neighboring
    # carry then sees only the conditional contribution if that digit is zero.
    live = q.copy()
    live[digit] = y
    live[dst] = 0
    target = (full ^ y) & c9
    exact = quadratic(live, full)
    fits = solve(exact, target) is not None
    recipe = one_and(live, target, full) if fits else None

    # Any circuit with exactly two data products must use the first product
    # in the span of its eventual outputs plus its input coordinates. If the
    # high output is outside D2(B), that first nonlinear direction is c9.
    # Allow every intermediate affine space of the necessary dimension.
    ambient = affine_basis(q, full)
    old_quad = quadratic(q, full)
    baseline_rank = len(ambient)
    add(ambient, y)
    add(ambient, out)
    increment = len(ambient) - baseline_rank
    high_is_cubic = solve(old_quad, out) is None
    all_frames = {}
    if baseline_rank == 37 and increment == 2 and high_is_cubic:
        rest = [v for j,v in enumerate(q) if j not in (digit, dst)] + [y]
        for name, retained in (("old_digit", q[digit]), ("old_target", q[dst]),
                               ("old_digit_xor_target", q[digit] ^ q[dst])):
            span = quadratic(rest + [retained], full)
            all_frames[name] = dict(quadratic_rank=len(span), high_fits=solve(span, out) is not None)
    return dict(first=row.first_and, last=row.second_and, old_recompute=row.old_recompute,
                held_wire=held, digit=digit, target=dst, old_affine_rank=baseline_rank,
                output_increment=increment, high_is_outside_old_quadratics=high_is_cubic,
                direct_quadratic_rank=len(exact), direct_quadratic_fit=fits,
                direct_one_product=recipe, arbitrary_affine_frames=all_frames)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--full-domain", action="store_true")
    args = cli.parse_args()
    _, rows, _, _ = parents()
    panel = domain() if args.full_domain else sample(6144)
    gates, at = snapshots(rows, panel)
    full = (1 << len(panel)) - 1
    res = dict(inputs=len(panel), rows=[check(row, gates, at, full) for row in TAILS])
    args.receipt.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(res))


if __name__ == "__main__":
    main()
