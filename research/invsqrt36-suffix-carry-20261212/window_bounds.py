"""Cost and affine-span lower bounds for two- and three-row rewrites."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np

from circuit import PATH_DIR, add, affine_basis, column, parents, sample, solve
from tail import quadratic


# End cuts include the b2009 repair. A cut before it would charge the next block
# for a phase that is still pending.
BOUNDARIES = (19417, 19596, 19813, 20113, 20235)


def restrict(bits, panel, n):
    raw = np.frombuffer(bits.to_bytes((n + 7) // 8, "little"), dtype=np.uint8)
    return column((raw[(panel - 1) >> 3] >> ((panel - 1) & 7)) & 1)


def exact_states(rows, windows, panel):
    sys.path.insert(0, str(PATH_DIR))
    from sym import N, State

    st = State()
    cursor = 0
    results = []
    for start in sorted({x for x, _ in windows}):
        st.apply(rows[cursor:start])
        cursor = start
        head = st.fork()
        for a, stop in windows:
            if a != start:
                continue
            end = head.fork()
            end.apply(rows[start:stop], edited=True)
            def scalar_lines(data):
                return [restrict(v.get(frozenset(), 0), panel, N) for v in data]
            phase = {monomial: restrict(bits, panel, N) for monomial, bits in end.sign.items()}
            q_fixed = all(not m for store in (head.q, end.q) for v in store for m in v)
            results.append((a, stop, scalar_lines(head.q), scalar_lines(end.q), phase,
                            q_fixed, len(end.hmr), len(end.rot)))
    return results


def remainder(space, v):
    out = 0
    while v:
        pivot = v.bit_length()
        if pivot in space:
            v ^= space[pivot][0]
        else:
            leading = 1 << (pivot - 1)
            v ^= leading
            out ^= leading
    return out


def bounds(case, one, bdd, conditions, rows, panel):
    start, stop, x, y, phase, fixed, hmrs, rotations = case
    charges = {}
    for pc in range(start, stop):
        opcode = rows[pc].split()[0]
        if opcode in {"CCX", "CCZ", "CSWAP"}:
            charges[opcode] = charges.get(opcode, 0) + bdd.prob(conditions[pc])

    axes, w = affine_basis(x, one), affine_basis(x + y, one)
    delta = len(w) - len(axes)
    x2 = quadratic(x, one)
    combined = x2.copy()
    for v, _ in w.values():
        add(combined, v)
    first_directions = len(w) + len(x2) - len(combined) - len(axes)
    low = delta + (1 if delta > 0 and first_directions == 0 else 0)

    # At delta total paid gates all data products are in W=span(B_entry,B_exit).
    # On each measurement history a phase outside D2(W) then costs at least
    # one more paid, for circuits using only free +/- sign corrections.
    phase_span = quadratic([v for v, _ in w.values()], one)
    obstruction = {m: remainder(phase_span, v) for m, v in phase.items()}
    obstruction = {m: v for m,v in obstruction.items() if v}
    nonlinear = [m for m in obstruction if len(m) > 1]
    internal = [m for m in obstruction if any(isinstance(k,str) and k.startswith("coin_") for k in m)]
    dims = {}
    for m, v in obstruction.items():
        if len(m) == 1:
            add(dims, v)
    floor = None
    if fixed and not rotations:
        floor = Fraction(low)
        if low == delta and not nonlinear and not internal:
            offset = obstruction.get(frozenset(), 0)
            failure_rate = Fraction(1) if solve(dims, offset) is None else (
                1 - Fraction(1, 1 << len(dims)))
            floor += failure_rate
    parent = sum(charges.values())
    return dict(window=[start,stop], parent_paid=parent, parent_gates=charges, input_count=len(panel),
                entry_affine_rank=len(axes), exit_affine_rank=len(affine_basis(y, one)),
                data_rank_increase=delta, possible_first_directions_at_rank_bound=first_directions,
                branch_invariant_endpoints=fixed, phase_terms=len(phase), original_hmr=hmrs,
                distinct_phase_directions=len(dims), nonlinear_phase_terms_outside=len(nonlinear),
                internal_phase_terms_outside=len(internal),
                lower_expected_paid=None if floor is None else str(floor),
                maximum_saving_from_bound=None if floor is None else float(parent-floor))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipt", type=Path)
    args = cli.parse_args()
    _, rows, _, _ = parents()
    sys.path.insert(0, str(PATH_DIR))
    from inv_guard import audit
    from native_kmb import NativeKMB

    windows = [(BOUNDARIES[i], BOUNDARIES[i+size]) for size in (1,2,3)
               for i in range(len(BOUNDARIES)-size)]
    panel = sample(8192)
    bdd, guards, _, _, _ = audit(NativeKMB.read(str(PATH_DIR / "path36.kmb")))
    cases = exact_states(rows, windows, panel)
    result = [bounds(case, (1 << len(panel))-1, bdd, guards, rows, panel) for case in cases]
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
