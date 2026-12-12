"""Resynthesize adjacent CCX/CSWAPs in a common affine coordinate frame."""

from collections import Counter
from functools import lru_cache, reduce
from itertools import chain
from operator import xor
from pathlib import Path
import argparse
import json

from affine_screen import PARENT, PARENT_SHA
from circuit import add, parse, replay, sample, solve, tape

WIRES = 36
CONSTANT = 1 << WIRES
IDENTITY = tuple(1 << i for i in range(WIRES))
AFFINE_OPS = {"CX", "SWAP", "X"}
PRODUCT_OPS = {"CCX", "CSWAP"}


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def evaluate(form, columns, full):
    value = full if form & CONSTANT else 0
    return reduce(xor, (columns[i] for i in indices(form & (CONSTANT - 1))), value)


def parity(a, b):
    return (a & b).bit_count() % 2


def normalized(gates):
    """Pull all affine operations to the exit, using conjugation."""
    forward = list(IDENTITY)
    backward = list(IDENTITY)
    products = []
    for gate in gates:
        op, w = gate.op, gate.wires
        if op == "CX":
            a, b = w
            forward[b] ^= forward[a]
            backward[a] ^= backward[b]
        elif op == "X":
            forward[w[0]] ^= CONSTANT
        elif op == "SWAP":
            a, b = w
            forward[a], forward[b] = forward[b], forward[a]
            backward[a], backward[b] = backward[b], backward[a]
        elif op == "CCX":
            a, b, dest = w
            products.append((backward[dest], forward[a], forward[b]))
        else:
            assert op == "CSWAP"
            c, a, b = w
            products.append((backward[a] ^ backward[b], forward[c], forward[a] ^ forward[b]))
    return products, forward


def affine_restrictions(source, target, mask):
    system = {}
    for i, column in enumerate(source):
        add(system, column & mask, 1 << i)
    return solve(system, target & mask)


def forms_from_mask(forms, mask):
    return reduce(xor, (forms[i] for i in indices(mask)), 0)


def generators(values):
    basis = {}
    return [value for value in values if add(basis, value)]


def delta_basis(values):
    basis = {}
    coordinates = []
    for vector in values:
        if add(basis, vector, 1 << len(coordinates)):
            coordinates.append(vector)
    return coordinates


def update(state, dest, value):
    state = list(state)
    for i in indices(dest):
        state[i] ^= value
    return tuple(state)


def evaluate_network(products, state, full):
    for dest, a, b in products:
        value = evaluate(a, state, full) & evaluate(b, state, full)
        state = update(state, dest, value)
    return state


def invariant_generators(forms, dest):
    pivot = next((u for u in forms if parity(u, dest)), 0)
    return generators(u ^ (pivot if parity(u, dest) else 0) for u in forms)


def affine_with_product(target, state, dest, forms, full, counts, extra_columns=False):
    """Find L + A B via affine restriction to A=0 and A=1, or an affine L."""
    forms = invariant_generators(forms, dest)
    values = [evaluate(form, state, full) for form in forms]
    source = [full] + values
    output_forms = [CONSTANT] + forms
    if extra_columns:
        output_forms = [CONSTANT] + invariant_generators(IDENTITY, dest)
        source = [evaluate(form, state, full) for form in output_forms]
    affine = affine_restrictions(source, target, full)
    if affine is not None:
        return forms_from_mask(output_forms, affine), 0, 0
    # Iterate all nonzero homogeneous A in the span. The complementary
    # A+1 gives the same two restrictions in reverse order.
    current = 0
    for i in range(1, 1 << len(forms)):
        current ^= values[(i & -i).bit_length() - 1]
        counts["factor_tests"] += 1
        zero = affine_restrictions(source, target, full ^ current)
        if zero is None:
            continue
        one = affine_restrictions(source, target, current)
        if one is not None:
            a = forms_from_mask(forms, i ^ (i >> 1))
            return forms_from_mask(output_forms, zero), a, forms_from_mask(output_forms, zero ^ one)
    return None


def search(state, final, dirs, forms, full, counts, paid, extra_columns=False, completion=None):
    """Choose a destination direction and solve its scalar update at each step."""
    budget_max = 1500

    @lru_cache(maxsize=2048)
    def descend(state, dirs, paid):
        if not dirs:
            return [] if state == final else None
        if counts["states"] >= budget_max:
            return None
        counts["states"] += 1
        inverse = {}
        for i in range(WIRES):
            add(inverse, sum(((d >> i) & 1) << j for j, d in enumerate(dirs)), 1 << i)
        # lambda(d)=1 uniquely specifies the update in direction d that
        # leaves the rest of the output in the kernel of lambda.
        for coordinate in range(1, 1 << len(dirs)):
            functional = solve(inverse, coordinate)
            assert functional is not None
            target = evaluate(functional, state, full) ^ evaluate(functional, final, full)
            kernel = delta_basis(forms_from_mask(dirs, j) for j in range(1, 1 << len(dirs))
                                 if not parity(j, coordinate))
            for j in range(1, 1 << len(dirs)):
                if not parity(j, coordinate):
                    continue
                dest = forms_from_mask(dirs, j)
                recipe = affine_with_product(target, state, dest, forms, full, counts, extra_columns)
                if recipe is None and completion is not None:
                    recipe = completion(target, state, dest, full, counts)
                if recipe is None or (recipe[1] and paid == 0):
                    continue
                following = descend(update(state, dest, target), tuple(kernel), paid - bool(recipe[1]))
                if following is not None:
                    return [(dest, *recipe)] + following
        return None

    return descend(state, tuple(dirs), paid)


def factor_toggles(a, b, dest):
    """Embed two independent affine factors into two control wires in place."""
    am = a & (CONSTANT - 1)
    bm = b & (CONSTANT - 1)
    if not am:
        return affine_update(b, dest) if a else []
    if not bm:
        return affine_update(a, dest) if b else []
    if am == bm:
        return affine_update(a, dest) if a == b else []
    if not am & ~bm:
        a, b = b, a
        am, bm = bm, am
    i = next(indices(am & ~bm))
    j = next(indices(bm))
    assert dest not in (i, j)
    setup = affine_update(a ^ (1 << i), i) + affine_update(b ^ (1 << j), j)
    return setup + [f"CCX q{i} q{j} q{dest}"] + setup[::-1]


def affine_update(form, dest):
    assert not form & (1 << dest)
    return [f"CX q{i} q{dest}" for i in indices(form & (CONSTANT - 1))] + (
        [f"X q{dest}"] if form & CONSTANT else [])


def emit(recipe):
    code = []
    for dest, affine, a, b in recipe:
        assert not any(parity(form, dest) for form in (affine, a, b))
        pivot, *rest = indices(dest)
        setup = [f"CX q{pivot} q{i}" for i in rest]
        code += setup + affine_update(affine, pivot) + factor_toggles(a, b, pivot) + setup[::-1]
    return code


def pure_windows(gates, lengths, require_swap=True):
    runs = []
    products = []
    for i, gate in enumerate(gates):
        if gate.condition is None and gate.op in PRODUCT_OPS:
            products.append(i)
        elif gate.condition is not None or gate.op not in AFFINE_OPS:
            if products:
                runs.append(products)
            products = []
    if products:
        runs.append(products)
    for run in runs:
        if require_swap and not any(gates[i].op == "CSWAP" for i in run):
            continue
        for n in lengths:
            for i in range(len(run) - n + 1):
                yield run[i], run[i + n - 1] + 1


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--size", default="2,3,4")
    cli.add_argument("--extra-columns", action="store_true")
    cli.add_argument("--completion", action="store_true")
    cli.add_argument("--sat-ms", type=int, default=0)
    cli.add_argument("--start", type=int, default=0)
    args = cli.parse_args()
    _, rows = tape(PARENT, PARENT_SHA)
    gates = [parse(row) for row in rows]
    windows = list(pure_windows(gates, list(map(int, args.size.split(",")))))
    xs = sample(2048 if args.completion else 256, seed=54)
    states = replay(gates, xs, {a for a, _ in windows})
    full = (1 << len(xs)) - 1
    summary = []
    for start, end in windows:
        if start < args.start:
            continue
        products, _ = normalized(gates[start:end])
        dirs = delta_basis(v for v, _, _ in products)
        forms = generators(chain.from_iterable((a, b) for _, a, b in products))
        if len(dirs) >= len(products) or len(forms) > 8:
            continue
        state = tuple(states[start].q)
        final = evaluate_network(products, state, full)
        counts = Counter()
        factor = None
        if args.completion:
            from quadratic_factor import completion
            factor = lambda *x: completion(*x, max_sat_ms=args.sat_ms)
        recipe = search(state, final, dirs, forms, full, counts, len(products) - 1, args.extra_columns, factor)
        record = {"window": [start, end], "paid": len(products), "directions": len(dirs),
                  "factor_rank": len(forms), "enumeration": counts, "recipe": recipe}
        if recipe is not None:
            code = emit(recipe) + [r for r in rows[start:end] if r.split()[0] in AFFINE_OPS]
            assert sum(r.startswith("CCX ") for r in code) < len(products)
            old, new = exact_window(rows, start, end, code)
            record["equivalent"] = old.q == new.q
            if record["equivalent"]:
                record["replacement"] = code
            print(start, end, len(products), "->", sum(r.startswith("CCX ") for r in code),
                  "exact" if record["equivalent"] else "sample only", flush=True)
        summary.append(record)
    args.receipt.write_text(json.dumps({"windows_screened": len(windows), "details": summary}, indent=2) + "\n",
                            encoding="utf-8", newline="\n")
    print("Screened", len(windows), "windows, solved", len(summary), "with dependent directions", flush=True)


def exact_window(rows, start, end, replacement):
    import sys
    from circuit import PATH_DIR
    sys.path.insert(0, str(PATH_DIR))
    from sym import State
    head = State()
    head.apply(rows[:start])
    old = head.fork()
    new = head.fork()
    old.apply(rows[start:end], edited=True)
    new.apply(replacement, edited=True)
    assert (old.bits, old.stack, old.hmr, old.sign, old.rot) == (new.bits, new.stack, new.hmr, new.sign, new.rot)
    return old, new


if __name__ == "__main__":
    main()
