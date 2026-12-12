"""Find reversible one-product updates using all live affine combinations."""

from collections import Counter
from functools import reduce
from itertools import combinations
from operator import xor

from circuit import add, solve
from controlled_linear import CONSTANT, IDENTITY, evaluate, indices, invariant_generators


def coordinates(forms, state, full):
    basis = {}
    add(basis, full)
    retained = [CONSTANT]
    columns = [full]
    for form in forms:
        value = evaluate(form, state, full)
        if add(basis, value):
            retained.append(form)
            columns.append(value)
    return retained, columns


def linear_form(forms, mask):
    return reduce(xor, (forms[i] for i in indices(mask)), 0)


def factor_matrix(recipe, dimension, pairs, forms):
    affine = recipe & ((1 << (dimension+1))-1)
    rows = [0]*dimension
    for j in indices(recipe >> (dimension+1)):
        i, k = pairs[j]
        rows[i] ^= 1 << k
        rows[k] ^= 1 << i
    i = next((i for i, row in enumerate(rows) if row), None)
    if i is None:
        return linear_form(forms, affine), 0, 0
    j = next(indices(rows[i]))
    a, b = rows[j], rows[i]
    for k in range(dimension):
        expected = (b if a >> k & 1 else 0) ^ (a if b >> k & 1 else 0)
        if rows[k] != expected:
            return None
    return linear_form(forms, affine ^ ((a & b) << 1)), linear_form(forms[1:], a), linear_form(forms[1:], b)


def completion(target, state, dest, full, counts, scan_nullity=10, max_sat_ms=0):
    invariant = invariant_generators(IDENTITY, dest)
    forms, columns = coordinates(invariant, state, full)
    dimension = len(columns)-1
    pairs = list(combinations(range(dimension),2))
    scalar = list(columns)
    scalar.extend(columns[i+1] & columns[j+1] for i,j in pairs)
    basis = {}
    relations = []
    for k, value in enumerate(scalar):
        mask = solve(basis, value)
        if mask is None:
            add(basis, value, 1 << k)
        else:
            relations.append(mask ^ (1 << k))
    recipe = solve(basis, target)
    counts["quadratic_solves"] += 1
    if recipe is None:
        counts["quadratic_inconsistent"] += 1
        return None
    counts[f"quadratic_nullity_{len(relations)}"] += 1
    if len(relations) <= scan_nullity:
        current = recipe
        for i in range(1 << len(relations)):
            if i:
                current ^= relations[(i & -i).bit_length()-1]
            factored = factor_matrix(current, dimension, pairs, forms)
            if factored is not None:
                return factored
        counts["rank_two_exhausted"] += 1
        return None
    testing = [recipe, *(recipe ^ dep for dep in relations)]
    for current in testing:
        factored = factor_matrix(current, dimension, pairs, forms)
        if factored is not None:
            return factored
    if not max_sat_ms:
        return None
    # Rank <=2 iff all off-diagonal entries can be written a_i b_j + a_j b_i.
    import z3
    a = [z3.Bool(f"a_{i}") for i in range(dimension)]
    b = [z3.Bool(f"b_{i}") for i in range(dimension)]
    free = [z3.Bool(f"t_{i}") for i in range(len(relations))]
    solver = z3.Solver()
    solver.set(timeout=max_sat_ms)
    for k, (i, j) in enumerate(pairs, start=dimension+1):
        terms = [var for var, relation in zip(free, relations, strict=True) if relation >> k & 1]
        value = reduce(z3.Xor, terms, z3.BoolVal(bool(recipe >> k & 1)))
        solver.add(value == z3.Xor(z3.And(a[i], b[j]), z3.And(a[j], b[i])))
    result = solver.check()
    counts[f"sat_{result}"] += 1
    if result == z3.sat:
        model = solver.model()
        coefficients = reduce(xor, (dep for var, dep in zip(free, relations, strict=True)
                                    if z3.is_true(model.eval(var, model_completion=True))), recipe)
        factored = factor_matrix(coefficients, dimension, pairs, forms)
        assert factored is not None
        return factored
    return None
