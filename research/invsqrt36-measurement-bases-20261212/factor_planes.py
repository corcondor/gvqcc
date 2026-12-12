"""Exact synthesis of a cubic sign on up to 15 affine coordinates."""

from itertools import combinations

from probe import add, solve, unpack
from shared_ccz import remainder


def form(coordinates, mask):
    value = 0
    for i in unpack(mask):
        value ^= coordinates[i]
    return value


def closed_spaces(factors):
    """Enumerate each 3-space whose seven nonzero vectors survived."""
    closed = set(factors)
    planes = [(a, b) for a, b in combinations(sorted(closed), 2)
              if b < (a ^ b) and (a ^ b) in closed]
    spaces = set()
    for a, b in planes:
        plane = (0, a, b, a ^ b)
        for c in factors:
            if c in plane:
                continue
            coset = (c ^ a, c ^ b, c ^ a ^ b)
            if all(x in closed for x in coset):
                spaces.add(tuple(sorted((a, b, a ^ b, c, *coset))))
    return len(planes), sorted(spaces)


def synthesize(coordinates, free, target):
    """Return one basis per matching space, modulo a free span containing all quadratics."""
    count = len(coordinates)
    assert count <= 15
    reduced = remainder(free, target)
    assert reduced, "The target already has a free implementation"

    space, monomials = {}, {}
    for i, j, k in combinations(range(count), 3):
        value = remainder(free, coordinates[i] & coordinates[j] & coordinates[k])
        code = solve(space, value)
        if code is None:
            code = 1 << len(space)
            assert add(space, value, code)
        monomials[i, j, k] = code
    goal = solve(space, reduced)
    result = dict(candidate_factors=(1 << count) - 1, free_rank=len(free),
                  cubic_quotient_rank=len(space), target_in_cubic_span=goal is not None)
    if goal is None:
        return dict(**result, admissible_factors=0, closed_planes=0, closed_spaces=0,
                    solution_bases=[])

    pairs = list(combinations(range(count), 2))
    terms = [[monomials.get(tuple(sorted((k, i, j))), 0) for i, j in pairs]
             for k in range(count)]
    columns = [0] * len(pairs)
    prior = 0
    factors = []
    for i in range(1, 1 << count):
        mask = i ^ (i >> 1)
        flipped = (mask ^ prior).bit_length() - 1
        prior = mask
        columns = [a ^ b for a, b in zip(columns, terms[flipped], strict=True)]

        # Remove one coordinate in the support of the factor. Choosing a
        # basis that contains the factor changes cubic terms by quadratics.
        pivot = (mask & -mask).bit_length() - 1
        system = {}
        for pair, column in zip(pairs, columns, strict=True):
            if pivot not in pair:
                add(system, column)
        if solve(system, goal) is not None:
            factors.append(mask)

    plane_count, spaces = closed_spaces(factors)
    values = {mask: form(coordinates, mask) for mask in factors}
    solutions = []
    for ordered in spaces:
        a, b = ordered[:2]
        c = next(mask for mask in ordered[2:] if mask != a ^ b)
        if solve(free, target ^ (values[a] & values[b] & values[c])) is not None:
            solutions.append((a, b, c))
    return dict(**result, admissible_factors=len(factors), closed_planes=plane_count,
                closed_spaces=len(spaces), solution_bases=solutions)
