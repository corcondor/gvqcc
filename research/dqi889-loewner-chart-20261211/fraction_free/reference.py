"""Exact homogeneous 70-constraint reference and native fixture generator."""
from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from functools import cache
import json
from pathlib import Path
import random
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "physical"))
import fixtures as oracle


A, B = oracle.A, oracle.B
N, WIDTH, F = 35, 840, 4096
mul, peval = oracle.product, oracle.peval
ZERO, ONE = (), (1,)


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def plus(p, q):
    out = list(p) + [0] * max(len(q) - len(p), 0)
    for i, c in enumerate(q):
        out[i] ^= c
    return trim(out)


def scale(p, factor):
    return tuple(mul(c, factor) for c in p) if factor else ZERO


def times(p, q):
    if not p or not q:
        return ZERO
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] ^= mul(a, b)
    return trim(out)


def annihilator(nodes):
    p = ONE
    for x in nodes:
        p = times(p, (x, 1))
    return p


def det(matrix):
    (a, b), (c, d) = matrix
    return plus(times(a, d), times(b, c))


def eval_mat(matrix, x):
    return tuple(tuple(peval(p, x) for p in row) for row in matrix)


def dot(a, b):
    return mul(a[0], b[0]) ^ mul(a[1], b[1])


def multiply_matrices(b, a, counts):
    ao, bo = a[0] + a[1], b[0] + b[1]
    counts["max_stored_merge_coefficients"] = max(
        counts["max_stored_merge_coefficients"], sum(map(len, ao)) + sum(map(len, bo)),
    )
    degree_a, degree_b = max(map(len, ao)) - 1, max(map(len, bo)) - 1
    counts["explicit_rank7_merge_products"] += 7 * (degree_a + degree_b + 1)
    return tuple(tuple(plus(times(row[0], a[0][j]), times(row[1], a[1][j]))
                       for j in range(2)) for row in b)


def leading(row, shifts):
    degrees = [(len(p) - 1 + s, i) for i, (p, s) in enumerate(zip(row, shifts)) if p]
    return max(degrees)


def affine_pair(nodes, values):
    """Output the actual basis as polynomials, including the two exceptional cells."""
    x, z = nodes
    a, b = values
    slope = mul(a ^ b, oracle.inverse(x ^ z))  # inverse of a public constant
    eta = a ^ mul(x, slope)
    modulus = (mul(x, z), x ^ z, 1)
    if slope:
        p = (eta ^ mul(x ^ z, slope), slope)
        return ((trim([eta, slope]), ONE), (trim([mul(a, b)]), p)), (2, 1), (slope, slope)
    if eta:
        return (((eta,), ONE), (ZERO, modulus)), (1, 2), (eta, 1)
    return ((modulus, ZERO), (ZERO, ONE)), (3, 0), (1, 1)


def block(nodes, pairs, shifts, counts):
    if len(nodes) == 2 and shifts == (1, 0) and all(a == 1 for a, _ in pairs):
        counts["two_node_bases"] += 1
        return affine_pair(nodes, [b for _, b in pairs])
    if len(nodes) == 1:
        (x,), (residual,) = nodes, pairs
        pivot = min((i for i in range(2) if residual[i]), key=lambda i: (shifts[i], i))
        free = 1 - pivot
        q = residual[pivot]
        matrix, next_shifts, coefficients = [[ZERO, ZERO], [ZERO, ZERO]], list(shifts), [1, 1]
        matrix[pivot][pivot] = (x, 1)
        matrix[free][pivot] = trim([residual[free]])
        matrix[free][free] = (q,)
        next_shifts[pivot] += 1
        coefficients[free] = q
        counts["leaf_zero_residual"] += int(not residual[free])
        return matrix, tuple(next_shifts), tuple(coefficients)

    middle = len(nodes) // 2
    left, next_shifts, left_coeffs = block(nodes[:middle], pairs[:middle], shifts, counts)
    residuals = [tuple(dot(row, vector) for row in eval_mat(left, x))
                 for x, vector in zip(nodes[middle:], pairs[middle:])]
    assert all(a or b for a, b in residuals)
    counts["homogeneous_pairs_transported"] += len(residuals)
    counts["first_component_zero"] += sum(a == 0 for a, _ in residuals)
    right, end_shifts, right_coeffs = block(nodes[middle:], residuals, next_shifts, counts)
    result = multiply_matrices(right, left, counts)
    coefficients = tuple(mul(a, b) for a, b in zip(left_coeffs, right_coeffs))
    for i, (row, degree) in enumerate(zip(result, end_shifts)):
        assert leading(row, shifts) == (degree, i) and row[i][-1] == coefficients[i]
    return result, end_shifts, coefficients


def full_left_conditions(s, p):
    """35 right equations after eliminating all 35 left equations for free."""
    u = tuple(s[:N][::-1])
    t = tuple(b ^ mul(a, oracle.BETA) for a, b in zip(u, s[N:][::-1]))
    # High part gives the Euclidean quotient by X^35+1. The two terms
    # below are linear in the candidate coefficients p for fixed s.
    quotient = times(p, t)[N:]
    return tuple(peval(quotient, y) ^ mul(peval(u, y), peval(p, y)) for y in B)


def recover(s, stats):
    ta = [oracle.t_at(s, x, oracle.BETA) for x in A]
    tb = [oracle.t_at(s, y, 1) for y in B]
    left, shifts, la = block(A, [(1, a) for a in ta], (1, 0), stats)
    left_b = [eval_mat(left, y) for y in B]
    left_det = det(left)
    assert left_det == scale(annihilator(A), mul(*la))
    pairs = [tuple(dot(row, (1, v)) for row in matrix) for v, matrix in zip(tb, left_b)]
    assert all(a or b for a, b in pairs)
    stats["first_component_zero_at_B"] = sum(a == 0 for a, b in pairs)
    stats["right_root_pairs"] = len(pairs)
    right, final, lb = block(B, pairs, shifts, stats)
    assert det(right) == scale(annihilator(B), mul(*lb))
    assert final[1] <= N < final[0]

    # The final merge only needs two entries of a single row at each B node.
    row_scale = mul(la[1], lb[1])
    canonical = oracle.inverse(row_scale)  # one input-dependent field inverse
    outputs = []
    for (u, v), matrix, y in zip(pairs, left_b, B):
        row = [peval(p, y) for p in right[1]]
        assert dot(row, (u, v)) == 0
        actual = dot(row, (matrix[0][1], matrix[1][1]))
        detat = mul(mul(*la), oracle.DELTA)
        # Cross-multiplied rank-one identity. No coordinate chart division.
        assert mul(actual, u) == mul(detat, row[1])
        assert mul(actual, v) == mul(detat, row[0])
        outputs.append(mul(mul(actual, canonical), oracle.inverse(oracle.DELTA)))
    return final[1], outputs, row_scale


@cache
def interpolation_row(nodes, y):
    assert y not in nodes
    product = oracle.foldprod(y ^ x for x in nodes)
    denominator = [mul(y ^ x, oracle.foldprod(x ^ z for z in nodes if z != x)) for x in nodes]
    weights = [mul(product, oracle.inverse(d)) for d in denominator]
    return weights, product


@dataclass
class CarrierBasis:
    nodes: tuple
    drivers: tuple
    carriers: tuple
    shifts: tuple
    lead: tuple
    top: int | None
    rows: tuple

    def at(self, targets, counts, left_affine):
        """Extrapolate rank-one values plus the known top-degree term."""
        # Materialized only in this classical model. All extrapolation after
        # these products is linear with coefficients depending on public nodes.
        counts["lift_products"] += (1 if left_affine else 2) * len(self.rows) * len(self.nodes)
        values = [tuple(mul(r, c) for r in carrier for c in (b, a))
                  for (a, b), carrier in zip(self.drivers, self.carriers)]
        out = []
        for y in targets:
            weights, modulus = interpolation_row(self.nodes, y)
            matrix = [oracle.fold(mul(weight, row[col]) for weight, row in zip(weights, values))
                      for col in range(2 * len(self.rows))]
            if self.top in self.rows:
                matrix[2 * self.rows.index(self.top) + self.top] ^= modulus
            out.append(tuple(tuple(matrix[j:j + 2]) for j in range(0, len(matrix), 2)))
        return out


def carrier_basis(nodes, pairs, shifts, counts, affine_inputs, rows=(0, 1)):
    """Merge using sampled outer products, never a dense polynomial matrix product."""
    if len(nodes) == 2 and affine_inputs and shifts == (1, 0):
        matrix, shifts, lead = affine_pair(nodes, [b for a, b in pairs])
        carriers = tuple(tuple(peval(matrix[i][1], y) for i in rows) for y in nodes)
        top = {(3, 0): 0, (1, 2): 1}.get(shifts)
        return CarrierBasis(nodes, pairs, carriers, shifts, lead, top, rows)
    if len(nodes) == 1:
        residual, = pairs
        pivot = min((i for i in range(2) if residual[i]), key=lambda i: (shifts[i], i))
        shifts = tuple(s + int(i == pivot) for i, s in enumerate(shifts))
        lead = tuple(1 if i == pivot else residual[pivot] for i in range(2))
        carriers = (tuple(int(i != pivot) for i in rows),)
        return CarrierBasis(nodes, pairs, carriers, shifts, lead, pivot, rows)

    m = len(nodes) // 2
    a, b = nodes[:m], nodes[m:]
    left = carrier_basis(a, pairs[:m], shifts, counts, affine_inputs)
    left_at_b = left.at(b, counts, affine_inputs)
    residuals = tuple(tuple(dot(row, v) for row in matrix) for matrix, v in zip(left_at_b, pairs[m:]))
    counts["driver_products"] += (2 if affine_inputs else 4) * len(b)
    right = carrier_basis(b, residuals, left.shifts, counts, False, rows)
    return join_carriers(left, right, pairs, counts)


def join_carriers(left, right, pairs, counts):
    sigma = mul(*left.lead)
    right_on_left = right.at(left.nodes, counts, False)
    a = tuple(tuple(dot(row, vector) for row in matrix)
              for matrix, vector in zip(right_on_left, left.carriers))
    b = tuple(tuple(mul(v, mul(sigma, oracle.foldprod(y ^ x for x in left.nodes))) for v in pair)
              for y, pair in zip(right.nodes, right.carriers))
    counts["left_carrier_products"] += 2 * len(right.rows) * len(a)
    counts["right_carrier_products"] += len(right.rows) * len(b)
    counts["gauge_products"] += 3  # one determinant factor and two leaders
    lead = tuple(mul(a, b) for a, b in zip(left.lead, right.lead))
    top = left.top if left.top == right.top else None
    return CarrierBasis(left.nodes + right.nodes, pairs, a + b, right.shifts, lead, top, right.rows)


def recover_carriers(s, counts):
    pairs_a = tuple((1, oracle.t_at(s, x, oracle.BETA)) for x in A)
    pairs_b = tuple((1, oracle.t_at(s, y, 1)) for y in B)
    left = carrier_basis(tuple(A), pairs_a, (1, 0), counts, True)
    residuals = tuple(tuple(dot(row, v) for row in matrix)
                      for matrix, v in zip(left.at(tuple(B), counts, True), pairs_b))
    counts["driver_products"] += 2 * N
    right = carrier_basis(tuple(B), residuals, left.shifts, counts, False, rows=(1,))
    # At B the top-level left extrapolation is never needed again. Delta
    # cancels because the public interface is P(B)/Delta.
    gauge = mul(left.lead[1], right.lead[1])
    factor = mul(mul(*left.lead), oracle.inverse(gauge))
    counts["gauge_products"] += 3
    counts["terminal_products"] += N
    return right.shifts[1], [mul(factor, pair[0]) for pair in right.carriers], gauge


def packed_oracle(s):
    ta = [oracle.t_at(s, x, oracle.BETA) for x in A]
    tb = [oracle.t_at(s, y, 1) for y in B]
    basis, shifts, _ = affine_pair(A[:2], ta[:2])
    slope = mul(ta[0] ^ ta[1], oracle.inverse(A[0] ^ A[1]))
    eta = ta[0] ^ mul(A[0], slope)
    r = [value ^ eta ^ mul(y, slope) for y, value in zip(B, tb)]
    all_pairs = []
    for y, value, packed in zip(B, tb, r):
        pair = [dot(row, (1, value)) for row in eval_mat(basis, y)]
        if shifts == (3, 0):
            pair.reverse()
        assert pair[0] == packed and any(pair)
        all_pairs.extend(pair)
    return [eta, slope] + ta[2:] + r, all_pairs, shifts


def fixture(out, name, nq, nb, rows):
    rows = list(rows)
    qw, bw = (nq + 7) // 8, (nb + 7) // 8
    with (out / f"{name}.bin").open("wb") as stream:
        stream.write(struct.pack("<IIII", len(rows), nq, nb, WIDTH))
        for q, expected, b, phase in rows:
            stream.write(q.to_bytes(qw, "little"))
            stream.write(expected.to_bytes(qw, "little"))
            stream.write(b.to_bytes(bw, "little"))
            stream.write(bytes([phase]))


def force_first_values(s, desired):
    """Adjust only the constant and linear coefficients of W, for gate tests."""
    da, dz = [oracle.t_at(s, x, oracle.BETA) ^ v for x, v in zip(A[:2], desired)]
    slope = mul(da ^ dz, oracle.inverse(A[0] ^ A[1]))
    result = s.copy()
    result[-2] ^= slope
    result[-1] ^= da ^ mul(slope, A[0])
    return result


def solve_square(matrix, rhs):
    rows = [list(row) + [value] for row, value in zip(matrix, rhs)]
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        inv = oracle.inverse(rows[i][i])
        rows[i] = [mul(v, inv) for v in rows[i]]
        for j, row in enumerate(rows):
            if j != i:
                rows[j] = [v ^ mul(row[i], c) for v, c in zip(row, rows[i])]
    return [row[-1] for row in rows]


def fixed_projection_collision():
    """Two legal inputs collapse if the first outgoing B[1] word replaces its input."""
    x0, x1 = A[:2]
    y0, y1 = B[:2]
    eta = y0 ^ x0 ^ x1
    m0 = mul(y0 ^ x0, y0 ^ x1)
    u0 = mul(m0, oracle.inverse(y0 ^ y1))
    wanted = [eta ^ x0, eta ^ x1, u0 ^ eta ^ y0]
    locations = [(x0, oracle.BETA), (x1, oracle.BETA), (y0, 1), (y1, 1)]
    rng = random.Random(0xA25B)
    while True:
        roots = rng.sample(range(1, F), 4)
        columns = [oracle.moments([x], [1]) for x in roots]
        matrix = [[oracle.t_at(col, p, opposite) for col in columns] for p, opposite in locations]
        first, second = [solve_square(matrix, wanted + [x]) for x in (0, 1)]
        if first and second and all(first) and all(second):
            break
    samples = [oracle.moments(roots, amplitudes) for amplitudes in (first, second)]
    outputs = []
    for raw in samples:
        _, pairs, shifts = packed_oracle(raw)
        a, b, c, d = pairs[:4]
        assert shifts == (2, 1) and a == u0 and b
        outputs.append([mul(a, d) ^ mul(b, c), mul(y0 ^ y1, d)])
    assert outputs[0][0] == outputs[1][0] and outputs[0][1] != outputs[1][1]
    return samples, {"roots": roots, "amplitudes": [first, second], "right_values": outputs}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(0x20261211)
    source = []
    audit = {"legal_inputs": 0, "errors": 0, "weights": {}, "sum": Counter(), "max": Counter(),
             "carrier_product_schedule": Counter()}
    gauge_examples = []
    delta_inverse = oracle.inverse(oracle.DELTA)
    for weight in range(N + 1):
        for mode in range(8):
            roots, amps = oracle.case(rng, weight, mode)
            s = oracle.moments(roots, amps)
            p = oracle.loc(roots)
            stats = Counter()
            w, values, gauge = recover(s, stats)
            assert w == weight
            assert values == [mul(peval(p, y), delta_inverse) for y in B]
            assert not any(full_left_conditions(s, p))
            carrier_counts = Counter()
            assert recover_carriers(s, carrier_counts) == (w, values, gauge)
            audit["carrier_product_schedule"].update(carrier_counts)
            audit["legal_inputs"] += 1
            audit["sum"].update(stats)
            audit["max"] |= stats
            source.append(s)
            if len(gauge_examples) < 6 and gauge not in gauge_examples:
                gauge_examples.append(gauge)
        audit["weights"][weight] = 8
    audit["output_gauges_first_distinct"] = gauge_examples
    audit["carrier_products_mean"] = sum(audit["carrier_product_schedule"].values()) / audit["legal_inputs"]

    # Include the three cell boundaries and arbitrary 70-word states.
    collision_inputs, audit["fixed_projection_collision"] = fixed_projection_collision()
    for s in collision_inputs:
        assert recover_carriers(s, Counter()) == recover(s, Counter())
    raw = [list(s) for s in source] + collision_inputs
    for _ in range(64):
        s = [rng.randrange(F) for _ in range(2 * N)]
        raw.extend(force_first_values(s, values) for values in
                   ((0, 0), (1, 1), (0, 1), (1, 0), (363, 2774)))
    charts, packed, query, undo, continued, continued_undo, phases, frontier = ([] for _ in range(8))
    cell_counts = Counter()
    pivot_counts = Counter()
    for s in raw:
        origin = oracle.pack(s)
        frame, pairs, shifts = packed_oracle(s)
        cell_counts[str(shifts)] += 1
        transformed = oracle.pack(frame)
        u = s[:N][::-1]
        t = [w ^ mul(a, oracle.BETA) for a, w in zip(s[:N], s[N:])]
        charts.append((origin, oracle.pack(t + [peval(u, y) for y in B]), 0, 0))
        packed.append((origin, transformed, 0, 0))
        target = rng.randrange(F)
        flags = (int(shifts == (1, 2)) << 880) | (int(shifts == (3, 0)) << 881)
        query.append((origin | target << 864, transformed | ((target ^ pairs[1]) << 864) | flags, 0, 0))
        undo.append((origin | target << 864, origin | target << 864, 0, 0))
        b0, b1 = pairs[:2], pairs[2:4]
        if shifts == (3, 0):
            b0, b1 = b0[::-1], b1[::-1]
        pivot = min((i for i in range(2) if b0[i]), key=lambda i: (shifts[i], i))
        pivot_counts[f"{shifts} row {pivot}"] += 1
        successor = [0, 0]
        successor[pivot] = mul(B[0] ^ B[1], b1[pivot])
        successor[1 - pivot] = mul(b0[pivot], b1[1 - pivot]) ^ mul(b0[1 - pivot], b1[pivot])
        continued.append((origin, transformed | (oracle.pack(successor) << WIDTH), 0, 0))
        dirty = origin | (rng.getrandbits(24) << WIDTH)
        continued_undo.append((dirty, dirty, 0, 0))
        mask = oracle.public_mask(rng, WIDTH, len(phases))
        sign = ((mask & oracle.pack(pairs)).bit_count() & 1)
        phases.append((origin, origin, mask, sign))
        rows = [mul(pairs[0], b) ^ mul(pairs[1], a)
                for a, b in zip(pairs[2::2], pairs[3::2])]
        mask = oracle.public_mask(rng, 12 * (N - 1), len(frontier))
        frontier.append((origin, origin, mask, (mask & oracle.pack(rows)).bit_count() & 1))

    test_cases = dict(whole_left_chart=(840, 0, charts), packed_two_points=(840, 0, packed),
                      query_first_right=(882, 0, query), query_first_right_undo=(882, 0, undo),
                      consume_first_right=(889, 0, continued), consume_first_right_undo=(889, 0, continued_undo),
                      packed_pair_mask=(880, WIDTH + 1, phases),
                      nonpivot_frontier_mask=(889, 12 * (N - 1) + 1, frontier))
    scale, scale_undo = [], []
    for gauge in range(F):
        first = rng.getrandbits(WIDTH // 2)
        values = [rng.randrange(F) for _ in range(N)]
        origin = first | (oracle.pack(values) << (WIDTH // 2)) | (gauge << WIDTH)
        canonical = [mul(v, oracle.inverse(gauge or 1)) for v in values]
        expected = first | (oracle.pack(canonical) << (WIDTH // 2)) | (gauge << WIDTH)
        scale.append((origin, expected, 0, 0))
        scale_undo.append((origin, origin, 0, 0))
    test_cases.update(final_scale=(889, 0, scale), final_scale_undo=(889, 0, scale_undo))
    for name, (nq, nb, rows) in test_cases.items():
        fixture(args.out, name, nq, nb, rows)
    audit.update(gate_fixture_count={key: len(rows) for key, (_, _, rows) in test_cases.items()},
                 packed_cells=cell_counts, right_pivot_branches=pivot_counts)
    (args.out / "reference.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    main()
