"""Replace certified GF(4096) products in the physical 900Q normalizer."""

import argparse
from functools import reduce
import json
from operator import xor
from pathlib import Path
from zipfile import ZipFile

from full_residue_phase import (BODY_START, HERE, PARENT, ROOT, emit_candidate, measure_module,
                                merge, read_rows, read_shared_parent, save_delta)
from karatsuba_tensor import apply, forms, invert_columns, multiplication_terms
from residues import gf


REFERENCE = "cb13a9caba60bd178b172f94bd326c375cdd31f4afd5bf8a7b7928c4f13896a0"
ARCHIVE = ROOT / "work/wronskian_phase/full-residue-calibrated"
WIDTH = 900
NORMALIZER_PRODUCTS = (
    16149101, 16149944, 16150786, 16154830, 16178213, 16192445,
    16193275, 16194105, 16194935, 16207235, 16207906, 16220738, 16221386,
)


def bits(word):
    while word:
        bit = word & -word
        yield bit.bit_length() - 1
        word ^= bit


def pack(word, wires):
    return sum(((word >> q) & 1) << i for i, q in enumerate(wires))


def unpack(word, wires):
    return sum(1 << wires[i] for i in bits(word))


def tensor_region(rows):
    """Extract each rank-one contribution and the baseline affine map exactly."""
    linear = [1 << i for i in range(WIDTH)]
    nonlinear = [0] * WIDTH
    sources = []
    for code, a, b, t, _, _ in rows:
        if code == 49:
            if nonlinear[a] or nonlinear[b]:
                raise ValueError("A product uses an earlier nonlinear output as a control")
            sources.append((linear[a], linear[b]))
            nonlinear[t] ^= 1 << (len(sources)-1)
        elif code == 33:
            linear[b] ^= linear[a]
            nonlinear[b] ^= nonlinear[a]
        elif code == 34:
            linear[a], linear[b] = linear[b], linear[a]
            nonlinear[a], nonlinear[b] = nonlinear[b], nonlinear[a]
        else:
            raise ValueError("The product is interrupted by a non-linear-frame operation")
    directions = forms(nonlinear, len(sources))
    return tuple((a, b, t) for (a, b), t in zip(sources, directions, strict=True))


def tensor_signature(terms):
    """Canonical bilinear polynomial of the complete operation on all wires."""
    coefficients = {}
    for a, b, direction in terms:
        for j in bits(a):
            for k in bits(b):
                key = min(j, k), max(j, k)
                coefficients[key] = coefficients.get(key, 0) ^ direction
    return {key: coefficient for key, coefficient in coefficients.items() if coefficient}


def field_map(original):
    left = tuple(bits(reduce(int.__or__, (x for x, _, _ in original), 0)))
    right = tuple(bits(reduce(int.__or__, (y for _, y, _ in original), 0)))
    output = tuple(bits(reduce(int.__or__, (z for _, _, z in original), 0)))
    if {len(left), len(right), len(output)} != {12} or set(left) & set(right):
        raise ValueError("The physical window does not contain two independent 12-bit operands and one product")
    factors = [(pack(a, left), pack(b, right), pack(c, output)) for a, b, c in original]
    matrix = [[reduce(xor, (v for a, b, v in factors if (a >> j) & (b >> k) & 1), 0)
               for k in range(12)] for j in range(12)]
    left_units = tuple(row[0] for row in matrix)
    right_units = tuple(matrix[0])
    left_inverse, right_inverse = invert_columns(left_units), invert_columns(right_units)

    def physical_product(a, b):
        return reduce(xor, (matrix[i][j] for i in bits(a) for j in bits(b)), 0)

    one = matrix[0][0]
    for theta in range(2, 4096):
        r = apply(right_inverse, theta)
        powers = [one]
        for _ in range(12):
            powers.append(physical_product(apply(left_inverse, powers[-1]), r))
        if reduce(xor, (powers[i] for i in bits(0x1053)), 0):
            continue
        basis = tuple(powers[:12])
        inverse = invert_columns(basis)
        field_left = forms([apply(inverse, value) for value in left_units], 12)
        field_right = forms([apply(inverse, value) for value in right_units], 12)
        terms = tuple((unpack(apply(field_left, a), left), unpack(apply(field_right, b), right),
                       unpack(apply(basis, c), output)) for a, b, c in multiplication_terms())
        if tensor_signature(terms) == tensor_signature(original):
            return terms
    raise ValueError("No GF(4096) frame matches all physical basis pairs")


def transformed_form(form, linear):
    for code, a, b, *_ in linear:
        if code == 33 and form >> b & 1:
            form ^= 1 << a
        elif code == 34 and ((form >> a) ^ (form >> b)) & 1:
            form ^= (1 << a) | (1 << b)
    return form


def xor_product(ops, a, b, output):
    """Accumulate one bilinear term, conjugating plain CCX by linear gates."""
    if a == b:
        raise ValueError("Expected two independent forms in a field product")
    p = next(bits(output))
    fanout = [(p, q) for q in bits(output ^ (1 << p))]
    for x, y in fanout:
        if a >> y & 1:
            a ^= 1 << x
        if b >> y & 1:
            b ^= 1 << x
    if (a | b) >> p & 1:
        raise ValueError("The target direction overlaps a product control")
    x = next(bits(a))
    left_gates = [(q, x) for q in bits(a ^ (1 << x))]
    mixed = b >> x & 1
    if mixed:
        b ^= a
    y = next(bits(b))
    right_gates = [(q, y) for q in bits(b ^ (1 << y))]
    gates = fanout + left_gates + right_gates + ([(x, y)] if mixed else [])
    for i, j in gates:
        ops.op(33, i, j)
    ops.op(49, x, y, p)
    for i, j in reversed(gates):
        ops.op(33, i, j)


def replace(rows):
    from replay659 import Ops, small

    original = tensor_region(rows)
    replacement = field_map(original)
    linear = [row for row in rows if row[0] != 49]
    terms = [(transformed_form(a, linear), transformed_form(b, linear), d)
             for a, b, d in replacement]
    if any((form & d).bit_count() & 1 for a, b, _ in terms for form in (a, b) for _, _, d in terms):
        raise ValueError("A final product would change another product's controls")
    ops = Ops()
    for row in linear:
        ops.op(*row)
    for a, b, d in terms:
        xor_product(ops, a, b, d)
    piece = small("quadratic Karatsuba in the half-degree normalizer", ops, False)
    generated = tuple(zip_operations(piece))
    if tensor_signature(tensor_region(generated)) != tensor_signature(original):
        raise ValueError("The emitted gates changed the physical bilinear map")
    if linear_map(generated) != linear_map(rows):
        raise ValueError("The emitted gates changed the surrounding linear map")
    return piece


def zip_operations(piece):
    import numpy as np

    columns = tuple(iter(np.frombuffer(p, dtype="<u4")) for p in piece.planes[1:])
    for code in piece.planes[0]:
        tags = {17: (5,), 33: (3, 4), 34: (3, 4), 49: (0, 1, 2)}
        operands = tuple(int(next(columns[i])) for i in tags[code])
        yield (code, *operands, *(0,) * (5-len(operands)))


def linear_map(rows):
    linear = [1 << i for i in range(WIDTH)]
    for code, a, b, *_ in rows:
        if code == 33:
            linear[b] ^= linear[a]
        elif code == 34:
            linear[a], linear[b] = linear[b], linear[a]
    return linear


def run(args):
    import compact659

    measure = measure_module(args.project)
    from replay659 import FoldedRuntime, official_both, tape_digest

    args.out.mkdir(parents=True, exist_ok=False)
    tape, alias, parent = read_shared_parent(args.parent, args.layout)
    with ZipFile(args.delta) as delta:
        reference, prior = merge(parent, alias, tape, delta, REFERENCE)
    sites = NORMALIZER_PRODUCTS if args.sites is None else tuple(map(int, args.sites))
    ranges = [(pc+BODY_START, pc+BODY_START+326) for pc in sites]
    shape = tape.geometry([cut for interval in ranges for cut in interval])
    edits, examined = [], []
    for start, end in ranges:
        rows = list(read_rows(tape, start, end, shape))
        if sum(row[0] == 49 for row in rows) != 42:
            examined.append(dict(body_pc=start-BODY_START, reason="unexpected product shape"))
            continue
        if any(lo < end and start < hi for lo, hi, _ in prior):
            examined.append(dict(body_pc=start-BODY_START, reason="overlaps an existing edit"))
            continue
        try:
            new = replace(rows)
        except ValueError as error:
            examined.append(dict(body_pc=start-BODY_START, reason=str(error)))
            continue
        edits.append((start, end, new))
        examined.append(dict(body_pc=start-BODY_START, old_ops=len(rows), new_ops=new.sizes[0], products=42))
    measure.json_write(args.out / "normalizer-products.json", examined)
    if not edits:
        raise ValueError("No native Bézout product was replaced")

    patches = sorted([*prior, *edits])
    candidate, geometry = emit_candidate(tape, alias, parent, patches, reference.num_bits)
    if candidate.num_qubits != 900 or len(candidate) > compact659.OP_LIMIT:
        raise ValueError("The complete circuit exceeds the published qubit or operation limit")
    sha = tape_digest(candidate, alias)
    build = dict(sha256=sha, parent_sha256=REFERENCE, width=candidate.num_qubits,
                 instructions=len(candidate), classical_bits=candidate.num_bits,
                 static_paid=candidate.counts.num_toffoli_like, field_products_replaced=len(edits),
                 reference_ops=len(reference), reference_static_paid=reference.counts.num_toffoli_like)
    measure.json_write(args.out / "build.json", build)
    print(json.dumps(build), flush=True)
    if args.inspect:
        return

    rows = json.loads(args.paired_data.read_text(encoding="utf-8"))["candidate"]
    rows = [r for r in rows if r["panel"] == "ordinary"]
    assert len(rows) == 4
    fixtures = [(r, measure.ordinary(int(r["sample_seed"])), int(r["measurement_seed"])) for r in rows]
    results = []
    for circ in (reference, candidate):
        runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", circ, scored_only=True,
                                fuse_gray=True, extra_seams=True)
        results.append(compact659.evaluate(circ, runtime, fixtures, measure, args.workers))
    comparison = ("input_sha256", "quantum_sha256", "mask", "raw_phase_bits", "value_bits")
    mismatches = [key for a, b in zip(*results, strict=True) for key in comparison if a[key] != b[key]]
    average = [sum(row["paid"] for row in result) / (256*len(fixtures)) for result in results]
    pair = dict(shots=256*len(fixtures), reference=results[0], candidate=results[1],
                reference_mean_paid=average[0], candidate_mean_paid=average[1], mismatches=mismatches)
    measure.json_write(args.out / "paired.json", pair)
    print("Same-input Native comparison:", average, "mismatches:", mismatches, flush=True)
    if mismatches:
        raise ValueError("The replacement does not preserve the full-circuit comparison")

    delta = args.out / f"GVQCC_900Q_{sha[:8]}_half_bezout_karatsuba_delta.zip"
    manifest = build | {"parent_sha256": PARENT, "comparison_sha256": REFERENCE}
    save_delta(delta, args.parent, parent, candidate, manifest, patches, geometry)
    artifact = args.out / f"GVQCC_900Q_{sha[:8]}_half_bezout_karatsuba.kmb.zst"
    if tape_digest(candidate, alias, artifact) != sha:
        raise ValueError("The saved circuit SHA differs from the simulated circuit")
    if args.official:
        runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", candidate, scored_only=True,
                                fuse_gray=True, extra_seams=True)
        official_both(runtime, candidate, sha, args.out, args.workers, ("", "notebook-verification"), paid_limit=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--parent", type=Path, default=ROOT / "outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--delta", type=Path, default=ARCHIVE / "GVQCC_900Q_cb13a9ca_wronskian_residue_delta.zip")
    parser.add_argument("--layout", type=Path, default=HERE / "compact659-selected/two.log")
    parser.add_argument("--paired-data", type=Path, default=ARCHIVE / "paired.json")
    parser.add_argument("--sites", type=int, nargs="+")
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--inspect", action="store_true")
    parser.add_argument("--official", action="store_true")
    run(parser.parse_args())
