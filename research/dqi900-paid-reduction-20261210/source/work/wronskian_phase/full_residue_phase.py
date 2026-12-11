"""Replace the complete DQI residue-phase walk with the square-root pairing."""

import argparse
from dataclasses import dataclass
from functools import cache
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "work/fda-paid"))

from long_range_products import merge
from phase_projection import PARENT, read_rows, read_shared_parent, save_delta
from score_exact_predicates import HERE, emit_candidate, measure_module
from residues import gf


PREVIOUS = "4795d0536811e452c1f962d500a7efdab9e0a812eaf035aa7a48c815d8c7cfcd"
BODY_START = 410342
WORD_BITS = 12
PRIVATE_BITS = 2 * WORD_BITS - 1


@dataclass(frozen=True)
class Cell:
    swaps_in: tuple
    parity_in: tuple
    parity_out: tuple
    swaps_out: tuple
    amplitude: tuple


def linear(columns, word):
    result = 0
    for j in range(WORD_BITS):
        if word >> j & 1:
            result ^= columns[j]
    return result


def transpose(rows):
    return tuple(sum(((value >> i) & 1) << j for j, value in enumerate(rows))
                 for i in range(WORD_BITS))


@cache
def matrices(encoding=None):
    from emit_three_exact import row_ops

    encoding = encoding or tuple(1 << j for j in range(WORD_BITS))
    # The inverse of the new physical map is encoding ∘ square. Reduce its
    # augmented row matrix to synthesize the forward map in place.
    dual_rows = tuple(linear(encoding, gf.pw(1 << j, 2)) for j in range(WORD_BITS))
    rows = [row | (1 << (i+WORD_BITS)) for i, row in enumerate(transpose(dual_rows))]
    for j in range(WORD_BITS):
        pivot = next((i for i in range(j, WORD_BITS) if rows[i] >> j & 1), None)
        if pivot is None:
            raise ValueError("The measured physical encoding is singular")
        rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(WORD_BITS):
            if i != j and rows[i] >> j & 1:
                rows[i] ^= rows[j]
    sqrt_rows = tuple(row >> WORD_BITS for row in rows)
    for a, value in enumerate(transpose(sqrt_rows)):
        for j in range(WORD_BITS):
            pulled = sum(((row >> j) & 1) << i for i, row in enumerate(dual_rows))
            if ((value & pulled).bit_count() & 1) != (a == j):
                raise ValueError("The mask is not dual to the field square root")
    if any(linear(transpose(sqrt_rows), word) != gf.pw(1 << j, 2048)
           for j, word in enumerate(encoding)):
        raise ValueError("The forward map does not square-root the physical input basis")
    return row_ops(sqrt_rows), row_ops(dual_rows)


def extract(window, start, stop):
    phase, = (i for i in range(start, stop) if window[i][0] == 48)
    port = window[phase][3]
    parity = lambda i: window[i][0] == 161 and window[i][2] == port
    left = next((i for i in range(phase-1,-1,-1) if parity(i)), None)
    right = next((i for i in range(phase+1,len(window)) if parity(i)), None)
    if left is None or right is None:
        raise ValueError("Missing amplitude contraction")
    a, b = left, right
    while a > 0 and parity(a-1):
        a -= 1
    while b+1 < len(window) and parity(b+1):
        b += 1
    fanin, fanout = tuple(range(a,left+1)), tuple(range(right,b+1))
    forward = tuple(window[i] for i in fanin)
    if forward != tuple(window[i] for i in reversed(fanout)):
        raise ValueError("The amplitude contraction does not uncompute symmetrically")
    amplitude = (port, *dict.fromkeys(row[1] for row in forward))
    if len(set(amplitude)) != WORD_BITS:
        raise ValueError("The amplitude is not a twelve-wire word")
    choose = lambda i: window[i][0] == 162 and window[i][1] == port and window[i][2] in amplitude
    sw = [i for i in range(fanin[0]) if choose(i)][-11:]
    unsw = [i for i in range(fanout[-1]+1, len(window)) if choose(i)][:11]
    if (len(sw) != 11 or tuple(window[i][2] for i in sw) != amplitude[1:] or
        tuple(window[i] for i in sw) != tuple(window[i] for i in reversed(unsw))):
        raise ValueError("The conditional amplitude swaps do not match")
    protected = set(amplitude)
    replaced = set(sw) | set(unsw) | set(fanin) | set(fanout) | {phase}
    if any(protected.intersection(window[i][1:1+((window[i][0] >> 4) & 3)])
           for i in range(sw[0], unsw[-1]+1) if i not in replaced):
        raise ValueError("Another quantum operation touches the amplitude during phase selection")
    for a, b in zip((*sw, *fanin), (*reversed(unsw), *reversed(fanout)), strict=True):
        condition = window[a][5] & 0x7fffffff
        if any(row[0] & 64 and row[4] == condition for row in window[a+1:b]):
            raise ValueError("A classical condition is updated before its inverse quantum routing")
    return Cell(tuple(sw), tuple(fanin), tuple(fanout), tuple(unsw), amplitude)


def splice(window, shape, private, root_frame, dual_frame):
    from replay659 import Ops, small

    flags = tuple(range(private, private+11))
    mask = tuple(range(private+11, private+PRIVATE_BITS))
    quantum = shape.amplitude
    ops = Ops()
    captures = dict(zip(shape.swaps_in, flags, strict=True))
    dropped = set((*shape.parity_in, *shape.parity_out, *shape.swaps_out))
    for i in range(shape.swaps_in[0], shape.swaps_out[-1]+1):
        if i in captures:
            ops.set(captures[i])
            ops.cx(window[i][5], captures[i])
            continue
        if i == shape.parity_in[0]:
            # Transpose the old controlled routing onto the public parity.
            ops.set(mask[0], 1)
            targets = dict(zip(quantum[1:], mask[1:], strict=True))
            for dest in mask[1:]:
                ops.set(dest)
            for index in shape.parity_in:
                row = window[index]
                ops.cx(row[5], targets[row[1]])
            for flag, dest in reversed(list(zip(flags, mask[1:], strict=True))):
                ops.push(flag)
                ops.swap(mask[0], dest)
                ops.pop()
            for swap, a, b in dual_frame:
                (ops.swap if swap else ops.cx)(mask[a], mask[b])

            # Evaluate the transformed public linear form on a physical sqrt word.
            for swap, a, b in root_frame:
                ops.op(34 if swap else 33, quantum[a], quantum[b])
            for flag, coefficient, wire in zip(flags, mask[1:], quantum[1:], strict=True):
                ops.set(flag)
                ops.cx(coefficient, flag)
                ops.op(192, m=flag, c=mask[0])
                ops.op(193, m=mask[0], c=flag)
                ops.op(192, m=coefficient, c=flag)
                ops.op(162, quantum[0], wire, c=flag)
            for coefficient, wire in zip(mask[1:], quantum[1:], strict=True):
                ops.op(161, wire, quantum[0], c=coefficient)
        elif i == shape.parity_out[0]:
            for coefficient, wire in reversed(list(zip(mask[1:], quantum[1:], strict=True))):
                ops.op(161, wire, quantum[0], c=coefficient)
            for flag, wire in reversed(list(zip(flags, quantum[1:], strict=True))):
                ops.op(162, quantum[0], wire, c=flag)
            for swap, a, b in reversed(root_frame):
                ops.op(34 if swap else 33, quantum[a], quantum[b])
            for bit in (*flags, *mask):
                ops.set(bit)
        if i not in dropped:
            ops.op(*window[i])
    return small("square-root Wronskian residue", ops, False)


def find_cells(tape, path, body_start=BODY_START):
    scan = [(body_start+a, body_start+b+1) for a, b, *_ in np.loadtxt(path, dtype=int).tolist()]
    windows = [(max(body_start, start-200), min(len(tape.ops), stop+135)) for start, stop in scan]
    geometry = tape.geometry([pc for interval in windows for pc in interval])
    previous = 0
    for index, ((start, stop), (lo, hi)) in enumerate(zip(scan, windows, strict=True)):
        rows = list(read_rows(tape, lo, hi, geometry))
        try:
            cell = extract(rows, start-lo, stop-lo)
        except ValueError as error:
            raise ValueError(f"Phase site {index} at {start}: {error}") from error
        begin, end = lo+cell.swaps_in[0], lo+cell.swaps_out[-1]+1
        if begin < previous:
            raise ValueError("Consecutive phase sites overlap")
        previous = end
        yield begin, end, rows, cell


def run(args):
    import compact659
    from score_error_controls import genuine_failures

    measure = measure_module(args.project)
    from replay659 import FoldedRuntime, official_both, tape_digest

    args.out.mkdir(parents=True, exist_ok=True)
    tape, alias, original = read_shared_parent(args.parent, HERE / "compact659-selected/two.log")
    if args.inspect:
        for i, _ in enumerate(find_cells(tape, args.cells), 1):
            if i % 1024 == 0:
                print(i, "phase sites checked", flush=True)
        print(i, "phase sites checked", flush=True)
        return
    with ZipFile(args.signed_delta) as archive:
        reference, prior_edits = merge(original, alias, tape, archive, PREVIOUS)
    cells = list(find_cells(tape, args.cells))
    if args.encoded_bases:
        calibrations = json.loads(args.encoded_bases.read_text(encoding="utf-8"))["cells"]
        if len(calibrations) != len(cells):
            raise ValueError("The physical encoding is missing some phase cells")
        encodings = [tuple(site.get("basis_columns", ())) for site in calibrations]
        if any(len(matrix) != WORD_BITS for matrix in encodings):
            raise ValueError("A physical encoding is unresolved")
    else:
        encodings = [None] * len(cells)
    edited = [(lo, hi, splice(rows, shape, reference.num_bits, *matrices(encoding)))
              for (lo, hi, rows, shape), encoding in zip(cells, encodings, strict=True)]
    patches = sorted([*edited, *prior_edits])
    if any(b > c for (_, b, _), (c, _, _) in zip(patches, patches[1:])):
        raise ValueError("The square-root phase overlaps a previous decoder change")
    candidate, geometry = emit_candidate(tape, alias, original, patches, reference.num_bits+PRIVATE_BITS)
    assert candidate.num_qubits == 900 and len(candidate) <= compact659.OP_LIMIT
    assert candidate.num_bits <= compact659.BIT_LIMIT
    assert candidate.counts.num_toffoli_like == reference.counts.num_toffoli_like
    sha = tape_digest(candidate, alias)
    build = dict(sha256=sha, parent_sha256=PARENT, comparison_sha256=PREVIOUS,
                 width=candidate.num_qubits, instructions=len(candidate), classical_bits=candidate.num_bits,
                 static_paid=candidate.counts.num_toffoli_like, phase_sites=len(edited),
                 measured_residue_basis=bool(args.encoded_bases))
    measure.json_write(args.out / "build.json", build)
    print(json.dumps(build), flush=True)

    folder = args.reference_receipts or args.signed_delta.parent
    ordinary = json.loads((folder / "counterfactuals.json").read_text(encoding="utf-8"))
    ordinary = ordinary["implementations"]["exact_signed_only"]["rows"][:4]
    previous = genuine_failures(folder / "exact-signed-official")
    panels = [*ordinary, *previous]
    fixtures = [(r, measure.ordinary(int(r["sample_seed"])), int(r["measurement_seed"])) for r in panels]
    results = []
    for circuit in (reference, candidate):
        with_runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", circuit, scored_only=True,
                                     fuse_gray=True, extra_seams=True)
        results.append(compact659.evaluate(circuit, with_runtime, fixtures, measure, args.workers))
    for before, after in zip(*results, strict=True):
        keys = ("input_sha256", "quantum_sha256", "mask", "raw_phase_bits", "paid", "counts")
        mismatch = [key for key in keys if before[key] != after[key]]
        if mismatch:
            raise ValueError(f"Full-circuit comparison disagrees on {mismatch}")
    measure.json_write(args.out / "paired.json", dict(sha256=sha, panels=len(fixtures),
                                                      reference=results[0], candidate=results[1]))
    print("Matched complete circuit shots", 256*len(fixtures), flush=True)
    delta = args.out / f"GVQCC_900Q_{sha[:8]}_wronskian_residue_delta.zip"
    if not delta.exists():
        save_delta(delta, args.parent, original, candidate, build, patches, geometry)
    if args.kmb:
        if tape_digest(candidate, alias, args.kmb) != sha:
            raise ValueError("The serialized KMB differs from the verified circuit")
    if args.official:
        runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", candidate, scored_only=True,
                                fuse_gray=True, extra_seams=True)
        official_both(runtime, candidate, sha, args.out, args.workers,
                      ("", "notebook-verification"), paid_limit=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "signed_delta", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--parent", type=Path, default=ROOT / "outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--cells", type=Path, default=ROOT / "work/norm900/baseline-phase-cells.tsv")
    parser.add_argument("--encoded-bases", type=Path)
    parser.add_argument("--reference-receipts", type=Path, help="Original paired and official receipt directory")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--kmb", type=Path)
    parser.add_argument("--inspect", action="store_true")
    parser.add_argument("--official", action="store_true")
    run(parser.parse_args())
