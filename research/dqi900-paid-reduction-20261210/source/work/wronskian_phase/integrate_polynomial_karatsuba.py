"""Build a complete 450f1500 descendant with packed Karatsuba products."""

import argparse
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from polynomial_karatsuba import bits, parse
from jet_product_karatsuba import jet_terms


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "work/fda-paid"))
from compose_signed_delta import sections
from phase_projection import read_rows, read_shared_parent, save_delta
from score_exact_predicates import ANCESTOR_BLOB, measure_module

BASE = "450f1500218049101c46a842715ce7131f2b0439083adb68e9922dc3b6499dce"
ARCHIVE = ROOT / "work/wronskian_phase/integrated-complete-low"
STEM = "GVQCC_900Q_450f1500_integrated"
BUILD = "packed-karatsuba"
BODY_START = 410342
SEAMS = 200833699
WIRING = ROOT / "work/fda-paid/compact659-selected/two.log"
PROJECT = ROOT.with_name(ROOT.name + "-4")
ENGINE = ROOT / "work/fda-paid/native_multichart_gray.dll"
STOCK = ROOT / "work/dqi-315072/native_gray.dll"
WINDOWS = (
    (17136813, 17163814), (17244222, 17270742), (17359166, 17386271),
    (17463573, 17490881), (17553737, 17580517), (17630665, 17657540),
)


def map_boundaries(delta, wanted):
    targets = sorted(set(wanted))
    with ZipFile(delta) as source:
        header = json.loads(source.read("manifest.json"))
        hunks = iter(sections(source, 1))
        hunk = next(hunks, None)
        difference = 0
        coordinates = {}
        for position in targets:
            while hunk and hunk[1] <= position:
                lo, hi, replacement = hunk
                difference += len(replacement) - hi + lo
                hunk = next(hunks, None)
            if hunk and hunk[0] < position < hunk[1]:
                raise ValueError(f"Cannot map cut inside an original splice at {position}")
            coordinates[position] = position + difference
    if header["sha256"] != BASE:
        raise ValueError("Expected the integration delta for 450f1500")
    return coordinates


def active_cut(rows, offset, first, last):
    left = first - offset
    right = last - offset
    if rows[left][0] != 49 or rows[right][0] != 49:
        raise ValueError("A pinned polynomial endpoint is no longer CCX")
    before = set(rows[left][1:3])
    while left and rows[left-1][0] == 33 and rows[left-1][2] in before:
        left -= 1
    after = set(rows[right][1:3])
    target = rows[right][3]
    right += 1
    while right < len(rows):
        opcode, a, b, _, _, _ = rows[right]
        if opcode != 33 or (b not in after and a != target):
            break
        right += 1
    return offset + left, offset + right, rows[left:right]


def archived_products(path):
    from audit_basis import Tape
    import mmap

    with path.open("rb") as handle:
        storage = mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ)
        source = Tape(storage, len(storage))
        boundaries = [p for a, b in WINDOWS for p in (a-90, b+110)]
        geometry = source.geometry(boundaries)
        for a, b in WINDOWS:
            lo, hi = a-90, b+110
            begin, end, rows = active_cut(list(read_rows(source, lo, hi, geometry)), lo, a, b)
            tensor = parse(rows)
            if len(tensor.terms) != 282:
                raise ValueError("Expected the packed 282-CCX product")
            terms, result = jet_terms(tensor)
            yield begin, end, tensor, terms, result


def replacement(tensor, terms):
    from replay659 import Ops, small
    from polynomial_karatsuba import dual_vectors, parity_sum

    # Route the new quadratic terms after the exact linear frame of the parent.
    # Input coordinates may be live across a neighbouring Clifford rewrite.
    inverses = dual_vectors(tensor.linear)
    inverse_rows = [sum(((c >> j) & 1) << i for i, c in enumerate(inverses))
                    for j in range(900)]
    ops = Ops()
    touched = sorted({q for j, row in enumerate(tensor.linear) if row != 1 << j
                      for q in (*bits(row), j)})
    remap = {wire: j for j, wire in enumerate(touched)}
    matrix = [sum(1 << remap[k] for k in bits(tensor.linear[j])) for j in touched]
    linear_ops = []
    for j in range(len(matrix)):
        pivot = next(i for i in range(j, len(matrix)) if matrix[i] >> j & 1)
        if pivot != j:
            linear_ops.append((34, touched[j], touched[pivot]))
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
        for i in range(len(matrix)):
            if i != j and matrix[i] >> j & 1:
                matrix[i] ^= matrix[j]
                linear_ops.append((33, touched[j], touched[i]))
    for code, a, b in reversed(linear_ops):
        ops.op(code, a, b)

    def transfer(left, right, output):
        left = list(bits(parity_sum(inverse_rows, left)))
        right = list(bits(parity_sum(inverse_rows, right)))
        output = list(bits(output))
        if not output or len(set((*left, *right, *output))) != len(left)+len(right)+len(output):
            raise ValueError("The polynomial's physical input/target frames overlap")
        parities = [(q, w[0]) for w in (left, right) for q in w[1:]]
        spread = [(output[0], q) for q in output[1:]]
        for a, b in (*parities, *spread):
            ops.op(33, a, b)
        ops.op(49, left[0], right[0], output[0])
        for a, b in reversed((*parities, *spread)):
            ops.op(33, a, b)

    for row in terms:
        transfer(*row)
    return small("packed Karatsuba polynomial product", ops, False)


def bind_parts(tape, coordinates, products):
    from jet_product_karatsuba import certify
    from half_bezout_karatsuba import zip_operations
    from polynomial_karatsuba import physical_value
    from replay659 import Piece

    subsections = []
    rows = []
    patches = []
    intervals = [(coordinates[a]-SEAMS, coordinates[b]-SEAMS) for a, b, *_ in products]
    geometry = tape.geometry([0, len(tape.ops), *(p for c in intervals for p in c)])
    cursor = 0
    for (lo, hi), (a, b, original, terms, report) in zip(intervals, products, strict=True):
        old = parse(list(read_rows(tape, lo, hi, geometry)))
        if len(old.terms) != len(original.terms):
            raise ValueError("The integrated parent altered the packed paid stage")
        if old.frames != original.frames:
            certify(old, terms, tuple(range(48)), tuple(range(48, 96)))
        subsections.append(Piece("decoder", tuple(tape.planes[j+1][geometry[cursor][j]:geometry[lo][j]]
                                                  for j in range(9)), False))
        new = replacement(old, terms)
        emitted = parse(list(zip_operations(new)))
        actual_inputs = tuple(range(48)), tuple(range(48, 96))
        a_mask, b_mask = (sum(1 << q for q in wires) for wires in actual_inputs)
        non_local = any(a & ~a_mask or b & ~b_mask
                        for tensor in (old,emitted) for a,b,_ in tensor.frames)
        if non_local or emitted.linear != old.linear or any(
                physical_value(emitted, 1 << x, 1 << y) != physical_value(old, 1 << x, 1 << y)
                for x in actual_inputs[0] for y in actual_inputs[1]):
            raise ValueError("The emitted polynomial gates differ from the physical parent")
        subsections.append(new)
        patches.append((lo, hi, new))
        rows.append(dict(body_window=[a-SEAMS-BODY_START, b-SEAMS-BODY_START],
                         parent_window=[lo+SEAMS, hi+SEAMS], parent_paid=len(old.terms),
                         new_paid=len(terms), new_ops=new.sizes[0], **report))
        cursor = hi
    subsections.append(Piece("decoder", tuple(tape.planes[j+1][geometry[cursor][j]:geometry[len(tape.ops)][j]]
                                              for j in range(9)), False))
    return subsections, rows, patches, geometry


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def run(args):
    measure = measure_module(args.project)
    import compact659
    from replay659 import Circuit, FoldedRuntime, official_both, tape_digest
    from integrate_long_range import STATE_KEYS

    args.out.mkdir(parents=True, exist_ok=True)
    # The body coordinates in the old body archive sit after 410342 instructions
    # in the tail shared by the compacted two-seam layouts.
    products = [(SEAMS+BODY_START+a, SEAMS+BODY_START+b, *data)
                for a, b, *data in archived_products(args.decoder)]
    print("POLYNOMIAL_BLOCKS", len(products), flush=True)
    coordinates = map_boundaries(args.delta, [pc for a, b, *_ in products for pc in (a,b)])
    tape, alias, root = read_shared_parent(args.parent, WIRING, expected_sha=BASE, expected_bytes=None)
    if tape_digest(root, alias) != BASE:
        raise ValueError("The parsed 450f1500 serializes differently")
    tail, windows, patches, geometry = bind_parts(tape, coordinates, products)
    candidate = Circuit(alias, [*root.pieces[:-1], *tail], {}, width=root.num_bits)
    if candidate.num_qubits != 900 or len(candidate) > compact659.OP_LIMIT:
        raise ValueError("The whole ledger exceeds a circuit limit")
    digest = tape_digest(candidate, alias)
    build = dict(sha256=digest, parent_sha256=BASE, width=candidate.num_qubits,
                 instructions=len(candidate), parent_instructions=len(root), classical_bits=candidate.num_bits,
                 static_paid=candidate.counts.num_toffoli_like,
                 parent_static_paid=root.counts.num_toffoli_like, windows=windows)
    measure.json_write(args.out/"build.json", build)
    print("FULL_KMB", json.dumps({k: v for k,v in build.items() if k != "windows"}), flush=True)

    prior = json_read(ARCHIVE/"paired.json")["candidate"]
    fixtures = [(dict(panel="ordinary", sample_seed=row["sample_seed"]),
                 measure.ordinary(int(row["sample_seed"])), int(row["measurement_seed"])) for row in prior]
    make_runtime = lambda circuit: FoldedRuntime(ENGINE, circuit, scored_only=True,
                                                  fuse_gray=True, extra_seams=True)
    runtime = make_runtime(candidate)
    selected = compact659.evaluate(candidate, runtime, fixtures, measure, min(args.workers, 4))
    paired = dict(shots=1024, parent_sha256=BASE, sha256=digest, parent=prior, candidate=selected,
                  reference_paid=sum(r["paid"] for r in prior)/1024,
                  candidate_paid=sum(r["paid"] for r in selected)/1024,
                  mismatches=[j for j,(r,n) in enumerate(zip(prior, selected, strict=True))
                              if any(r[key]!=n[key] for key in STATE_KEYS)])
    measure.json_write(args.out/"paired.json", paired)
    print("NATIVE", json.dumps({k: v for k,v in paired.items() if k not in ("parent","candidate")}), flush=True)
    if paired["mismatches"]:
        raise ValueError("The candidate changed a paired quantum output")
    if args.stock:
        after = compact659.evaluate(candidate, FoldedRuntime(STOCK,candidate,scored_only=False,fuse_gray=False),
                                    fixtures[:1], measure, 1)[0]
        before = json_read(ARCHIVE/"unfused-paired.json")["after"]
        if any(after[k] != before[k] for k in STATE_KEYS):
            raise ValueError("Unfused Native disagrees with the exact paired states")
        measure.json_write(args.out/"unfused.json", dict(before=before, after=after))
    if args.artifact:
        path = args.out/f"GVQCC_900Q_{digest[:8]}_{BUILD}.kmb.zst"
        if path.exists():
            import hashlib
            import zstandard as zstd

            with path.open("rb") as source:
                with zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(source) as stream:
                    stored = hashlib.file_digest(stream, "sha256").hexdigest()
        else:
            stored = tape_digest(candidate, alias, path)
        if stored != digest:
            raise ValueError("Serialized KMB digest changed")
    if args.delta_artifact:
        path = args.out/f"GVQCC_900Q_{digest[:8]}_{BUILD}_delta.zip"
        if not path.is_file():
            save_delta(path, args.parent, root, candidate, build, patches, geometry)
    if args.parent_error_replay:
        prior_errors = json_read(ARCHIVE/"official-failures-paired.json")["after"]
        same_seeds = [(dict(panel="parent official ordinary replay", salt=row["salt"], start=row["start"],
                            sample_seed=row["sample_seed"]), measure.ordinary(int(row["sample_seed"])),
                       int(row["measurement_seed"])) for row in prior_errors]
        replayed = compact659.evaluate(candidate, runtime, same_seeds, measure, 2)
        for before, after in zip(prior_errors, replayed, strict=True):
            if any(before[k] != after[k] for k in STATE_KEYS):
                raise ValueError("The packed polynomial rewrites changed an inherited official error")
        measure.json_write(args.out/"parent-errors.json", dict(parent=prior_errors, candidate=replayed))
    if args.official:
        result = official_both(runtime, candidate, digest, args.out, args.workers,
                               ("", "notebook-verification"), paid_limit=None)
        print("OFFICIAL", str(result), flush=True)
    if args.candidate_error_replay:
        failed = []
        for label in ("default", "notebook"):
            for line in (args.out/f"{label}.jsonl").read_text(encoding="utf-8").splitlines():
                row = json.loads(line)
                if row["value"] or row["phase"]:
                    failed.append(dict(row,salt_label=label))
        matched = [(dict(panel="candidate official ordinary replay", salt=row["salt_label"],
                         start=row["start"], sample_seed=row["sample_seed"]),
                    measure.ordinary(int(row["sample_seed"])), int(row["measurement_seed"]))
                   for row in failed]
        baseline = compact659.evaluate(root, make_runtime(root), matched, measure, 4)
        replayed = compact659.evaluate(candidate, runtime, matched, measure, 4)
        for observed, old, new in zip(failed, baseline, replayed, strict=True):
            if any(old[k] != new[k] for k in STATE_KEYS) or (
                    observed["value"], observed["phase"]) != (new["value"], new["phase"]):
                raise ValueError("The official errors differ after a paired reconstruction")
        measure.json_write(args.out/"candidate-errors.json",
                           dict(compared_batches=len(matched), parent=baseline, candidate=replayed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--project", type=Path, default=PROJECT)
    parser.add_argument("--decoder", type=Path, default=ANCESTOR_BLOB)
    parser.add_argument("--parent", type=Path, default=ROOT/"outputs"/(STEM+".kmb.zst"))
    parser.add_argument("--delta", type=Path, default=ARCHIVE/(STEM+"_delta.zip"))
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--official", action="store_true")
    parser.add_argument("--stock", action="store_true")
    parser.add_argument("--artifact", action="store_true")
    parser.add_argument("--delta-artifact", action="store_true")
    parser.add_argument("--parent-error-replay", action="store_true")
    parser.add_argument("--candidate-error-replay", action="store_true")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
