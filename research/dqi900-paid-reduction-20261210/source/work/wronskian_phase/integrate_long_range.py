"""Compose the 900Q long-range CNOT and physical Bézout/Wronskian changes."""

import argparse
from bisect import bisect_right
from collections import Counter
import gzip
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

from full_residue_phase import BODY_START, HERE, PARENT, ROOT, PREVIOUS, emit_candidate, measure_module
from half_bezout_karatsuba import (NORMALIZER_PRODUCTS, linear_map, replace, tensor_region,
                                  tensor_signature, zip_operations)
import long_range_products as lr


LOW_PAID = "b4841daf722e9b03a5f57279c03fda9bd95852bbae644f111b5422004459c40c"
KARATSUBA = "a88fc6e22a4822d79b0d6401e2f356b042896821bf95d15175bdf153112a112f"
LOW_RUN = HERE / "long-range-products-20261211-092739"
EXACT_RUN = ROOT / "work/wronskian_phase/karatsuba-full"
SIGNED_DELTA = HERE / "score-exact-predicates-20261211-105936/GVQCC_900Q_4795d053_signed_delta.zip"
KARATSUBA_DELTA = EXACT_RUN / "GVQCC_900Q_a88fc6e2_half_bezout_karatsuba_delta.zip"
STATE_KEYS = ("input_sha256", "measurement_seed", "quantum_sha256", "raw_phase_bits",
              "value_bits", "error_bits", "mask", "syndrome", "ancilla", "phase")


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def selected_plan(path):
    if path.suffix == ".zip":
        with ZipFile(path) as archive:
            return {lr.Site(**row) for row in json.loads(gzip.decompress(archive.read("selected.json.gz")))}
    with gzip.open(path, "rt", encoding="utf-8") as compressed:
        return {lr.Site(**row) for row in json.load(compressed)}


def read_delta(path, root, alias, tape, sha):
    with ZipFile(path) as archive:
        return lr.merge(root, alias, tape, archive, sha)


def overlay_math(cheap, signed, karatsuba):
    keyed = {(a, b): piece for a, b, piece in karatsuba}
    for a, b, piece in signed:
        copied = keyed.pop((a, b), None)
        if copied is None or copied.planes != piece.planes:
            raise ValueError(f"The Karatsuba delta did not carry the signed ancestor at {a}")
    math = [(a, b, piece) for (a, b), piece in keyed.items()]
    combined = sorted([*cheap, *math], key=lambda entry: entry[:2])
    if any(b > c for (_, b, _), (c, _, _) in zip(combined, combined[1:])):
        raise ValueError("The lower-paid predicate delta overlaps the new arithmetic")
    return combined, len(math)


def certified_arithmetic(tape, patches):
    """Allow commutation across identical complete linear/quadratic maps."""
    ranges = {(BODY_START+pc, BODY_START+pc+326) for pc in NORMALIZER_PRODUCTS}
    arithmetic = {(a, b): piece for a, b, piece in patches if (a, b) in ranges}
    if set(arithmetic) != ranges:
        raise ValueError("Missing one of the measured Karatsuba windows")
    shapes = tape.geometry([pc for interval in ranges for pc in interval])
    for (a, b), piece in arithmetic.items():
        rebuilt = replace(list(lr.phases.read_rows(tape, a, b, shapes)))
        if rebuilt.planes != piece.planes:
            raise ValueError(f"Arithmetic substitution differs from the certified gate map at {a}")
    return sorted(ranges)


def compress_arithmetic(piece):
    """Cancel CNOTs in the new basis changes and check the entire map again."""
    from replay659 import Ops, small

    rows = list(zip_operations(piece))
    pairs = {}
    read = [-1] * 900
    write = [-1] * 900
    removed = set()
    for pc, (code, a, b, t, _, _) in enumerate(rows):
        if code == 33:
            earlier = pairs.get((a, b), -1)
            if earlier >= 0 and read[b] < earlier and write[a] < earlier:
                removed.update((earlier, pc))
                del pairs[a, b]
            else:
                pairs[a, b] = pc
            read[a], write[b] = pc, pc
        elif code == 34:
            read[a] = read[b] = write[a] = write[b] = pc
        else:
            read[a] = read[b] = write[t] = pc
    if not removed:
        return piece, 0

    retained = [row for i, row in enumerate(rows) if i not in removed]
    if (linear_map(rows) != linear_map(retained) or
            tensor_signature(tensor_region(rows)) != tensor_signature(tensor_region(retained))):
        raise ValueError("The internal CNOT cancellations changed an arithmetic map")
    ops = Ops()
    for row in retained:
        ops.op(*row)
    return small("Karatsuba with fewer CNOTs", ops, False), len(removed)


def reapply_cnot(proposed, tape, patches):
    certified = certified_arithmetic(tape, patches)
    # These complete subcircuits have no measurements, classical writes or
    # internal branch transitions. Their basis permutations agree on all
    # states, including on the changed target at an intervening CNOT.
    # Do not replace individual endpoints inside these subcircuits.
    opaque = set(certified)
    sites, available = lr.choose_sites(proposed, [p for p in patches if p[:2] not in opaque], min_span=8)
    starts = [a for a, b in certified]

    def clashes(pc):
        i = bisect_right(starts, pc)-1
        return i >= 0 and pc < certified[i][1]

    intact = [s for s in sites if not clashes(s.start) and not clashes(s.end)]
    inside = sum(any(s.start < a and b <= s.end for a, b in certified) for s in intact)
    optimized, saved = [], 0
    for a, b, piece in patches:
        if (a, b) in opaque:
            piece, reduction = compress_arithmetic(piece)
            saved += reduction
        optimized.append((a, b, piece))
    return intact, available, inside, optimized, saved


def check_old_failures(args, circuit, runtime, measure):
    """Keep the original b484 salt witnesses and their measurement seeds."""
    import compact659

    prior = [row["after"] for row in json_read(args.low_run / "official-error-pairs.json")]
    pairs = [(dict(panel="prior official failure", salt=r["salt"], start=r["start"],
                   sample_seed=r["sample_seed"]), measure.ordinary(int(r["sample_seed"])),
              int(r["measurement_seed"])) for r in prior]
    selected = compact659.evaluate(circuit, runtime, pairs, measure, min(4, args.workers))
    introduced = corrected = 0
    for old, new in zip(prior, selected, strict=True):
        if old["input_sha256"] != new["input_sha256"] or old["measurement_seed"] != new["measurement_seed"]:
            raise ValueError("An earlier failure replay changed the input or measurement seed")
        old_bits, new_bits = (int(r["error_bits"], 16) for r in (old, new))
        introduced += (new_bits & ~old_bits).bit_count()
        corrected += (old_bits & ~new_bits).bit_count()
    measure.json_write(args.out / "prior-b484-error-replay.json", dict(reference_sha256=LOW_PAID,
                      compared_batches=len(pairs), introduced=introduced, corrected=corrected,
                      before=prior, after=selected))


def pair_ordinary(args, older, reference, candidate, measure):
    import compact659
    from replay659 import FoldedRuntime

    cached = json_read(args.low_run / "paired-ordinary.json")
    if cached["summary"]["sha256"] != LOW_PAID:
        raise ValueError("Unexpected lower-paid Native baseline")
    exact = json_read(args.exact_run / "paired.json")
    if exact["shots"] != 1024 or exact["mismatches"]:
        raise ValueError("Unexpected Karatsuba Native record")
    prior = dict(low=cached["after"], exact=exact["candidate"])
    fixtures = [(dict(panel="ordinary", sample_seed=r["sample_seed"]),
                 measure.ordinary(int(r["sample_seed"])), int(r["measurement_seed"]))
                for r in prior["low"]]
    if len(fixtures) != 4:
        raise ValueError("Expected four ordinary 256-shot Native batches")
    scored = lambda circuit: FoldedRuntime(args.engine, circuit, scored_only=True,
                                            fuse_gray=True, extra_seams=True)
    new = compact659.evaluate(candidate, scored(candidate), fixtures, measure, min(args.workers, 4))
    for name, rows in prior.items():
        if any(any(row[k] != got[k] for k in STATE_KEYS) for row, got in zip(rows, new, strict=True)):
            raise ValueError(f"The ordinary Native comparison differs from {name}")
    for previous, got in zip(prior[args.profile], new, strict=True):
        if previous["paid"] != got["paid"] or previous["counts"] != got["counts"]:
            raise ValueError("The CNOT arithmetic or score gate counts changed")
    shots = 256 * len(fixtures)
    average = {key: sum(row["paid"] for row in rows) / shots for key, rows in (prior | {"candidate": new}).items()}

    # The accelerated simulator folds Clifford blocks. Run the original
    # Native path as well, for direct counts of the Clifford and HMR gates.
    stock = lambda circuit: FoldedRuntime(args.stock_engine, circuit, scored_only=False, fuse_gray=False)
    before = compact659.evaluate(reference, stock(reference), fixtures[:1], measure, 1)[0]
    after = compact659.evaluate(candidate, stock(candidate), fixtures[:1], measure, 1)[0]
    if any(before[k] != after[k] or after[k] != new[0][k] for k in STATE_KEYS):
        raise ValueError("The unfused Native state agrees with neither the parent nor the scored run")
    keep = ("CCX", "CCZ", "CSWAP", "HMR")
    if any(before["counts"][op] != after["counts"][op] for op in keep):
        raise ValueError("The Clifford replacements changed the paid or measurement schedule")
    differences = {op: (after["counts"][op]-before["counts"][op])/256 for op in (*keep, "CX", "X")}
    paired = dict(shots=shots, reference_sha256=older, average_paid=average,
                  state_mismatches=0, low=prior["low"], exact=prior["exact"], candidate=new)
    measure.json_write(args.out / "paired.json", paired)
    measure.json_write(args.out / "unfused-paired.json", dict(shots=256, before=before, after=after,
                                                               mean_gate_changes=differences))
    print("NATIVE", json.dumps(dict(shots=shots, average_paid=average, gate_changes=differences)), flush=True)
    return scored(candidate)


def run(args):
    import compact659
    measure = measure_module(args.project)
    from replay659 import FoldedRuntime, official_both, tape_digest

    args.out.mkdir(parents=True, exist_ok=False)
    tape, alias, root = lr.phases.read_shared_parent(args.parent, args.layout)
    karatsuba, patches = read_delta(args.karatsuba_delta, root, alias, tape, KARATSUBA)
    retired = 0
    if args.profile == "low":
        with ZipFile(args.cheap_delta or BytesIO(lr.github_file(lr.BASE_ARCHIVE))) as archive:
            cheap, cheap_patches = lr.merge(root, alias, tape, archive, lr.REFERENCE)
        _, signed = read_delta(args.signed_delta, root, alias, tape, PREVIOUS)
        patches, math_count = overlay_math(cheap_patches, signed, patches)
        if math_count != 4026 + len(NORMALIZER_PRODUCTS):
            raise ValueError("The lower-paid variant omitted a Wronskian or Karatsuba change")
        # The temporary classical bits of the Wronskian splices were allocated
        # above the signed variant. The lower-paid prefix is smaller still.
        wronskian_private = karatsuba.num_bits - 23
        if cheap.num_bits > wronskian_private:
            raise ValueError("The lower-paid decoder reuses the Wronskian's private bits")
        reference, _ = emit_candidate(tape, alias, root, patches, karatsuba.num_bits)
        if reference.counts.num_toffoli_like != cheap.counts.num_toffoli_like:
            raise ValueError("The imported algebra changes the paid count of the lower-paid base")
        retired = len(signed)
        older = LOW_PAID
    else:
        reference = karatsuba
        older = KARATSUBA

    proposed = args.out / "commutation-candidates.txt"
    if args.candidates:
        proposed = args.candidates
    else:
        lr.scan(tape, proposed)
    sites, available, span_arithmetic, patches, local_savings = reapply_cnot(proposed, tape, patches)
    historic = selected_plan(args.historic_plan or (args.low_run / "selected.json.gz"))
    retained = len(set(sites) & historic)
    if not sites or not retained:
        raise ValueError("No earlier long-range CNOT rewrite could be certified on this branch")
    candidate, edits, geometry = lr.combine(tape, alias, root, reference, patches, sites)
    digest = tape_digest(candidate, alias)
    long_savings = sum(site.saved_ops for site in sites)
    expected_ops = long_savings + local_savings
    expected_paid = sum(site.paid for site in sites)
    if len(candidate) != len(reference)-expected_ops:
        raise ValueError("The rebuilt full circuit did not realize the certified CNOT savings")
    if candidate.counts.num_toffoli_like != reference.counts.num_toffoli_like-expected_paid:
        raise ValueError("The rebuilt paid count differs from the certified count")
    if candidate.num_qubits != 900 or len(candidate) > compact659.OP_LIMIT or candidate.num_bits > compact659.BIT_LIMIT:
        raise ValueError("The fused circuit exceeds an official limit")
    build = dict(sha256=digest, parent_sha256=PARENT, comparison_sha256=older,
                 prior_cnot_sha256=LOW_PAID, algebra_sha256=KARATSUBA, profile=args.profile,
                 instructions=len(candidate), pre_commutation_instructions=len(reference),
                 instructions_saved=expected_ops, long_range_instruction_savings=long_savings,
                 arithmetic_instruction_savings=local_savings,
                 static_paid=candidate.counts.num_toffoli_like,
                 width=candidate.num_qubits, classical_bits=candidate.num_bits,
                 prior_signed_hunks_not_used=retired, wronskian_sites=4026,
                 field_products_replaced=len(NORMALIZER_PRODUCTS), available_sites=available,
                 sites=len(sites), b484_sites_retained=retained, b484_total_sites=len(historic),
                 sites_crossing_certified_arithmetic=span_arithmetic,
                 variants=dict(Counter(s.mode for s in sites)), max_span=max(s.span for s in sites))
    measure.json_write(args.out / "build.json", build)
    with gzip.open(args.out / "selected.json.gz", "wt", encoding="utf-8", compresslevel=5) as ledger:
        json.dump([vars(s) for s in sites], ledger, separators=(",", ":"))
    print("INTEGRATED", json.dumps(build), flush=True)
    if args.inspect:
        return

    runtime = pair_ordinary(args, older, reference, candidate, measure)
    check_old_failures(args, candidate, runtime, measure)
    name = f"GVQCC_900Q_{digest[:8]}_integrated"
    lr.phases.save_delta(args.out / f"{name}_delta.zip", args.parent, root, candidate, build, edits, geometry)
    del sites, historic, edits, geometry
    if tape_digest(candidate, alias, args.out / f"{name}.kmb.zst") != digest:
        raise ValueError("The serialized artifact differs from the Native circuit")
    official_both(runtime, candidate, digest, args.out, args.workers,
                  ("", "notebook-verification"), paid_limit=None)

    # Replay only genuine failures from normal official sampling.
    from score_exact_predicates import collect
    found = {(r["salt_label"],r["start"]): r for key in ("value", "phase") for r in collect(args.out,key)}
    if found:
        fixtures = [(dict(panel="ordinary official failure", salt=salt, start=start,
                          sample_seed=r["sample_seed"]), measure.ordinary(int(r["sample_seed"])),
                     int(r["measurement_seed"])) for (salt,start),r in found.items()]
        baseline = FoldedRuntime(args.engine, reference, scored_only=True, fuse_gray=True, extra_seams=True)
        before = compact659.evaluate(reference, baseline, fixtures, measure, min(4, args.workers))
        after = compact659.evaluate(candidate, runtime, fixtures, measure, min(4, args.workers))
        for original, prior, new in zip(found.values(), before, after, strict=True):
            if any(prior[k] != new[k] for k in STATE_KEYS) or any(new[k] != original[k] for k in ("phase", "value", "paid")):
                raise ValueError("The inherited official failure did not reproduce exactly")
        measure.json_write(args.out / "official-failures-paired.json", dict(sha256=digest,
                           compared_batches=len(found), before=before, after=after))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--profile", choices=("low", "exact"), default="low")
    parser.add_argument("--parent", type=Path, default=ROOT / "outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--layout", type=Path, default=HERE / "compact659-selected/two.log")
    parser.add_argument("--low-run", type=Path, default=LOW_RUN)
    parser.add_argument("--exact-run", type=Path, default=EXACT_RUN)
    parser.add_argument("--signed-delta", type=Path, default=SIGNED_DELTA)
    parser.add_argument("--karatsuba-delta", type=Path, default=KARATSUBA_DELTA)
    parser.add_argument("--cheap-delta", type=Path)
    parser.add_argument("--candidates", type=Path)
    parser.add_argument("--historic-plan", type=Path)
    parser.add_argument("--engine", type=Path, default=HERE / "native_multichart_gray.dll")
    parser.add_argument("--stock-engine", type=Path, default=ROOT / "work/dqi-315072/native_gray.dll")
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--inspect", action="store_true")
    run(parser.parse_args())
