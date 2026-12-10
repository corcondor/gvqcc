"""Distribute public-mask ordering across three coordinates under the KMB cap."""
import argparse
import gc
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np

from audit_basis import PIN, load_baseline
from coin_check import check as check_coins
from paired_projection import Chart, KEYS, BIT_LIMIT, OP_LIMIT, Projector, assemble, evaluate


HERE = Path(__file__).resolve().parent
WORK = HERE.parent
BASE = "2f09ae73e50ab5418bb9febdd6e87da249af620837f37bd75c9064b8abfb748b"
SORTS = frozenset(range(9))
POLICIES = (
    ("rotation-1", "shift", 1, (2,5,8), (2,5)),
    ("keep-frobenius", "shift", 1, (8,), (4,)),
    ("reciprocal-keep-frobenius", "reciprocal", 0, (8,), (4,)),
    ("reciprocal", "reciprocal", 0, (2,5,8), (2,5)),
    ("rotation-137", "shift", 137, (1,4,7), (1,4)),
    ("rotation-7", "shift", 7, (0,3,6), (0,3)),
    ("rotation-777", "shift", 777, (3,6), (0,)),
    ("rotation-1-b", "shift", 1, (0,4,8), (4,8)),
)


def partials(seam, ranges, drop, cache):
    from replay659 import Piece

    lo = (0, 0, 0)
    stop = (len(seam.planes[0]), len(seam.planes[7])//4, len(seam.planes[8])//4)
    pieces = []

    def keep(start, end):
        if start[0] == end[0]:
            return
        key = start, end
        if key not in cache:
            code = seam.planes[0][start[0]:end[0]]
            m = seam.planes[7][4*start[1]:4*end[1]]
            c = seam.planes[8][4*start[2]:4*end[2]]
            name = f"seam-part-{start[0]}-{end[0]}"
            cache[key] = Piece(name, (code, *seam.planes[1:7], m, c), True)
        pieces.append(cache[key])

    for index, section in enumerate(ranges):
        if index in drop:
            keep(lo, section[:3])
            lo = section[3:]
    keep(lo, stop)
    return pieces


def candidate(tape, baseline, shared, projection, policy, part_cache, histogram):
    from replay659 import Circuit, Ops, small
    from emit_three_exact import compare

    label, mode, shift, drop_b, keep_c = policy
    chart_c = Chart(mode, shift, shared["masks"], shared["syndrome"])
    a, seam, save_a, b, _, _, prefix, store, decoder, _ = baseline.pieces
    winner = shared["winner"]
    extra = baseline.num_bits
    count, best = shared["count_begin"], shared["best_count"]
    cache = shared["cache"]

    def choose(bit, previous=None):
        result = Ops()
        compare(result, best, count, bit, shared["equal"], shared["diff"])
        result.push(bit)
        if previous is None:
            for j in range(12):
                result.set(best+j)
                result.cx(count+j, best+j)
        else:
            result.set(previous)
        for i, source in enumerate(shared["snapshots"]):
            result.set(cache+i)
            result.cx(source, cache+i)
        result.pop()
        return result

    input_c = Ops()
    for i in range(shared["work_start"], shared["private_end"]):
        input_c.set(i)
    chart_c.prepare(input_c, shared["project_masks"])

    def transform(reverse=False):
        result = Ops()
        for flag, chart in ((winner, shared["second_chart"]), (extra, chart_c)):
            result.push(flag)
            chart.transform(result, shared["scratch"], reverse)
            result.pop()
            if reverse:
                result.set(flag)
        return result

    b_parts = partials(seam, projection.sort_ranges, drop_b, part_cache)
    c_parts = partials(seam, projection.sort_ranges, SORTS.difference(keep_c), part_cache)
    parts = [a, seam, save_a, b, *b_parts, small("choose-b", choose(winner)), small("input-c", input_c),
             *c_parts, small("choose-c", choose(extra, winner)), small("transform", transform(), False),
             prefix, store, decoder, small("restore", transform(True), False)]
    total = sum(len(part.planes[0]) for part in parts)
    if total > OP_LIMIT or extra+1 > BIT_LIMIT:
        print(f"{label}: {total:,} instructions; outside the limit", flush=True)
        return None
    return Circuit(tape, parts, histogram, extra+1, baseline.bit_map)


def differences(before, after, m):
    output = []
    for old, new in zip(before, after, strict=True):
        if any(old[k] != new[k] for k in ("measurement_seed", "input_sha256")):
            raise ValueError("added coordinate changed the prepared inputs or measurement seed")
        introduced = np.flatnonzero(m.unpack_hex(new["error_bits"]) & ~m.unpack_hex(old["error_bits"]))
        output.append(dict(panel=old["panel"], before=old, after=new, new_error_lanes=introduced.tolist(),
                           equal={key: old[key] == new[key] for key in KEYS}))
    return output


def average(rows):
    return [sum(row[side]["paid"] for row in rows)/(256*len(rows)) for side in ("before", "after")]


def admitted(rows):
    return all(not r["new_error_lanes"] and not r["after"]["mask"] for r in rows)


def main(args):
    coins = check_coins(args.stock, args.engine)
    tape, _ = load_baseline(args.project)
    tape.h, tape.m = tape.header[1:], tape.source
    sys.path[:0] = [str(WORK / "dqi-315072/rebase"), str(WORK / "dqi-315072")]
    from replay659 import FoldedRuntime, official_both, tape_digest
    import measure
    import measure_port
    from port_ledger import comparisons

    if version("kickmix") != "1.0.0" or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError("the official evaluator or KickMix changed")
    if args.witnesses:
        measure_port.OLD_PAIRS = args.witnesses
    args.out.mkdir(parents=True, exist_ok=True)
    def runtime(circuit):
        return FoldedRuntime(args.engine, circuit, scored_only=True, fuse_gray=True, extra_seams=True)

    standard = list(comparisons())
    extra = [(dict(panel="independent ordinary", sample_seed=str(202612101501+i)),
              measure.ordinary(202612101501+i), 58431671+19*i) for i in range(4)]
    cases = standard + extra
    original = Projector(tape, args.projector)
    try:
        pinned = assemble(tape, original, 0, "frobenius")
        if tape_digest(pinned, tape) != BASE:
            raise ValueError("failed to reproduce the complete 2f09ae73 baseline")
        print("SHA verified", BASE, flush=True)
        reference = evaluate(pinned, runtime(pinned), cases, measure, args.workers)
        parent_static_paid, parent_ops = pinned.counts.num_toffoli_like, len(pinned)
        del pinned
    finally:
        original.close()

    projection = Projector(tape, args.projector, nested_carry=True)
    try:
        if len(projection.sort_ranges) != 9:
            raise ValueError(f"expected 9 ordering stages, found {len(projection.sort_ranges)}")
        shared = {}
        baseline = assemble(tape, projection, 0, "frobenius", shared)
        compacted = evaluate(baseline, runtime(baseline), cases, measure, args.workers)
        if any(any(a[key] != b[key] for key in (*KEYS, "paid")) for a,b in zip(reference,compacted,strict=True)):
            raise ValueError("nested-carry increment differs from the pinned circuit")
        measure.json_write(args.out / "compact-check.json", dict(original_ops=parent_ops, nested_ops=len(baseline),
                           unchanged_batches=len(cases), checks=[{k: row[k] for k in (*KEYS, "paid")}
                                                                  for row in compacted]))
        print("nested-carry baseline", len(baseline), "sort lengths",
              [r[3]-r[0] for r in projection.sort_ranges], flush=True)
        stats_cache, piece_cache = {}, {}
        ruled = []
        for policy in POLICIES:
            study = candidate(tape, baseline, shared, projection, policy, piece_cache, stats_cache)
            if study is None:
                ruled.append(dict(policy=policy, reason="instruction limit"))
                continue
            with_state = runtime(study)
            found = differences(reference[:2], evaluate(study, with_state, standard[:2], measure, args.workers), measure)
            delta = average(found)
            ruled.append(dict(policy=policy, ops=len(study), matched512=delta, new_errors=sum(len(r["new_error_lanes"]) for r in found)))
            print(policy[0], len(study), delta, ruled[-1]["new_errors"], flush=True)
            del with_state, study
            gc.collect()
        measure.json_write(args.out / "screen.json", ruled)

        for row in sorted((r for r in ruled if r.get("new_errors") == 0), key=lambda x: x["matched512"][1]):
            if row["matched512"][1] >= row["matched512"][0]:
                break
            study = candidate(tape, baseline, shared, projection, row["policy"], piece_cache, stats_cache)
            active = runtime(study)
            evaluated = evaluate(study, active, cases, measure, args.workers)
            paired = differences(reference, evaluated, measure)
            independent = average(paired[-4:])
            if not admitted(paired) or independent[1] >= independent[0]:
                print("rejected in confirmation", row["policy"][0], independent, flush=True)
                measure.json_write(args.out / f"rejected-{row['policy'][0]}.json", paired)
                continue
            check = (0, 6, 7)
            stock = evaluate(study, FoldedRuntime(args.stock, study, scored_only=False, fuse_gray=False),
                             [cases[k] for k in check], measure, 3)
            if any(any(a[key] != evaluated[k][key] for key in (*KEYS, "paid")) for k,a in zip(check,stock,strict=True)):
                raise ValueError("unfused replay differs from accelerated replay")
            digest = tape_digest(study, tape)
            if study.counts.num_toffoli_like != parent_static_paid:
                raise ValueError("static paid changed in the reused decoder")
            record = dict(sha256=digest, parent_sha256=BASE, decoder_sha256=PIN, policy=row["policy"],
                          width=study.num_qubits, bits=study.num_bits, ops=len(study),
                          static_paid=study.counts.num_toffoli_like, matched512=average(paired[:2]),
                          independent1024=independent, continued2048=average(paired[:8]), measurement_rng=coins)
            measure.json_write(args.out / "build.json", record)
            measure.json_write(args.out / "paired.json", paired)
            measure.json_write(args.out / "stock.json", stock)
            print("confirmed candidate", json.dumps(record), flush=True)
            if args.output and tape_digest(study, tape, args.output) != digest:
                raise ValueError("written circuit differs")
            if args.reference:
                refs = [json.loads(line) for line in args.reference.read_text(encoding="utf-8").splitlines()][:2]
                panel = [(dict(panel="315.792k shared input", sample_seed=r["sample_seed"]),
                          measure.ordinary(int(r["sample_seed"])), int(r["measurement_seed"])) for r in refs]
                on_reference = evaluate(study, active, panel, measure, args.workers)
                for old,new in zip(refs,on_reference,strict=True):
                    if old["input_sha256"] != new["input_sha256"]:
                        raise ValueError("shared 315.792k comparison has different inputs")
                measure.json_write(args.out / "compare-315792.json", [dict(reference=a, candidate=b)
                                    for a,b in zip(refs,on_reference,strict=True)])
            if args.official:
                official_both(active, study, digest, args.out, args.workers, ("", "notebook-verification"), paid_limit=None)
            return
        print("no three-coordinate policy met both regression gates", flush=True)
    finally:
        projection.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--stock", type=Path, default=WORK / "dqi-315072/native_gray.dll")
    parser.add_argument("--engine", type=Path, default=HERE / "native_multichart_gray.dll")
    parser.add_argument("--projector", type=Path, default=HERE / "project_mask.dll")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--witnesses", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--official", action="store_true")
    main(parser.parse_args())
