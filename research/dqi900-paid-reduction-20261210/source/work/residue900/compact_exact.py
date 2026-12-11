"""Apply the verified classical command reductions to the exact 56db8889 decoder."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from reuse_full import STATE, archive


def deletion_recipe(builder, reference):
    from compact_charts import GRAY_CHANGE
    from transfer_command_reduction import unnecessary_resets

    shorter, _ = unnecessary_resets(builder)
    old = np.frombuffer(builder.reset.planes[7], '<u4')
    new = np.frombuffer(shorter.planes[7], '<u4')
    omitted = np.flatnonzero(~np.isin(old,new)).tolist()
    if len(omitted)!=len(old)-len(new):
        raise ValueError("workspace reset destinations are ambiguous")
    offsets=[0]*9
    deletions={str(i):[] for i in range(1,10)}

    def omit(column,first,stride,count,skip,width):
        if width:
            deletions[str(column+1)].append([offsets[column]+first,stride,count,skip,width])

    for part in reference.pieces:
        if part is reference.pieces[1]:
            for column,size in enumerate(part.sizes):
                omit(column,0,size,1,0,size)
        if part is builder.reset:
            for index in omitted:
                omit(0,index,1,1,0,1)
                omit(7,4*index,4,1,0,4)
        if part is builder.exact:
            baseline=builder.geometry[builder.begin]
            for first,_,count in builder.ranges:
                origin=builder.geometry[first+GRAY_CHANGE]
                omit(0,origin[0]-baseline[0],63,count-1,2,1)
                omit(7,origin[7]-baseline[7],244,count-1,8,4)
                omit(8,origin[8]-baseline[8],244,count-1,4,4)
        offsets=[left+right for left,right in zip(offsets,part.sizes,strict=True)]
    return deletions


def run(args):
    sys.path.insert(0, str(args.source.resolve()))
    from compact_charts import Builder, Circuit, FoldedRuntime, PARENT, PARENT_FILE, Piece, measure
    from compact_charts import official_both, read_parent, tape_digest
    from phase_connector_audit import DELTA_SHA, ENGINE, SHA, SOURCE
    from transfer_command_reduction import compact, read_delta, verified_delta

    args.out.mkdir(parents=True, exist_ok=True)
    builder = Builder(read_parent(PARENT_FILE))
    original = builder.circuit((0, -1), (4096, 4096))
    if tape_digest(original, builder.tape) != PARENT:
        raise ValueError("the original circuit SHA-256 changed")
    manifest, edits = read_delta((SOURCE/"reconstruction.zip").read_bytes(), DELTA_SHA, SHA)
    reference = verified_delta(builder, original, manifest, edits)
    del original
    q, m, a = measure.official.validate_registers(reference, measure.SPEC)
    interface = measure.km.array(q), measure.km.array(m), a
    if args.audit:
        recorded = json.loads((args.out/"build.json").read_text(encoding="utf-8"))
        batches = []
        for label,salt in (("default",""),("notebook","notebook-verification")):
            rows=measure.read_lines(args.out/f"{label}.jsonl")
            expected=measure.seed_pairs(recorded["sha256"],salt)
            if [(row["start"],int(row["sample_seed"]),int(row["measurement_seed"])) for row in rows]!=expected:
                raise ValueError("official seeds changed")
            batches.extend(dict(salt=label,**row) for row in rows if row["value"] or row["phase"])
    elif args.resume:
        batches = []
    else:
        batches = [r for label in ("default", "notebook")
                   for r in measure.read_lines(SOURCE/f"{label}.jsonl")[:args.batches]]

    def matched(circuit, runtime):
        def one(src):
            seed = int(src["measurement_seed"])
            vectors = measure.ordinary(int(src["sample_seed"]))
            return dict(start=src["start"], measurement_seed=src["measurement_seed"], sample_seed=src["sample_seed"],
                        **measure.raw_batch(runtime, circuit, interface, *vectors, seed, capture_state=True))
        with ThreadPoolExecutor(max_workers=2) as pool:
            return list(pool.map(one, batches))

    old = matched(reference, FoldedRuntime(ENGINE, reference, scored_only=True, extra_seams=True)) if batches else []
    if any(a[k] != b[k] for a, b in zip(old, batches, strict=True) for k in ("paid", "phase", "value")):
        raise ValueError("the parent does not match the pinned Native rows")
    # The existing compactor edits the backing planes in place, after measuring the reference.
    deletions = deletion_recipe(builder, reference)
    optimized, removed = compact(builder, reference)
    parts = []
    compaction_seams = 0
    for part in optimized.pieces:
        if part.name == "short Gray comparators":
            name = "seam" if compaction_seams == 0 else f"seam-part-short-{compaction_seams}"
            parts.append(Piece(name, part.planes, part.classical))
            compaction_seams += 1
        else:
            parts.append(part)
    circuit = Circuit(builder.tape, parts, {}, reference.num_bits)
    digest = tape_digest(circuit, builder.tape)
    record = dict(sha256=digest, parent_sha256=SHA, qubits=circuit.num_qubits,
                  parent_instructions=len(reference), instructions=len(circuit),
                  static_paid=circuit.counts.num_toffoli_like, classical_bits=circuit.num_bits, removed=removed)
    manifest = dict(record, deletions=deletions,
                    sizes={str(i+1):sum(part.sizes[i] for part in circuit.pieces) for i in range(9)})
    measure.json_write(args.out/"rebuild.json",manifest)
    print("FULL", record, flush=True)
    runtime = FoldedRuntime(ENGINE, circuit, scored_only=True, extra_seams=True)
    if args.resume:
        saved=read_saved(args.out/"build.json")
        if saved["sha256"]!=digest:
            raise ValueError("cannot resume an official run with a changed KMB")
        official_both(runtime,circuit,digest,args.out,args.workers,("","notebook-verification"),paid_limit=None)
        return
    after = matched(circuit, runtime)
    keys = (*STATE, "paid", "counts")
    if any(a[k] != b[k] for a,b in zip(old,after,strict=True) for k in keys):
        raise ValueError("the compaction changed the matched circuit output or paid gates")
    if args.audit:
        if digest!=recorded["sha256"]:
            raise ValueError("official compaction artifact did not reproduce")
        for stored,current in zip(batches,after,strict=True):
            if any(stored[k]!=current[k] for k in ("paid","value","phase")):
                raise ValueError("official error batch differs from the full replay")
        pairs=[dict(salt=r["salt"],parent=p,candidate=c) for r,p,c in zip(batches,old,after,strict=True)]
        measure.json_write(args.out/"official-error-pairs.json",pairs)
        print("ERROR PAIRS",[(r["salt"],r["parent"]["start"],r["parent"]["value"],r["parent"]["phase"])
                            for r in pairs],flush=True)
        return
    shots = 256 * len(after)
    pair = dict(shots=shots, mean_paid=sum(r["paid"] for r in after)/shots, parent=old, candidate=after)
    measure.json_write(args.out/"paired.json", pair)
    print("PAIRED", shots, pair["mean_paid"], flush=True)
    record["file"] = archive(circuit, builder.tape, args.out, digest, label="classical_compaction")
    measure.json_write(args.out/"build.json", record)
    if args.official:
        official_both(runtime, circuit, digest, args.out, args.workers, ("", "notebook-verification"), paid_limit=None)


def read_saved(path):
    return json.loads(path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--batches", type=int, default=2)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--official", action="store_true")
    p.add_argument("--audit", action="store_true")
    p.add_argument("--resume", action="store_true")
    run(p.parse_args())
