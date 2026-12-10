"""Build and run the proved 900Q guard on the exact earlier 315,762.90-paid KMB."""
import argparse
import hashlib
import json
import mmap
from pathlib import Path
import sys
from zipfile import ZipFile

HERE = Path("work/fda-paid").resolve()
sys.path.insert(0, str(HERE))
import phase_projection as phases
import compact659

BASE = "a067cf516a5398f0a84e989d65da1a45492fb539b8049ca9ade0e773c96bb6fa"

def build(tape, alias, parent, decoder, plan, rank, flag, projection_builder=phases.circuit_with_projection):
    from replay659 import BODY_SHA, Circuit, Ops, Piece, small, tape_digest

    previous, details, patches, geometry = projection_builder(tape, alias, parent, decoder, rank, flag)
    previous_sha = tape_digest(previous, alias)
    if rank == 10 and flag == 18 and previous_sha != BASE:
        raise ValueError("the 315762.90 baseline was not reproduced")
    if plan["body_sha256"] != BODY_SHA:
        raise ValueError("the proof is bound to a different decoder body")
    bounds, _ = phases.bind(tape, decoder)
    body_start = bounds[0][0] - phases.BOUNDARIES[0][0]
    fresh = previous.num_bits
    proved = 0
    for window in plan["windows"]:
        if not window["proved"]:
            continue
        if any(status != "unsat" for _,status in window["proof"]):
            raise ValueError("the guard plan has an unproved gate")
        for pc, removed, rows in window["edits"]:
            begin, end = body_start+pc, body_start+pc+removed
            if removed and (removed != 1 or int(tape.ops[begin]) != 49):
                raise ValueError("the guard splice no longer matches its CCX")
            emitted = Ops()
            def bit(slot):
                if slot is None:
                    return 0
                local = slot - (1 << 31)
                if not 0 <= local < window["private_bits"]:
                    raise ValueError("a new guard bit escapes its proved allocation")
                return fresh + local
            for raw, qubits, measure, condition in rows:
                emitted.op(raw, *qubits, m=bit(measure), c=bit(condition))
            patches.append((begin, end, small("proved guarded HMR", emitted, False)))
        proved += len(window["proof"])
        fresh += window["private_bits"]
    cuts = tape.geometry([0, len(tape.ops), *(p for a,b,_ in patches for p in (a,b))])
    def unchanged(a,b):
        return Piece("decoder", tuple(tape.planes[i][cuts[a][i-1]:cuts[b][i-1]] for i in range(1,10)),False)
    pieces = list(parent.pieces[:-1])
    cursor = 0
    for begin, end, splice in sorted(patches):
        if cursor > begin:
            raise ValueError("overlapping guards or phase projections")
        pieces.extend((unchanged(cursor,begin),splice))
        cursor = end
    pieces.append(unchanged(cursor,len(tape.ops)))
    result = Circuit(alias,pieces,{},width=fresh)
    digest = tape_digest(result,alias)
    metadata = dict(parent_sha256=phases.PARENT, compared_phase_sha256=previous_sha, sha256=digest,
                    width=result.num_qubits, instructions=len(result), bits=result.num_bits,
                    static_paid=result.counts.num_toffoli_like, proved_ccx=proved, degree=rank, flag_width=flag)
    if len(result)>compact659.OP_LIMIT or result.num_bits>compact659.BIT_LIMIT or result.num_qubits!=900:
        raise ValueError("the complete candidate exceeds the physical limits")
    return result, metadata, patches, cuts

def main(args):
    project = args.project
    sys.path[:0] = [str(compact659.REPLAY), str(compact659.WORK / "dqi-315072"),
                   str(project / "work/900q-score/reuse"), str(project / "work/900q-score/base792"),
                   str(project / "work/900q-score/pr680"), str(project / "work/guarded-uncompute/prior")]
    import measure
    from replay659 import BODY_SHA, FoldedRuntime, official_both, sha, tape_digest
    tape, alias, parent = phases.read_shared_parent(args.parent, args.log)
    if tape_digest(parent,alias)!=phases.PARENT or sha(args.body)!=BODY_SHA:
        raise ValueError("input SHA mismatch")
    with args.body.open("rb") as raw:
        mapped = mmap.mmap(raw.fileno(), 0, access=mmap.ACCESS_READ)
        result, metadata, splices, cuts = build(tape,alias,parent,phases.Tape(mapped,len(mapped)),
                                              json.loads(args.plan.read_text()),args.degree,args.flag)
    print("guarded full circuit",json.dumps(metadata),flush=True)
    input_rows = json.loads(args.reference.read_text(encoding="utf-8"))["after"]
    fixtures = [(dict(panel="guarded same input",sample_seed=row["sample_seed"]),
                measure.ordinary(int(row["sample_seed"])),int(row["measurement_seed"])) for row in input_rows]
    runtime = FoldedRuntime(args.engine,result,scored_only=True,fuse_gray=True,extra_seams=True)
    observed = compact659.evaluate(result,runtime,fixtures,measure,4)
    stock = compact659.evaluate(result,FoldedRuntime(args.stock,result,scored_only=False,fuse_gray=False),fixtures[:1],measure,1)
    if any(observed[0][key]!=stock[0][key] for key in (*compact659.KEYS,"paid")):
        raise ValueError("Native and unfused reports disagree")
    if any(a["input_sha256"]!=b["input_sha256"] or a["measurement_seed"]!=b["measurement_seed"]
           for a,b in zip(input_rows,observed,strict=True)):
        raise ValueError("inputs are not paired")
    count = len(observed)*256
    stats = dict(parent_mean=sum(r["paid"] for r in input_rows)/count,mean=sum(r["paid"] for r in observed)/count,
                 value=sum(r["value"] for r in observed),phase=sum(r["phase"] for r in observed),
                 new_errors=sum((int(r["error_bits"],16)&~int(o["error_bits"],16)).bit_count()
                                for o,r in zip(input_rows,observed,strict=True)))
    print("guarded paired",json.dumps(stats),flush=True)
    print("guarded first256",json.dumps({k:stock[0]["counts"].get(k) for k in ("CCX","CCZ","CSWAP","HMR")}),flush=True)
    try:
        args.out.mkdir(parents=True,exist_ok=True)
        measure.json_write(args.out/"build.json",metadata)
        measure.json_write(args.out/"paired.json",dict(before=input_rows,after=observed,unfused=stock,comparison=stats))
        if args.archive:
            phases.save_delta(args.archive,args.parent,parent,result,metadata,splices,cuts)
            print("delta reconstructs the full SHA-256",metadata["sha256"],flush=True)
        if args.official:
            official_both(runtime,result,metadata["sha256"],args.out,args.workers,("","notebook-verification"),paid_limit=None)
    except OSError as error:
        print("receipt storage failed",error,flush=True)
        print("paired JSON",json.dumps(dict(before=input_rows,after=observed,unfused=stock,comparison=stats)),flush=True)
        raise

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project","parent","log","body","plan","reference","out"):
        p.add_argument(name,type=Path)
    p.add_argument("--degree",type=int,default=10)
    p.add_argument("--flag",type=int,default=18)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--engine",type=Path,default=HERE/"native_multichart_gray.dll")
    p.add_argument("--stock",type=Path,default=HERE.parent/"dqi-315072/native_gray.dll")
    p.add_argument("--archive",type=Path)
    p.add_argument("--official",action="store_true")
    main(p.parse_args())
