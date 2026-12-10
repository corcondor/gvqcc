"""Repeat the ordinary Native and official verification for the complete 45a1eb5f circuit."""
import argparse
import base64
from importlib.util import module_from_spec,spec_from_file_location
from io import BytesIO
import json
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

import numpy as np

HERE=Path("work/fda-paid").resolve()
sys.path.insert(0,str(HERE))
import phase_projection as phases
import compact659
from publish_projection import BRANCH,gh

PREVIOUS="1b924188b2df2eb8de5707c3bb4c6a88d752a1a352d828597fcc2d04487eac3b"
NEW="45a1eb5f0ab4a0a06a324fe0af56eca14c920fe7993445ddd9c16db6fdea2d78"
PATH="receipts/phase-loan-45a1eb5f"
HEADER=struct.Struct("<QQQ")

def github_file(name):
    item=gh(f"contents/{BRANCH}/{name}?ref=7a57203b06b5acf6a4b6b9a0982fa6db45f42615")
    return base64.b64decode(item["content"])

def sections(plane):
    pos=0
    while pos<len(plane):
        a,b,n=HEADER.unpack_from(plane,pos)
        pos+=HEADER.size
        if b<a or pos+n>len(plane):
            raise ValueError("the delta contains an invalid section")
        yield a,b,plane[pos:pos+n]
        pos+=n

def merge(parent,alias,tape,archive,wanted):
    from replay659 import Circuit,Piece,tape_digest
    manifest=json.load(archive.open("manifest.json"))
    if manifest["sha256"]!=wanted or manifest["parent_sha256"]!=phases.PARENT:
        raise ValueError("the archive pin differs from the planned circuit")
    prefix=[sum(piece.sizes[j] for piece in parent.pieces[:-1]) for j in range(9)]
    planes=[iter(sections(archive.read(f"plane-{j}.bin"))) for j in range(1,10)]
    operator_sections=[(a-prefix[0],b-prefix[0],raw) for a,b,raw in planes[0]]
    offsets=tape.geometry([0,len(tape.ops),*[x for a,b,_ in operator_sections for x in (a,b)]])
    def unchanged(a,b):
        return Piece("decoder",tuple(tape.planes[j+1][offsets[a][j]:offsets[b][j]] for j in range(9)),False)
    pieces=list(parent.pieces[:-1])
    cursor=0
    for a,b,raw in operator_sections:
        if a<cursor or b>len(tape.ops):
            raise ValueError("the archive is not a disjoint set of decoder splices")
        pieces.append(unchanged(cursor,a))
        op=np.frombuffer(raw,dtype=np.uint8)
        arity=(op>>4)&3
        counts=[int(np.count_nonzero(arity==q))*4 for q in (3,2,1)]
        sizes=[counts[0]]*3+[counts[1]]*2+[counts[2]]
        sizes.extend(4*int(np.count_nonzero(op&flag)) for flag in (64,128))
        data=[raw]
        for j,n in enumerate(sizes,1):
            lo,hi=offsets[a][j]+prefix[j],offsets[b][j]+prefix[j]
            if lo==hi and not n:
                data.append(b"")
                continue
            begin,end,blob=next(planes[j])
            if (begin,end,len(blob))!=(lo,hi,n):
                raise ValueError("the delta columns do not encode the same row replacement")
            data.append(blob)
        pieces.append(Piece("exact delta splice",tuple(data),False))
        cursor=b
    pieces.append(unchanged(cursor,len(tape.ops)))
    if any(next(column,None) is not None for column in planes):
        raise ValueError("the archive has unmatched operands")
    circuit=Circuit(alias,pieces,{},width=manifest["classical_bits"])
    if tape_digest(circuit,alias)!=wanted:
        raise ValueError("reconstructed full tape has a different SHA")
    return circuit

def run(project,out,workers):
    prior=project/"work/guarded-uncompute/prior"
    sys.path[:0]=[str(compact659.REPLAY),str(compact659.WORK/"dqi-315072"),str(prior)]
    spec=spec_from_file_location("measure",prior/"measure.py")
    measure=module_from_spec(spec)
    sys.modules["measure"]=measure
    spec.loader.exec_module(measure)
    from importlib.metadata import version
    from replay659 import FoldedRuntime,tape_digest,official_both
    if version("kickmix")!="1.0.0" or measure.sha(Path(measure.official.__file__))!=measure.VERIFIER_SHA:
        raise ValueError("the installed KickMix or official verifier differs from the pinned version")
    out.mkdir(parents=True,exist_ok=False)
    print("RUN_DIRECTORY",out.resolve(),flush=True)
    pair=json.loads(github_file(f"{PATH}/paired.json"))
    prior_official=json.loads(github_file(f"{PATH}/official.json"))
    normal=[r for r in pair["after"] if r["panel"]=="ordinary"]
    if len(normal)!=4:
        raise ValueError("a regular validation panel must contain four 256-shot batches")
    fixtures=[(dict(panel="ordinary",sample_seed=r["sample_seed"]),
               measure.ordinary(int(r["sample_seed"])),int(r["measurement_seed"])) for r in normal]
    archive=github_file("deltas/GVQCC_900Q_phase_loan_17_delta.zip")
    print("Rebuilding the two SHA-pinned 900Q circuits",flush=True)
    t,alias,parent=phases.read_shared_parent(Path("outputs/GVQCC_900Q_7c92559a.kmb.zst"),
                                            HERE/"compact659-selected/two.log")
    if tape_digest(parent,alias)!=phases.PARENT:
        raise ValueError("the shared parent does not match")
    with ZipFile("outputs/GVQCC_900Q_guarded_projection_17_delta.zip") as z:
        reference=merge(parent,alias,t,z,PREVIOUS)
    with ZipFile(BytesIO(archive)) as z:
        candidate=merge(parent,alias,t,z,NEW)
    if candidate.num_qubits!=900 or len(candidate)>1<<28:
        raise ValueError("the candidate exceeds the official width or the instruction cap")
    engine=HERE/"native_multichart_gray.dll"
    def runtime(circuit):
        return FoldedRuntime(engine,circuit,scored_only=True,fuse_gray=True,extra_seams=True)
    before=compact659.evaluate(reference,runtime(reference),fixtures,measure,min(workers,4))
    candidate_runtime=runtime(candidate)
    after=compact659.evaluate(candidate,candidate_runtime,fixtures,measure,min(workers,4))
    keys=("input_sha256","measurement_seed","quantum_sha256","raw_phase_bits","value_bits","error_bits","mask")
    for prev,new,known in zip(before,after,normal,strict=True):
        if any(prev[k]!=new[k] or known[k]!=new[k] for k in keys) or new["paid"]!=known["paid"]:
            raise ValueError("paired ordinary outcomes differ from a pinned comparison")
    shots=256*len(after)
    summary=dict(shots=shots,parent_sha256=PREVIOUS,sha256=NEW,width=candidate.num_qubits,
                 instructions=len(candidate),parent_mean=sum(r["paid"] for r in before)/shots,
                 mean_paid=sum(r["paid"] for r in after)/shots,
                 restoration_errors=sum(r["value"] for r in after),phase_errors=sum(r["phase"] for r in after))
    measure.json_write(out/"paired-ordinary.json",dict(summary=summary,before=before,after=after))
    print("FRESH_NATIVE_ORDINARY",json.dumps(summary),flush=True)
    official_both(candidate_runtime,candidate,NEW,out,workers,("","notebook-verification"),paid_limit=None)
    result=json.loads((out/"official.json").read_text(encoding="utf-8"))
    checks=("sha256","salt","shots","status","paid_total","value_errors","phase_errors","score")
    for key,salt,a,b in zip(("default","notebook"),("","notebook-verification"),result,prior_official,strict=True):
        previous_rows=[json.loads(line) for line in github_file(f"{PATH}/{key}.jsonl").splitlines()]
        new_rows=measure.read_lines(out/f"{key}.jsonl")
        if any(a[k]!=b[k] for k in checks) or a["salt"]!=salt or len(new_rows)!=400:
            raise ValueError("the fresh official totals do not reproduce the previous signed results")
        for cur,old in zip(new_rows,previous_rows,strict=True):
            if cur!=old:
                raise ValueError("the fresh official batch ledger differs from the previous run")
        print("REPRODUCED_OFFICIAL_BATCHES",key,len(new_rows),flush=True)
    print("FRESH_VERIFICATION_COMPLETE",json.dumps(dict(directory=str(out.resolve()),ordinary=summary,official=result)),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description="Repeat ordinary inputs and both official salts on 45a1eb5f.")
    parser.add_argument("project",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    run(args.project,args.out,args.workers)
