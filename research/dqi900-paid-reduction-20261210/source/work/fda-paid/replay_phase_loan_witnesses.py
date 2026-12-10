"""Use the independently reconstructable deltas to replay official failure inputs."""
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
    item=gh(f"contents/{BRANCH}/{name}?ref={BRANCH}")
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

def run(project):
    prior=project/"work/guarded-uncompute/prior"
    sys.path[:0]=[str(compact659.REPLAY),str(compact659.WORK/"dqi-315072"),str(prior)]
    spec=spec_from_file_location("measure",prior/"measure.py")
    measure=module_from_spec(spec)
    sys.modules["measure"]=measure
    spec.loader.exec_module(measure)
    from replay659 import FoldedRuntime,tape_digest
    tasks=[]
    for name in ("default","notebook"):
        original=[json.loads(line) for line in github_file(f"{PATH}/{name}.jsonl").splitlines()]
        if len(original)!=400:
            raise ValueError("the candidate official run is incomplete")
        tasks.extend((name,row) for row in original if row["value"] or row["phase"])
    print("affected official batches",len(tasks),flush=True)
    parent_path=Path("outputs/GVQCC_900Q_7c92559a.kmb.zst")
    t,alias,parent=phases.read_shared_parent(parent_path,HERE/"compact659-selected/two.log")
    if tape_digest(parent,alias)!=phases.PARENT:
        raise ValueError("the shared parent does not match")
    with ZipFile("outputs/GVQCC_900Q_guarded_projection_17_delta.zip") as z:
        reference=merge(parent,alias,t,z,PREVIOUS)
    archive=github_file("deltas/GVQCC_900Q_phase_loan_17_delta.zip")
    with ZipFile(BytesIO(archive)) as z:
        candidate=merge(parent,alias,t,z,NEW)
    fixtures=[(dict(salt=name,start=row["start"],sample_seed=row["sample_seed"]),
               measure.ordinary(int(row["sample_seed"])),int(row["measurement_seed"])) for name,row in tasks]
    engine=HERE/"native_multichart_gray.dll"
    def evaluate(c,fused=True,inputs=fixtures):
        selected=engine if fused else HERE.parent/"dqi-315072/native_gray.dll"
        rt=FoldedRuntime(selected,c,scored_only=fused,fuse_gray=fused,extra_seams=fused)
        return compact659.evaluate(c,rt,inputs,measure,2)
    before=evaluate(reference)
    after=evaluate(candidate)
    full=[]
    for (_,official),old,new in zip(tasks,before,after,strict=True):
        if any(new[key]!=official[key] for key in ("value","phase","paid")):
            raise ValueError("official failure was not reproduced")
        if any(old[key]!=new[key] for key in ("input_sha256","measurement_seed")):
            raise ValueError("inputs were not paired")
        read_mask=lambda row,key: int.from_bytes(bytes.fromhex(row[key]),"little")
        def new_bits(key):
            return (read_mask(new,key)&~read_mask(old,key)).bit_count()
        def fixed_bits(key):
            return (read_mask(old,key)&~read_mask(new,key)).bit_count()
        full.append(dict(before=old,after=new,new_errors=new_bits("error_bits"),fixed=fixed_bits("error_bits"),
                         new_value_errors=new_bits("value_bits"),fixed_value_errors=fixed_bits("value_bits"),
                         raw_match=(old["quantum_sha256"]==new["quantum_sha256"] and old["raw_phase_bits"]==new["raw_phase_bits"])))
    stock_cases=[next(f for f in fixtures if f[0]["salt"]==s) for s in ("default","notebook")]
    stock=evaluate(candidate,False,stock_cases)
    for row in stock:
        fused=next(x for x in after if (x["salt"],x["start"])==(row["salt"],row["start"]))
        if any(row[key]!=fused[key] for key in (*compact659.KEYS,"paid")):
            raise ValueError("unfused Native failed to reproduce a witness")
    report=dict(sha256=NEW,parent_sha256=PREVIOUS,comparison=dict(shots=256*len(full),batches=len(full),
                prior_restore=sum(r["value"] for r in before),prior_phase=sum(r["phase"] for r in before),
                new_restore=sum(r["value"] for r in after),new_phase=sum(r["phase"] for r in after),
                introduced=sum(r["new_errors"] for r in full),fixed=sum(r["fixed"] for r in full),
                raw_batch_mismatches=sum(not r["raw_match"] for r in full)),rows=full,unfused=stock)
    print("LOAN_WITNESSES",json.dumps(report["comparison"]),flush=True)
    return report

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    report=run(args.project)
    data=json.dumps(report,indent=2)+"\n"
    if args.output is None:
        print(data,end="")
    else:
        with args.output.open("x",encoding="utf-8") as f:
            f.write(data)
