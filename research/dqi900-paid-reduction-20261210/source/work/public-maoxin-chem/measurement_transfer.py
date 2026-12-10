"""Port the #663 measurement transfer to the pinned normalized 900Q body."""
import argparse
from itertools import product
import json
import mmap
from pathlib import Path
import sys

HERE=Path("work/fda-paid").resolve()
sys.path[:0]=[str(HERE),str(HERE.parent/"public-maoxin-chem")]
import phase_projection as phases
import compact659
import guarded_projection as guarded

F=261
X=(76,145,271,503,427,106,822,497,829,632,640,666)
Y=(54,151,121,83,243,48,328,232,287,188,97,215)
Z=(223,448,349,320,325,119,590,783,401,416,345,591)
O=(200,378,527,601,716,730,735,741,780,801,824,843)
ENTRY=32_648_677
CONSUME=32_828_167
END=CONSUME+767

def certificate():
    cases=0
    for f,y,z,after,r in product((0,1),repeat=5):
        if f*y!=f*z:
            continue
        x=(1^f)*z
        old=r*f*(y^after)
        corrected=r*(x^z) ^ r*f*after
        if corrected!=old:
            raise ValueError("conditional phase certificate failed")
        cases+=1
    return cases

def touches(row,wires):
    return any(q in wires for q in row[1:1+((row[0]>>4)&3)])

def flag_write(row):
    raw,a,b,t,_,_=row
    op=raw&127
    return ((op in (17,18,80) and a==F) or (op in (33,34,50) and b==F) or
            (op==34 and a==F) or (op in (49,50) and t==F))

def normalized_edits(tape, offset):
    start,consume,end=(offset+p for p in (ENTRY,CONSUME,END))
    cuts=tape.geometry([start,consume,end])
    old=list(phases.read_rows(tape,start,end,cuts))
    split=CONSUME-ENTRY
    prefix=old[:12]
    anchor=old[split:split+13]
    def check(condition,label):
        if not condition:
            raise ValueError("unmatched #663 "+label)
    check(prefix==[(49,F,y,x,0,0) for x,y in zip(X,Y,strict=True)],"first product")
    check(anchor==[(49,F,x,z,0,0) for x,z in zip(X,Z,strict=True)]+[(17,F,0,0,0,0)],"second product")
    edits={i:[] for i in range(12)}
    depth=0
    flipped=False
    centers=[]
    for i,g in enumerate(old[12:split],12):
        raw,a,b,t,m,c=g
        depth+=(raw==129)-(raw==1)
        check(depth>=0,"enclosing guard")
        if flag_write(g):
            check(depth==0 and g==(17,F,0,0,0,0),"flag transport")
            flipped=not flipped
        if touches(g,X):
            check(depth==0 and flipped and raw==160 and a==F and b in X,"observed phase")
            centers.append(b)
            edits[i]=[(144,b,0,0,0,c)]
    check(depth==0 and flipped and sorted(centers)==sorted(X),"phase controls")
    for j,(x,y,z) in enumerate(zip(X,Y,Z,strict=True)):
        edits[split+j]=[(33,x,z,0,0,0)]
        at=split+13+2*j
        check(old[at:at+2]==[(33,z,x,0,0,0),(33,y,x,0,0,0)],"pre-measurement pair")
        # Retain the Z->X gate. Then the measured value is x XOR z = f*z.
        edits[at+1]=[]
    keep={w:1<<j for j,w in enumerate(Y+O)}
    initial=keep.copy()
    copies=0
    middle=old[split+37:split+683]
    for raw,a,b,t,*_ in middle:
        check(raw in (33,34,49) and all(w not in X and w!=F for w in (a,b,t)),"middle interval")
        if raw==33 and b in keep:
            check(a in keep,"linear repayment")
            keep[b]^=keep[a]
        if raw==34:
            check((a in keep)==(b in keep),"affine transport domain")
            if a in keep:
                keep[a],keep[b]=keep[b],keep[a]
        if raw==49:
            check(t in Z and a in keep and b in keep,"nonlinear transport")
            copies+=1
    check(keep==initial and copies==42,"exact linear endpoint")
    for j,(x,y,z) in enumerate(reversed(tuple(zip(X,Y,Z,strict=True)))):
        at=split+683+5*j
        coin=old[at][4]
        check(old[at:at+5]==[(80,y,0,0,coin,0),(144,x,0,0,0,coin),(33,z,x,0,0,0),
                             (160,F,x,0,0,coin),(33,z,x,0,0,0)],"measurement and phase repayment")
        edits[at]=[(80,x,0,0,coin,0),(160,F,z,0,0,coin)]
        edits.update((i,[]) for i in range(at+1,at+5))
    for j,(x,y) in enumerate(zip(X,Y,strict=True)):
        at=split+743+2*j
        check(old[at:at+2]==[(33,x,y,0,0,0),(33,y,x,0,0,0)],"restoration")
        edits[at]=edits[at+1]=[]
    check(sum(len(new)-1 for new in edits.values())==-84 and len(edits)==132,"instruction total")
    for rows in edits.values():
        for raw,_,_,_,measurement,condition in rows:
            if (raw&64 and measurement>=tape.num_bits) or (raw&128 and condition&0x7fffffff>=tape.num_bits):
                raise ValueError("the compact classical allocation does not cover the replacement")
    return {start+i:new for i,new in edits.items()}

def builder(tape,alias,parent,decoder,degree,flag):
    from replay659 import Ops, small
    bounds,_=phases.bind(tape,decoder)
    start=bounds[0][0]-phases.BOUNDARIES[0][0]
    rows=normalized_edits(tape,start)
    splices=[]
    for pc,patch in rows.items():
        gate=Ops()
        for op,a,b,t,m,c in patch:
            gate.op(op,*(a,b,t)[:(op>>4)&3],m=m,c=c)
        splices.append((pc,pc+1,small("measurement-target transport",gate,False)))
    return parent,[],splices,{}

def main(args):
    from io import BytesIO
    sys.path[:0]=[str(compact659.REPLAY),str(compact659.WORK/"dqi-315072"),
                 str(args.project/"work/900q-score/reuse"),str(args.project/"work/900q-score/base792"),
                 str(args.project/"work/900q-score/pr680"),str(args.project/"work/guarded-uncompute/prior")]
    from importlib.util import module_from_spec, spec_from_file_location
    measure_spec=spec_from_file_location("measure",args.project/"work/guarded-uncompute/prior/measure.py")
    measure=module_from_spec(measure_spec)
    sys.modules["measure"]=measure
    measure_spec.loader.exec_module(measure)
    from replay659 import BODY_SHA, FoldedRuntime, sha, tape_digest
    tape,alias,parent=phases.read_shared_parent(args.parent,args.log)
    if tape_digest(parent,alias)!=phases.PARENT or sha(args.body)!=BODY_SHA:
        raise ValueError("input SHA mismatch")
    plan=json.loads(args.plan.read_text())
    cases=certificate()
    with args.body.open("rb") as stream:
        memory=mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ)
        decoder=phases.Tape(memory,len(memory))
        circuit,record,patches,cuts=guarded.build(tape,alias,parent,decoder,plan,22,0,projection_builder=builder)
        reference,ref_build,*_=guarded.build(tape,alias,parent,decoder,plan,22,0,
                                           projection_builder=lambda *_: (parent,[],[],{}))
    record.update(transport_cases=cases,transport_groups=2,transport_parent_sha256=ref_build["sha256"])
    if record["static_paid"]+24!=ref_build["static_paid"] or len(circuit)+84!=len(reference):
        raise ValueError("transport resource mismatch")
    print("TRANSPORT_BUILD",json.dumps(record),flush=True)
    panel_records=json.loads(args.panel.read_text(encoding="utf-8"))["after"]
    inputs=[(dict(panel="paired ordinary",sample_seed=r["sample_seed"]),measure.ordinary(int(r["sample_seed"])),
             int(r["measurement_seed"])) for r in panel_records]
    all_results=[]
    inputs.extend((dict(panel="forced stress",batch=i),measure.forced(i)[:3],1230401+i) for i in (0,1))
    for name,tick in [("reference",reference),("transport",circuit)]:
        runtime=FoldedRuntime(args.engine,tick,scored_only=True,fuse_gray=True,extra_seams=True)
        results=compact659.evaluate(tick,runtime,inputs,measure,2)
        print("TRANSPORT_ROWS",name,json.dumps(results),flush=True)
        all_results.append(results)
    before,after=all_results
    for old,new in zip(before,after,strict=True):
        for key in ("input_sha256","measurement_seed","value_bits","error_bits","raw_phase_bits","quantum_sha256",
                    "syndrome","ancilla","mask","phase","value"):
            if old[key]!=new[key]:
                raise ValueError(f"native paired mismatch in {key}")
        saving=old["paid"]-new["paid"]
        if old["panel"]=="paired ordinary" and saving!=24*256:
            raise ValueError("the paired ordinary run did not always save 24 paid")
        if saving<0 or saving%24:
            raise ValueError("the exact transport ran an unexpected gate count")
    run=FoldedRuntime(args.stock,circuit,scored_only=False,fuse_gray=False)
    stock=compact659.evaluate(circuit,run,inputs[:1],measure,1)[0]
    if any(stock[k]!=after[0][k] for k in (*compact659.KEYS,"paid")):
        raise ValueError("fused and stock KickMix do not agree")
    schedule=[r for r in after if r["panel"]=="paired ordinary"]
    base=[r for r in before if r["panel"]=="paired ordinary"]
    shots=256*len(schedule)
    summary=dict(shots=shots,before_paid=sum(r["paid"] for r in base)/shots,
                 after_paid=sum(r["paid"] for r in schedule)/shots,
                 phase=sum(r["phase"] for r in schedule),value=sum(r["value"] for r in schedule),
                 stress_shots=256*(len(after)-len(schedule)),
                 stress_value=sum(r["value"] for r in after if r["panel"]=="forced stress"),
                 stress_phase=sum(r["phase"] for r in after if r["panel"]=="forced stress"))
    print("TRANSPORT_PAIRED",json.dumps(summary),flush=True)
    data=BytesIO()
    phases.save_delta(data,args.parent,parent,circuit,record,patches,cuts)
    files={"build.json":record,"paired.json":{"before":before,"after":after,"stock":stock,"summary":summary}}
    return circuit,data.getvalue(),files

def options():
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ("project","parent","log","body","plan","panel"):
        cli.add_argument(arg,type=Path)
    cli.add_argument("--engine",type=Path,default=HERE/"native_multichart_gray.dll")
    cli.add_argument("--stock",type=Path,default=HERE.parent/"dqi-315072/native_gray.dll")
    return cli.parse_args()

if __name__=="__main__":
    delta=Path("GVQCC_900Q_exact_transport_delta.zip")
    if delta.exists():
        raise FileExistsError(delta)
    _,archive,receipts=main(options())
    delta.write_bytes(archive)
    print(json.dumps(receipts["paired.json"]["summary"]))
