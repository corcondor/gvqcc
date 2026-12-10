"""Release already-measured phase coordinates without changing the predicate width."""
import argparse
from io import BytesIO
from importlib.util import module_from_spec, spec_from_file_location
import json
import mmap
from pathlib import Path
import sys
import numpy as np

HERE=Path("work/fda-paid").resolve()
sys.path[:0]=[str(HERE),str(HERE.parent/"public-maoxin-chem")]
import phase_projection as phases
import compact659
import guarded_projection as guarded

PIN="1b924188b2df2eb8de5707c3bb4c6a88d752a1a352d828597fcc2d04487eac3b"

def add_row(ops,row):
    raw,a,b,c,m,guard=row
    ops.op(raw,*(a,b,c)[:(raw>>4)&3],m=m,c=guard)

def loan_builder(evidence):
    """Keep the phase target and relocate only the dead quantum controls."""
    def build(tape,alias,parent,decoder,degree,flag):
        from replay659 import Ops,small
        old,details,patches,_=phases.circuit_with_projection(tape,alias,parent,decoder,degree,flag)
        bounds,_=phases.bind(tape,decoder)
        offsets=tape.geometry([p for (start,stop,n,_) in bounds for p in (start,stop,stop+n)])
        by_start={begin:(end,part) for begin,end,part in patches}
        updated=[]
        heads=set()
        fresh=tape.num_bits
        for a,b,n,scratch in bounds:
            k=min(degree,n)
            original=list(phases.read_rows(tape,a,b,offsets))
            after=list(phases.read_rows(tape,b,b+n,offsets))
            controls=tuple(row[1] for row in original[:n])
            retained=controls[:k]
            borrowed=controls[k:]
            if (len(set(controls))!=n or set(scratch)&set(controls) or
                    len(after)!=n or tuple(row[1] for row in after)!=controls or any(row[0]!=80 for row in after) or
                    len({row[4] for row in after})!=n):
                raise ValueError("the measured output window does not match the pinned controls")
            old_draws=sum(row[0] in (18,80) for row in original)
            moved=after[k:]
            new_scratch=scratch+borrowed
            cost0,_,private0,_=phases.schedule(k,len(scratch),True)
            cost1,_,private1,_=phases.schedule(k,len(new_scratch),True)
            if private1>private0 or old_draws-private1-len(moved)<0:
                raise ValueError("the short predicate cannot keep the measurement clock")
            new=Ops()
            for row in moved:
                add_row(new,row)
            core=Ops()
            phases.signed_phase(core,retained,new_scratch,iter(range(fresh,fresh+private1)))
            piece=small("phase with borrowed output",core,False)
            inner=phases.Tape.__new__(phases.Tape)
            inner.ops=np.frombuffer(piece.planes[0],dtype=np.uint8)
            inner.operands={i:np.frombuffer(piece.planes[i-1],dtype="<u4") for i in range(2,10)}
            raw=list(phases.read_rows(inner,0,len(inner.ops),inner.geometry([0])))
            if ([row[1] for row in raw[:k]]!=list(retained) or raw[-k:]!=list(reversed(raw[:k])) or
                    len([r for r in raw if r[0]==80])!=private1):
                raise ValueError("the emitted signed predicate has an unexpected perimeter")
            phases.certify_phase(raw[k:-k],retained,new_scratch)
            for row in raw:
                add_row(new,row)
            for _ in range(old_draws-private1-len(moved)):
                new.op(18,scratch[0])
            for row in after[:k]:
                add_row(new,row)
            for row in moved:
                new.op(18,row[1])
            if sum(op&127 in (18,80) for op in new.c[1])!=old_draws+n:
                raise ValueError("the block advances the measurement stream incorrectly")
            if by_start[a][0]!=b:
                raise ValueError("the original replacement ended at a different boundary")
            updated.append((a,b+n,small("released output coordinates",new,False)))
            heads.add(a)
            fresh+=private0
            evidence.append(dict(begin=a,end=b+n,retained=list(retained),borrowed=list(borrowed),
                scratch_before=len(scratch),scratch_after=len(new_scratch),
                original_expected_paid=str(cost0),new_expected_paid=str(cost1),
                old_private_measurements=old_draws,dummy_resets=old_draws-private1-len(moved),
                outcome_permutation=[[i,old_draws+k+i] for i in range(len(moved))]))
        updated.extend((a,b,part) for a,b,part in patches if a not in heads)
        return old,details,updated,{}
    return build

def load_environment(project):
    prior=project/"work/guarded-uncompute/prior"
    sys.path[:0]=[str(compact659.REPLAY),str(compact659.WORK/"dqi-315072"),
                 str(project/"work/900q-score/reuse"),str(project/"work/900q-score/base792"),
                 str(project/"work/900q-score/pr680"),str(prior)]
    spec=spec_from_file_location("measure",prior/"measure.py")
    measure=module_from_spec(spec)
    sys.modules["measure"]=measure
    spec.loader.exec_module(measure)
    return measure

def paired(args):
    measure=load_environment(args.project)
    from replay659 import BODY_SHA,FoldedRuntime,sha,tape_digest
    tape,alias,parent=phases.read_shared_parent(args.parent,args.log)
    if tape_digest(parent,alias)!=phases.PARENT or sha(args.body)!=BODY_SHA:
        raise ValueError("boundary input SHA mismatch")
    plan=json.loads(args.plan.read_text())
    proof=[]
    with args.body.open("rb") as stream:
        mapped=mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ)
        decoder=phases.Tape(mapped,len(mapped))
        reference,original,*_=guarded.build(tape,alias,parent,decoder,plan,17,19)
        if original["sha256"]!=PIN:
            raise ValueError("the prior guarded full circuit did not reproduce")
        candidate,info,splices,cuts=guarded.build(tape,alias,parent,decoder,plan,17,19,
            projection_builder=loan_builder(proof))
    info["matched_parent_sha256"]=PIN
    info["phase_boundaries"]=len(proof)
    print("LOAN_BUILD",json.dumps(info),flush=True)
    historical=json.loads(args.panel.read_text(encoding="utf-8"))["after"]
    inputs=[(dict(panel="ordinary",sample_seed=r["sample_seed"]),measure.ordinary(int(r["sample_seed"])),
             int(r["measurement_seed"])) for r in historical]
    inputs.extend((dict(panel="forced",batch=j),measure.forced(j)[:3],1230401+j) for j in (0,1))
    runtime=lambda circuit:FoldedRuntime(args.engine,circuit,scored_only=True,fuse_gray=True,extra_seams=True)
    before=compact659.evaluate(reference,runtime(reference),inputs,measure,2)
    after=compact659.evaluate(candidate,runtime(candidate),inputs,measure,2)
    good_keys=("quantum_sha256","raw_phase_bits","mask","value_bits","error_bits")
    lines=[]
    for old,new in zip(before,after,strict=True):
        if any(old[k]!=new[k] for k in ("input_sha256","measurement_seed")):
            raise ValueError("native inputs changed between measurements")
        new_errors=(int(new["error_bits"],16)&~int(old["error_bits"],16)).bit_count()
        lines.append(dict(panel=new["panel"],value=new["value"],phase=new["phase"],before_paid=old["paid"],
                          after_paid=new["paid"],new_errors=new_errors,differences=[k for k in good_keys if old[k]!=new[k]]))
    ordinary=[r for r in lines if r["panel"]=="ordinary"]
    n=256*len(ordinary)
    summary=dict(shots=n,prior_mean=sum(r["before_paid"] for r in ordinary)/n,mean=sum(r["after_paid"] for r in ordinary)/n,
                 paid_delta=sum(r["after_paid"]-r["before_paid"] for r in ordinary)/n,
                 value=sum(r["value"] for r in ordinary),phase=sum(r["phase"] for r in ordinary),
                 new_errors=sum(r["new_errors"] for r in lines),
                 stress_shots=256*(len(inputs)-len(ordinary)),raw_batch_mismatches=sum(bool(r["differences"]) for r in lines))
    print("LOAN_PAIRED",json.dumps(dict(summary=summary,rows=lines)),flush=True)
    stock=compact659.evaluate(candidate,FoldedRuntime(args.stock,candidate,scored_only=False,fuse_gray=False),
                              inputs[:1],measure,1)[0]
    if any(stock[k]!=after[0][k] for k in (*compact659.KEYS,"paid")):
        raise ValueError("accelerated runtime differs from stock Native")
    z=BytesIO()
    phases.save_delta(z,args.parent,parent,candidate,info,splices,cuts)
    return candidate,z.getvalue(),{"build.json":info,"paired.json":dict(before=before,after=after,stock=stock,summary=summary),
                                   "phase-loan.json":proof}

def options():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("project","parent","log","body","plan","panel"):
        p.add_argument(name,type=Path)
    p.add_argument("--engine",type=Path,default=HERE/"native_multichart_gray.dll")
    p.add_argument("--stock",type=Path,default=HERE.parent/"dqi-315072/native_gray.dll")
    return p.parse_args()

if __name__=="__main__":
    _,archive,receipts=paired(options())
    with open("GVQCC_900Q_phase_loan_17_delta.zip","xb") as file:
        file.write(archive)
    print(json.dumps(receipts["paired.json"]["summary"]))
