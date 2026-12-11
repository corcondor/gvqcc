#!/usr/bin/env python3
import argparse,json,hashlib,math
from pathlib import Path
from fractions import Fraction
import numpy as np
import kickmix as km
from select_predicate import run,score,solve_affine,constraints,parity

U=1<<64
N=3133452
def signed(angle):
    return (angle+1)%2-1
def rotations(lines):
    out=[]
    for i,line in enumerate(lines):
        p=line.split()
        if p and p[0]=='Z_POW' and (Fraction(p[2])*4).denominator!=1:
            out.append((signed(Fraction(p[2])),i,int(p[1][1:])))
    return sorted(out,key=lambda a:abs(a[0]))
def replay(c,lines,n,seed,sites,readcuts=None,xs=None,callback=None):
    x=np.arange(1,n+1,dtype=np.uint64) if xs is None else np.asarray(xs,dtype=np.uint64)
    def pack(a):return np.packbits(a,bitorder="little")
    def unpack(a):return np.unpackbits(a,count=n,bitorder="little").astype(np.uint64)
    valid=pack(x!=0);zero=np.zeros_like(valid)
    words=[pack((x>>j)&1) for j in range(22)]
    q=[a.copy() for a in words]+[zero.copy() for _ in range(c.num_qubits-22)]
    b=[None]*c.num_bits
    stack=[valid]; angle=np.zeros(n,np.uint64); neg=zero.copy(); cap={}; on={}; paid=0
    readcuts=sites if readcuts is None else readcuts
    rng=np.random.default_rng(seed) if seed>=0 else None
    def gated(operand):
        if operand is None:return zero
        return operand
    def nbits(a):return int(np.unpackbits(a).sum())
    for i,line in enumerate(lines):
        if callback is not None: callback(i,q,stack)
        if i in readcuts:
            if len(stack)!=1:raise ValueError("splice lies inside a classical guard")
            cap[i]=sum(unpack(v)<<j for j,v in enumerate(q))
        op,*args=line.split()
        if op in ("REGISTER","APPEND_TO_REGISTER"):continue
        m=stack[-1]
        if "if" in args:
            k=args.index("if")
            for item in args[k+1:]:
                m=m&gated(b[int(item.removeprefix("b"))])
            args=args[:k]
        if op=='PUSH_CONDITION':stack.append(m);continue
        if op=='POP_CONDITION':stack.pop();continue
        if op=='BIT_INVERT':
            j=int(args[0][1:]);b[j]=gated(b[j])^m;continue
        if op=='NEG':neg^=m;continue
        a=int(args[0][1:]);qa=q[a]
        if op=='X':qa^=m;continue
        if op=='Z':neg^=m&qa;continue
        if op=='Z_POW':
            f=unpack(m&qa)
            if i in sites:
                on[i]=f.astype(np.uint8)
            else:
                angle+=f*np.uint64(round(signed(Fraction(args[1]))*(U//2))%U)
            continue
        if op=='HMR':
            j=int(args[1][1:]); y=zero if rng is None else rng.integers(0,256,len(m),dtype=np.uint8)&m
            b[j]=gated(b[j])&~m|y
            neg^=qa&y;qa&=~m;continue
        k=int(args[1][1:]);qk=q[k]
        if op=='CX':qk^=m&qa
        elif op=='CZ':neg^=m&qa&qk
        elif op=='SWAP':
            y=m&(qa^qk);qa^=y;qk^=y
        elif op in ('CCX','CCZ','CSWAP'):
            l=int(args[2][1:]);ql=q[l]
            paid+=nbits(m)
            if op=='CCX': ql^=m&qa&qk
            elif op=='CCZ': neg^=m&qa&qk&ql
            else:
                y=m&qa&(qk^ql);qk^=y;ql^=y
        else:raise ValueError((i,line))
    angle+=unpack(neg)*np.uint64(U//2)
    restore=all(np.array_equal(q[j],w) for j,w in enumerate(words))
    clean=not any(v.any() for v in q[22:])
    return angle,cap,on,dict(input_restored=restore,ancilla_clean=clean,paid_mean=paid/n)
def target(n):
    r=[math.isqrt((1<<130)//x) for x in range(1,n+1)]
    return (np.array([((v+1)//2)%U for v in r],np.uint64),
            np.array([v>>25 for v in r],np.int64))
def research(path,n,seed,od):
    c=km.Circuit.from_file(str(path))
    lines=str(c).splitlines()
    rs=rotations(lines)
    pair=rs[:2]
    sites=[p[1] for p in pair]
    ticks=[round(p[0]*(U//2)) for p in pair]
    turns=sum(ticks)
    base,cap,pred,s=replay(c,lines,n,seed,sites)
    t, tol=target(n)
    r=(t-base).view(np.int64)
    p0,p1=[pred[j] for j in sites]
    parent_err=r-ticks[0]*p0.astype(np.int64)-ticks[1]*p1.astype(np.int64)
    margin=int((tol-np.abs(parent_err)).min())
    d=dict(parent=hashlib.sha256(path.read_bytes()).hexdigest(),inputs=n,seed=seed,
           status="independent bit-packed replay; not an official verifier run",
           width=c.num_qubits, fine=len(rs),lines=sites, controls=[v[2] for v in pair],
           angles_ticks=ticks, **s, parent_failures=int((np.abs(parent_err)>tol).sum()),
           parent_margin_ticks=margin,cuts={})
    for at in sites:
        packed=p0|(p1<<1)|(cap[at]<<2)
        d["cuts"][str(at)]={}
        for m in (0,max(0,margin)):
            result=run(r,tol,packed,turns,2+c.num_qubits,m)
            # The two historical controls are not both physically here. They
            # are used only for pair truth-tables, never for an emitted fit.
            a,b=constraints(r,tol,turns,m)
            if not result["impossible"]:
                q,rank=solve_affine(cap[at][a^b],b[a^b],c.num_qubits)
                result["actual_wires_affine"]=None if q is None else dict(
                    wire_indices=[j for j in range(c.num_qubits) if q>>j&1],
                    constant=q>>c.num_qubits,
                    **score(r,tol,parity(cap[at]&np.uint64(q&((1<<c.num_qubits)-1)))^bool(q>>c.num_qubits),turns))
                result["actual_wires_rank"]=rank
            d["cuts"][str(at)][str(m)]=result
    od.mkdir(parents=True,exist_ok=True)
    np.savez(od/"trace.npz",residual=r,tolerance=tol,pair=p0|(p1<<1),
             early=cap[min(sites)],late=cap[max(sites)],x=np.arange(1,n+1))
    (od/"receipt.json").write_text(json.dumps(d,indent=2)+"\n")
    print(json.dumps(d,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description="Audit the two smallest fine rotations and synthesize on physical snapshots.")
    p.add_argument("parent",type=Path);p.add_argument("--inputs",type=int,default=N)
    p.add_argument("--seed",type=int,default=-1);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    research(a.parent,a.inputs,a.seed,a.out)

