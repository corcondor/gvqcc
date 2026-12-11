#!/usr/bin/env python3
"""Synthesize conditional affine replacements where a gate actually fires."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from elide import action,fit,PIN
from trace_kmb import km,rotations,N
def engine():
    import inspect,trace_kmb
    s=inspect.getsource(trace_kmb.replay)
    assert s.count("callback=None):")==1 and s.count("        if op=='HMR':")==1
    s=s.replace("callback=None):","callback=None,effect=None):").replace(
        "        if op=='HMR':","        if effect is not None:effect(i,q,op,args,m)\n        if op=='HMR':")
    g=dict(vars(trace_kmb));exec(s,g);return g["replay"]
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src)); ls=str(c).splitlines(); n=c.num_qubits
    replay=engine(); ops={'CCX','CCZ','CSWAP'}
    depth=0; specs={}
    for i,l in enumerate(ls):
        op,*args=l.split()
        if op=='PUSH_CONDITION':depth+=1
        if op=='POP_CONDITION':depth-=1
        if op not in ops or (depth==0 and len(args)==3):continue
        specs[i]=(op,tuple(int(v[1:]) for v in args[:3]),' '.join(args[3:]))
    def run(d,lines,seed,callback=None,x=None):
        return replay(d,lines,N if x is None else len(x),seed,[],set(),xs=x,effect=callback)
    x=np.unique(np.r_[np.arange(1,1025),np.arange(N-127,N+1),np.random.default_rng(135).integers(1,N+1,4096)])
    # Combine seeds and rank their separately masked wire trajectories jointly.
    samples={i:[] for i in specs}
    def prepare(i,q,op,args,m):
        if i not in specs:return
        p=specs[i][1]
        omit=p[2:] if op=='CCX' else p[1:] if op=='CSWAP' else ()
        samples[i].append(({**{j:(v&m).tobytes() for j,v in enumerate(q) if j not in omit},n:m.tobytes()}, action(q,op,p,m).tobytes()))
    for seed in (29,43,101):
        run(c,ls,seed,prepare,x)
    found={}
    for i,rows in samples.items():
        a,b=zip(*rows)
        combined={j:b''.join(v[j] for v in a) for j in a[0]}
        z=fit(combined,b''.join(b))
        if z is not None:found[i]=[j for j in sorted(combined) if z>>j&1]
    hits=found.copy(); failed={}; executions={}
    print("guarded candidates",len(hits),"of",len(specs),flush=True)
    def chk(i,q,op,args,m):
        if i not in hits:return
        y=action(q,op,specs[i][1],m)
        for j in hits[i]:y^=m if j==n else q[j]&m
        if y.any():
            failed[i]=int(np.unpackbits(y).sum()); del hits[i]
        else:executions[i]=int(np.unpackbits(m).sum())
    if hits:
        for seed in (17,31,117):
            run(c,ls,seed,chk); print(seed,len(hits),flush=True)
    def emit(i):
        if i not in hits:return [ls[i]]
        op,p,suffix=specs[i]; a=[]
        for j in hits[i]:
            if op=='CCZ':a += [('NEG' if j==n else f'Z q{j}')]
            else:
                for t in (p[2:] if op=='CCX' else p[1:]):
                    a += [(f'X q{t}' if j==n else f'CX q{j} q{t}')]
        return [v+(' '+suffix if suffix else '') for v in a]
    out.mkdir(exist_ok=True,parents=True)
    receipt=dict(parent=PIN,inputs=N,screen_inputs=len(x),guarded_paid=len(specs),sample_candidates=found,rejected=failed,
        replacements=[dict(line=i,before=ls[i],after=emit(i),executed_seed117=executions[i]) for i in hits],checks={})
    if hits:
        dst=out/'guarded.kmb';d=km.Circuit('\n'.join(v for i in range(len(ls)) for v in emit(i))+'\n')
        d.to_file(dst,format='kmb')
        receipt.update(sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),width=d.num_qubits,rotations=len(rotations(str(d).splitlines())))
        for seed in (61,503):
            a,*_,sa=run(c,ls,seed);b,*_,sb=run(d,str(d).splitlines(),seed)
            assert not (a!=b).any() and sb['input_restored'] and sb['ancilla_clean']
            receipt['checks'][seed]=dict(before=sa,after=sb,phase_differences=0)
    (out/'guarded.json').write_text(json.dumps(receipt,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
