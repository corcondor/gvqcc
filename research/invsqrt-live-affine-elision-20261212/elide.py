#!/usr/bin/env python3
"""Find paid operations whose action already exists in the live XOR span."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'invsqrt-early-carry-phase-20261212'))
from trace_kmb import km,replay,rotations,N

PIN='f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4'
def fit(cols,target):
    t = int.from_bytes(target,'little')
    if not t: return 0
    # Short solutions first to avoid bloating the circuit.
    vals = {int.from_bytes(v,'little'):i for i,v in reversed(list(cols.items()))}
    if t in vals:return 1<<vals[t]
    for v,i in vals.items():
        if (t^v) in vals:return (1<<i)^(1<<vals[t^v])
    piv={}
    for v,i in vals.items():
        m=1<<i
        while v:
            j=v.bit_length()
            if j not in piv:piv[j]=(v,m);break
            y,k=piv[j];v^=y;m^=k
    m=0
    while t:
        j=t.bit_length()
        if j not in piv:return None
        y,k=piv[j];t^=y;m^=k
    return m

def action(q,op,p,m):
    if op=='CCX':return (q[p[0]]&q[p[1]])&m
    if op=='CCZ':return (q[p[0]]&q[p[1]]&q[p[2]])&m
    return (q[p[0]] & (q[p[1]]^q[p[2]]))&m

def report(c,ls,seed,cb,x=None):
    return replay(c,ls,N if x is None else len(x),seed,[],set(),xs=x,callback=cb)
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src)); ls=str(c).splitlines()
    specs={}
    depth=0
    for i,l in enumerate(ls):
        op,*p=l.split()
        if op=='PUSH_CONDITION':depth+=1
        if op=='POP_CONDITION':depth-=1
        if op in ('CCX','CCZ','CSWAP') and len(p)==3 and depth==0:
            specs[i]=(op,tuple(int(w[1:]) for w in p))
    x=np.unique(np.r_[np.arange(1,1025),np.arange(N-127,N+1),np.random.default_rng(135).integers(1,N+1,2048)])
    found={}
    def prep(i,q,stk):
        if i not in specs:return
        op,p=specs[i]; m=stk[-1]
        omit=set(p[2:] if op=='CCX' else p[1:] if op=='CSWAP' else ())
        cols={j:v for j,v in enumerate(q) if j not in omit}
        cols[len(q)]=m
        k=fit(cols,action(q,op,p,m))
        if k is not None:found[i]=[j for j in sorted(cols) if k>>j&1]
    report(c,ls,29,prep,x)
    print('sample',len(x),'unconditional_paid',len(specs),'hits',len(found),flush=True)
    hits={k:v for k,v in found.items()}; excluded={}
    def check(i,q,stk):
        if i not in hits:return
        op,p=specs[i];m=stk[-1]; y=action(q,op,p,m)
        for j in hits[i]:y^=m if j==len(q) else q[j]
        if y.any():
            excluded[i]=int(np.count_nonzero(np.unpackbits(y)))
            del hits[i]
    for seed in (17,31,117):
        old,*_,status=report(c,ls,seed,check)
        print('full',seed,len(hits),flush=True)
    def emit(i):
        if i not in hits:return [ls[i]]
        op,p=specs[i];w=[]
        for j in hits[i]:
            k=j==c.num_qubits
            if op=='CCZ':w+=[('NEG' if k else f'Z q{j}')]
            else:
                targets=p[2:] if op=='CCX' else p[1:]
                w+= [(f'X q{t}' if k else f'CX q{j} q{t}') for t in targets]
        return w
    out.mkdir(exist_ok=True,parents=True)
    data=dict(parent=PIN,inputs=N,unconditional_paid=len(specs),sample_inputs=len(x),sample_candidates=found,
              rejected=excluded,replacements=[dict(line=i,before=ls[i],after=emit(i)) for i in hits],checks={})
    if hits:
        dest=out/'invsqrt.kmb';d=km.Circuit('\n'.join(z for i in range(len(ls)) for z in emit(i))+'\n')
        d.to_file(dest,format='kmb'); dl=str(d).splitlines()
        data.update(sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),width=d.num_qubits,rotations=len(rotations(dl)))
        for seed in (61,503):
            a,*_,sa=report(c,ls,seed,None); b,*_,sb=report(d,dl,seed,None)
            assert not (a!=b).any() and sb['input_restored'] and sb['ancilla_clean']
            assert abs(sa['paid_mean']-sb['paid_mean']-len(hits))<1e-9
            data['checks'][seed]=dict(before=sa,after=sb,phase_differences=0)
    (out/'elision.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args(); main(a.parent,a.out)
