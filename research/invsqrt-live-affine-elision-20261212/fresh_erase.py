#!/usr/bin/env python3
"""Use measured uncompute for product ancillas held across a computation window."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from elide import PIN,report
from trace_kmb import km,rotations,N

def collect(lines):
    depth=0; last={}; pairs={}
    for i,l in enumerate(lines):
        op,*a=l.split()
        if op=='PUSH_CONDITION':depth+=1
        if op=='POP_CONDITION':depth-=1
        if op not in ('CCX','X','CX','HMR','SWAP','CSWAP','R'):continue
        p=[int(w[1:]) for w in a if w.startswith('q')]
        writes=p[-2:] if op in ('SWAP','CSWAP') else p[:1] if op in ('R','HMR') else p[-1:]
        for t in writes:
            was=last.pop(t,None)
            if depth or 'if' in a or op!='CCX':continue
            if was is not None:
                pairs[i]=(was,t,p[:2])
            last[t]=i
    return pairs

def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src)); ls=str(c).splitlines()
    pairs=collect(ls)
    x=np.unique(np.r_[np.arange(1,1581),np.arange(N-100,N+1),np.random.default_rng(173).integers(1,N+1,8192)])
    hits=pairs.copy(); killed={}
    def chk(seed,x):
        start={a:(i,t) for i,(a,t,_) in hits.items()}
        def cb(i,q,sc):
            if i in start:
                j,t=start[i]
                if q[t].any():
                    killed[j]=['unclean_before_computation',i];hits.pop(j)
            if i in hits:
                j,t,(a,b)=hits[i]
                if np.any(q[t]^(q[a]&q[b])):
                    killed[i]=['product_changed_before_uncompute',i];hits.pop(i)
        report(c,ls,seed,cb,x)
    chk(28,x); n=len(hits);print('paired',len(pairs),'screen',n,flush=True)
    for seed in (17,31,117):
        if hits:chk(seed,None)
    print('full survivors',hits,flush=True)
    out.mkdir(exist_ok=True,parents=True)
    r=dict(parent=PIN,tested_pairs=len(pairs),screen_hits=n,replacements=hits,checks={})
    if hits:
        used=set()
        for i,(j,t,_) in list(hits.items()):
            if j in used:del hits[i]
            else:used.update([i,j])
        def emit():
            b=c.num_bits
            for i,v in enumerate(ls):
                if i not in hits:yield v;continue
                _,t,(q1,q2)=hits[i]
                yield f'HMR q{t} b{b}'
                yield f'CZ q{q1} q{q2} if b{b}'
                b+=1
        dst=out/'fresh_erase.kmb'; d=km.Circuit('\n'.join(emit())+'\n')
        d.to_file(dst,format='kmb');dl=str(d).splitlines()
        r.update(sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),width=d.num_qubits,rotations=len(rotations(dl)))
        for seed in (61,503):
            a,*_,sa=report(c,ls,seed,None);b,*_,sb=report(d,dl,seed,None)
            diff=int(np.count_nonzero(a!=b))
            assert sb['input_restored'] and sb['ancilla_clean'] and diff==0
            r['checks'][seed]=dict(before=sa,after=sb,phase_differences=diff)
    (out/'fresh_erase.json').write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
