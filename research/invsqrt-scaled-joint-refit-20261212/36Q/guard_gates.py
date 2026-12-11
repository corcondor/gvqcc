#!/usr/bin/env python3
"""Try paying a classical gate only on measurement outcomes where its action is nonzero."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib,inspect,json
import numpy as np
import trace_kmb as tm
from elide import PIN,action

def engine():
    s=inspect.getsource(tm.replay).replace('callback=None):','callback=None,probe=None):')
    s=s.replace("        if op=='HMR':","        if probe is not None:probe(i,q,op,args,m,b)\n        if op=='HMR':")
    g=dict(vars(tm));exec(s,g);return g['replay']

def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    c=tm.km.Circuit.from_file(str(a.parent));ls=str(c).splitlines();rp=engine()
    N=tm.N
    # Only already-written bits and positive guards (no extra classical inversion).
    signatures={}; cand={}; before_n={};after_n={};front=[]
    ntest=np.unique(np.r_[np.arange(1,4608),np.arange(N-999,N+1),np.random.default_rng(14).integers(1,N+1,32768)])
    def sample(i,q,op,p,m,b):
        if op=='HMR':
            j=int(p[1][1:])
            if j in front:front.remove(j)
            front.append(j);return
        if op not in ('CCX','CSWAP','CCZ'):return
        before_n[i]=np.unpackbits(m).sum()
        if before_n[i]==0:return
        h=action(q,op,tuple(int(j[1:]) for j in p),m)
        if not h.any():return
        J=[j for j in front[-a.window:] if b[j] is not None and np.any(m&~b[j]) and not np.any(h&~b[j])]
        if J:cand[i]=J
    def run(c,ls,s,x,probe):
        return rp(c,ls,N if x is None else len(x),s,[],set(),xs=x,probe=probe)
    run(c,ls,17,ntest,sample)
    print('sample hits',sum(map(len,cand.values())),len(cand),flush=True)
    init={i:vv[:] for i,vv in cand.items()}
    def check(i,q,op,p,m,b):
        if i not in cand:return
        h=action(q,op,tuple(int(j[1:]) for j in p),m)
        vv=[j for j in cand[i] if b[j] is not None and not np.any(h&~b[j])]
        if vv:
            cand[i]=vv;after_n[i]={j:int(np.unpackbits(m&~b[j]).sum()) for j in vv}
        else:del cand[i]
    for s,x in [(113,ntest),(227,ntest),(-1,None),(17,None),(31,None),(173,None)]:
        if cand:run(c,ls,s,x,check)
    edits={i:max(v,key=lambda j:after_n[i][j]) for i,v in cand.items() if max(after_n[i].values())>0}
    rec=dict(parent=PIN,panel_inputs=len(ntest),window=a.window,initial=init,full_survivors=cand,edits=edits)
    if edits:
        new=[v+(" " if " if " in v else " if ")+f'b{edits[i]}' if i in edits else v for i,v in enumerate(ls)]
        nc=tm.km.Circuit('\n'.join(new)+'\n');dst=a.out/'guarded_paid.kmb';nc.to_file(dst,format="kmb")
        rec.update(sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),checks={})
        for s in (77,159,863):
            f,*_,p=run(c,ls,s,None,None);z,*_,q=run(nc,str(nc).splitlines(),s,None,None)
            assert np.array_equal(f,z) and q['input_restored'] and q['ancilla_clean']
            rec['checks'][s]=dict(parent=p,rewrite=q)
    (a.out/'paid_masks.json').write_text(json.dumps(rec,indent=2)+'\n')
    print('surviving',edits,flush=True)
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--window',type=int,default=96);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True);main(a)
