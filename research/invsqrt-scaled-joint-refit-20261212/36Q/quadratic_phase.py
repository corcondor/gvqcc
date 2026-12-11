#!/usr/bin/env python3
"""Replace a paid three-wire phase by an exact quadratic phase on reachable states."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib,itertools,json
import numpy as np
from elide import PIN,fit
from guarded import engine
from trace_kmb import km,N,rotations

def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(a.parent)); ls=str(c).splitlines(); rp=engine()
    n=c.num_qubits; mon=[()]+[(j,) for j in range(n)]+list(itertools.combinations(range(n),2))
    X=np.unique(np.r_[np.arange(1,1537),np.arange(N-500,N+1),np.random.default_rng(2084).integers(1,N+1,30720)])
    found={}; acc={}
    def batch(c,ls,s,fn=None,x=None):
        return rp(c,ls,N if x is None else len(x),s,[],set(),xs=x,effect=fn)
    def setup(i,q,op,args,m):
        if op!='CCZ':return
        aa,bb,cc=(int(w[1:]) for w in args)
        rows=np.column_stack([np.unpackbits(m,bitorder='little')]+[np.unpackbits(q[j],bitorder='little') for j in range(n)])
        rows=rows[rows[:,0]!=0,1:]
        if len(rows):acc.setdefault(i,[]).append((np.packbits(rows,axis=1,bitorder='little'),tuple((aa,bb,cc))))
        else:acc.setdefault(i,[])
    for s in (3,11,137):
        batch(c,ls,s,setup,X)
    for idx,ts in acc.items():
        if not ts:found[idx]=[];continue
        z=np.unpackbits(np.concatenate([t[0] for t in ts]),axis=1,bitorder='little',count=n)
        aa,bb,cc=ts[0][1]
        basis={k:np.packbits(np.logical_and.reduce([z[:,j] for j in m],axis=0) if m else np.ones(len(z),dtype=np.uint8),bitorder='little') for k,m in enumerate(mon)}
        y=np.packbits(z[:,aa]&z[:,bb]&z[:,cc],bitorder='little')
        g=fit(basis,y)
        if g is not None:found[idx]=[v for k,v in enumerate(mon) if g>>k&1]
    emit=found.copy(); killed={}; cnt={}
    def exact(i,q,op,args,m):
        if i not in emit:return
        aa,bb,cc=(int(w[1:]) for w in args)
        y=(q[aa]&q[bb]&q[cc])&m
        for instr in emit[i]:
            a=m.copy()
            for j in instr:a&=q[j]
            y^=a
        if y.any():killed[i]=int(np.unpackbits(y).sum());del emit[i]
        else:cnt[i]=int(np.unpackbits(m).sum())
    if emit:
        for s in (13,113,3005):batch(c,ls,s,exact)
    archive={i:k for i,k in emit.items() if cnt[i]>0}
    print('CCZs',len(acc),'sample matches',list(found),'verified_nonzero',list(archive),flush=True)
    out=a.out;out.mkdir(exist_ok=True,parents=True)
    rec=dict(parent=PIN,ccz_sites=len(acc),panel_inputs=len(X),samples=found,rejected=killed,active_replacements=archive,conditional_executions=cnt)
    if archive:
        upd=[]
        for i,l in enumerate(ls):
            if i not in archive:upd.append(l);continue
            cond=" if "+l.split(" if ")[1] if " if " in l else ""
            for z in archive[i]:
                op={0:"NEG",1:"Z",2:"CZ"}[len(z)]
                upd.append(" ".join([op]+[f"q{j}" for j in z])+cond)
        q=km.Circuit("\n".join(upd)+"\n");dst=out/'phase_quadratic.kmb';q.to_file(dst,format='kmb')
        rec.update(sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),checks={})
        for s in (23,503):
            f,*_,fr=batch(c,ls,s);h,*_,rr=batch(q,str(q).splitlines(),s)
            assert np.array_equal(f,h) and rr['input_restored'] and rr['ancilla_clean']
            rec['checks'][s]={"previous":fr,"new":rr,"phase_difference":0}
    (out/'quadratic.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':
    p=ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
