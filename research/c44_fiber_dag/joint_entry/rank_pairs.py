"""Bound the exact finite Gram residual of coupled row changes, then refine the shortlist."""
from pathlib import Path
from collections import defaultdict
import argparse,sys,json
import numpy as np
import scipy.linalg as la

def main():
    p=argparse.ArgumentParser();p.add_argument('--family',type=Path,required=True);p.add_argument('--reference',type=Path,required=True);p.add_argument('--physics',type=Path,required=True);p.add_argument('--candidates',type=Path,required=True);p.add_argument('--singles',type=Path,nargs='+',required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--top',type=int,default=24);a=p.parse_args();sys.path.insert(0,str(a.physics))
    from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
    z=dict(np.load(a.family/'submission.npz'));words=z['angle_words'];edges=z['tree_edges'];C=z['W'];ii,jj=np.tril_indices(76);weights=np.where(ii==jj,1.,np.sqrt(2.))
    def atoms(V):
        U=reconstruct_u_vectors(V/64.,edges);return U[:,ii]*U[:,jj]*weights
    P=atoms(words);X=P[76:].reshape(9,127,-1).transpose(0,2,1)@C;xx=np.concatenate(X,axis=1);E=xx@xx.T-np.load(a.reference)['F'];base=np.sum(E*E);norm=np.sqrt(base)
    t0=np.zeros((len(words),len(E)));et=t0.copy()
    for g in range(9):
        sl=slice(76+127*g,76+127*(g+1));t0[sl]=(X[g]@C[g].T).T
    et=t0@E
    def signature(r):return tuple([r['bank'],r['index'],r['da'],r['db'],r['aff']]+r['rows'])
    single={}
    for p in a.singles:
        for r in json.loads(p.read_text()):
            single[signature(r)]=np.array(r['words'])^words[r['rows']]
    rs=json.loads(a.candidates.read_text());by=defaultdict(list);mixed_count=0
    for j,r in enumerate(rs):
        idx=r['rows'];arr=np.array(r['words'])^words[idx]
        for patch in r['patches']:
            rr=[idx.index(row) for row in patch['rows']];arr[rr]^=single[signature(patch)]
        r['mixed']=bool(np.any(arr));mixed_count+=r['mixed'];by[len(idx)].append(j)
    bounds=[]
    def inputs(ijs):
        ids=np.array([rs[j]['rows']for j in ijs]);t=t0[ids];tc=et[ids];w=C[(ids-76)//127,(ids-76)%127]
        new=np.array([rs[j]['words']for j in ijs]);b,n,m=new.shape
        d=atoms(new.reshape(-1,m)).reshape(b,n,-1)-P[ids]
        dm=d@d.transpose(0,2,1);cc=w@w.transpose(0,2,1);tt=t@t.transpose(0,2,1);mm=d@t.transpose(0,2,1);aa=dm@cc
        linear=4*np.sum(d*tc,axis=(1,2))
        common=linear+2*np.sum(dm*tt,axis=(1,2))+2*np.sum(mm*mm.transpose(0,2,1),axis=(1,2))+4*np.sum(mm.transpose(0,2,1)*aa,axis=(1,2))+np.sum(aa*aa.transpose(0,2,1),axis=(1,2))
        bound=2*norm*np.sum(dm*cc,axis=(1,2));return d,cc,common,bound
    for js in by.values():
        for i in range(0,len(js),48):
            ix=js[i:i+48];_,_,v,b=inputs(ix)
            bounds.extend((float(x-y),j)for j,x,y in zip(ix,v,b))
    bounds.sort();best=[];bestmix=[];examined=0;cutoff=1e9
    for lower,j in bounds:
        if lower>cutoff+1e-13:break
        d,cc,v,_=inputs([j]);d=d[0];df=v[0]+2*np.sum(cc[0]*(d@(E@d.T)))
        row=dict(id=rs[j]['id'],index=j,mixed=rs[j]['mixed'],e2=float(1000*np.sqrt(base+df)),change=float(df),rows=rs[j]['rows'],kinds=[q['kind'] for q in rs[j]['patches']])
        best=sorted(best+[row],key=lambda r:r['change'])[:a.top]
        if rs[j]['mixed']:bestmix=sorted(bestmix+[row],key=lambda r:r['change'])[:a.top]
        examined+=1
        if len(best)==a.top and len(bestmix)==a.top:cutoff=max(best[-1]['change'],bestmix[-1]['change'])
    print('total',len(rs),'mixed',mixed_count,'exact',examined,'best',best[:2],'bestmixed',bestmix[:2],flush=True)
    a.out.mkdir(exist_ok=True);(a.out/'rank.json').write_text(json.dumps(dict(total=len(rs),mixed=mixed_count,refined=examined,top=best,top_mixed=bestmix),indent=2))
    ix=sorted({r['index']for r in best+bestmix});(a.out/'short.json').write_text(json.dumps([rs[i] for i in ix],separators=(',',':')))
if __name__=='__main__':main()
