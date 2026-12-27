"""Select local history code corrections by a bounded residual approximation and exact reranking."""
import argparse, itertools,json,pickle,sys
from pathlib import Path
import numpy as np
from scipy import linalg as la
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from donor_screen import packed

def solve(src,books_path,ref_path,out):
    z=np.load(src);books=pickle.load(open(books_path,'rb'))
    edges=z['tree_edges'];w=z['W'];words=z['angle_words'];F=np.load(ref_path)['F']
    proj=packed(words,edges)
    r,b,c=w.shape;D=proj[:,76:].reshape(len(F),r,b).transpose(1,0,2)
    X=D@w;xx=np.concatenate(X,axis=1);E=xx@xx.T-F;e2=la.norm(E)
    banks=sorted(set(k for k,g,m in books));candidates=[];seen=0
    for g in range(r):
        offset=76+g*b;ow=words[offset:offset+b]
        B=X[g]@w[g].T; T=B.T@B; C=w[g]@w[g].T; EB=E@B
        for begin,end in itertools.combinations(banks+[15],2):
            masks=[m for k,t,m in books if k==begin and g==t and m.bit_count()<=11 and (end==15 or (end,g,m) in books)]
            if not masks: continue
            support=[[j for j in range(b) if m>>(j+offset)&1] for m in masks]
            for lane in range(5):
                for pb in [0,1]:
                    ww=ow.copy();cols=np.arange(begin*5+lane,end*5,5);ww[:,cols]^=1<<pb
                    diff=packed(ww,edges)-D[g]
                    S=diff.T@diff;M=diff.T@B;drt=np.sum(diff*EB,axis=0)
                    for m,ids in zip(masks,support):
                        u=np.ix_(ids,ids);ss,mm,cc,tt=S[u],M[u],C[u],T[u]
                        a=ss@cc
                        rsq=max(0.,np.sum(a*a.T))
                        delta=4*sum(drt[ids])+2*np.sum(ss*tt)+2*np.sum(mm*mm.T)+4*np.sum(mm.T*a)+rsq
                        bound=2*e2*np.sqrt(rsq);seen+=1
                        candidates.append((delta-bound,g,begin,end,lane,pb,m,delta))
        print('group',g,'candidates',seen,flush=True)
    # Certified ordering: evaluate all keys whose lower bound can beat best.
    candidates.sort()
    checked=[];cache={}
    for lb,g,k,e,lane,pb,m,est in candidates:
        if len(checked)>60 and lb>sorted(x[0] for x in checked)[59]+1e-16:break
        offset=76+g*b;ids=[j for j in range(b) if m>>(offset+j)&1]
        key=g,k,e,lane,pb
        if key not in cache:
            ww=words[offset:offset+b].copy();ww[:,np.arange(k*5+lane,e*5,5)]^=1<<pb
            diff=packed(ww,edges)-D[g]
            cache[key]=diff.T@(E@diff)
        ix=np.ix_(ids,ids);delta=est+2*np.sum((w[g,ids]@w[g,ids].T)*cache[key][ix])
        checked.append((delta,dict(group=g,begin=k,end=e,lane=lane,pb=pb,rows=[offset+j for j in ids],e2_mha=1000*float(np.sqrt(e2**2+delta)))))
    checked.sort(key=lambda v:v[0])
    best=checked[0][1];ww=words.copy()
    ww[np.ix_(best['rows'],np.arange(5*best['begin']+best['lane'],5*best['end'],5))]^=1<<best['pb']
    PP=packed(ww[76:],edges).reshape(len(F),r,b).transpose(1,0,2);xa=np.concatenate(list(PP@w),axis=1)
    dense_mha=1000*la.norm(xa@xa.T-F)
    np.testing.assert_allclose(dense_mha,best['e2_mha'],rtol=1e-10)
    result=dict(base_mha=1000*float(e2),candidates=seen,exact_reranks=len(checked),dense_mha=float(dense_mha),top=[v for _,v in checked[:60]])
    out.write_text(json.dumps(result,indent=2));print('best',best,flush=True)
if __name__=='__main__':
    solve(*map(Path,sys.argv[1:5]))
