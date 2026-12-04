"""Exact finite fixed-coefficient test of every same-block dyad for a five-angle batch.

Use Cauchy--Schwarz to skip the dense contraction only when its sign cannot
produce a gain. This is a numerical test on the supplied dictionary/factors.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('npz',type=Path);p.add_argument('reference',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    z=np.load(a.npz);F=np.load(a.reference)['F'];words=z['angle_words']
    edges=z['tree_edges'];w=z['W'];r,b,c=w.shape
    orig=packed(words,edges).T;D=orig[76:].reshape(r,b,-1)
    X=D.transpose(0,2,1)@w;xx=np.column_stack(list(X));E=xx@xx.T-F
    err=la.norm(E);positive=[];evaluated=0;screened=0;smallest=None
    for g in range(r):
        offset=76+b*g;stop=offset+b
        aa,bb=np.array([(i,j) for i in range(offset,stop) for j in range(i+1,min(stop,16*((i>>4)+1)))]).T
        t=(X[g]@w[g].T).T;et=t@E;gram_w=w[g]@w[g].T;gram_t=t@t.T
        for k in range(15):
            sl=slice(k*5,k*5+5)
            for start in range(0,len(aa),96):
                i=aa[start:start+96];j=bb[start:start+96];ids=np.column_stack([i-offset,j-offset]);n=len(ids)
                wi=words[i].copy();wj=words[j].copy();wi[:,sl]=words[j,sl];wj[:,sl]=words[i,sl]
                delta=np.stack([packed(wi,edges).T-orig[i],packed(wj,edges).T-orig[j]],axis=1)
                tsel=t[ids];wt=gram_w[ids[:,:,None],ids[:,None,:]];tt=gram_t[ids[:,:,None],ids[:,None,:]]
                tr=lambda mat: np.trace(mat,axis1=1,axis2=2)
                ss=delta@delta.transpose(0,2,1);mm=delta@tsel.transpose(0,2,1);prod=ss@wt
                quartic=np.maximum(tr(prod@prod),0.)
                known=4*np.sum(delta*et[ids],axis=(1,2))+2*tr(ss@tt)+2*tr(mm@mm)+4*np.sum(mm.transpose(0,2,1)*prod,axis=(1,2))+quartic
                lower=known-2*err*np.sqrt(quartic)
                screened+=n
                # Treat borderline values conservatively and check them explicitly.
                for q in np.flatnonzero(lower<1.e-13):
                    dd=delta[q];val=float(known[q]+2*np.sum(wt[q]*(dd@E@dd.T)))
                    evaluated+=1
                    if smallest is None or val<smallest['change_squared_Ha']:
                        smallest=dict(group=g,bank=k,rows=[int(i[q]),int(j[q])],change_squared_Ha=val,e2_mha=float(1000*np.sqrt(err**2+val)))
                    if val < -1.e-14:
                        positive.append(dict(group=g,bank=k,rows=[int(i[q]),int(j[q])],e2_mha=float(1000*np.sqrt(err**2+val))))
    positive.sort(key=lambda v:v['e2_mha'])
    # Cross-check the most promising dense-contraction case using full Hamiltonian reconstruction.
    if smallest:
        i,j=smallest['rows'];k=smallest['bank'];ww=words.copy();s=slice(5*k,5*k+5);ww[[i,j],s]=ww[[j,i],s]
        dx=packed(ww[76:],edges).reshape(len(F),r,b).transpose(1,0,2)@w
        nx=np.column_stack(list(dx));exact=1000*la.norm(nx@nx.T-F)
        np.testing.assert_allclose(exact,smallest['e2_mha'],atol=1.e-8)
        smallest['dense_mha']=float(exact)
    result=dict(parent_e2_mha=float(1000*err),considered=screened,finite_dense_contractions=evaluated,
                improved_at_fixed_factors=len(positive),best_checked=smallest,top=positive[:100],tolerance_squared_Ha=1e-14)
    a.output.write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='top'},flush=True)
if __name__=='__main__':main()
