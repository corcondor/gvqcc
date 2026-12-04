"""Partition lower bounds from biorthogonal orbitals, independent of rank.

For changed atoms in group G, use S spanned by their dual columns.
Every group-diagonal model maps S into col(D_G).  For T perpendicular
to both S and D_G, the S,T cross block and its transpose are separate
orthogonal residual components. Combine their squared norms with the
orthogonal residual of the global union span.  This is a float64 bound.
"""
import argparse,json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from affine_regroup import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def run(parent,reference,screen,out):
    z=np.load(parent);rows=z['angle_words'];r,b,c=z['W'].shape
    D=packed(reconstruct_u_vectors(rows[76:]/64,z['tree_edges']))
    Q,R=la.qr(D,mode='economic',check_finite=False)
    F=np.load(reference)['F'];Fq=Q.T@(F@Q);base=la.norm(F-Q@Fq@Q.T)**2
    dual=la.solve_triangular(R.T,np.eye(r*b),lower=True,check_finite=False)
    cache={};ans=[]
    for t in json.loads(screen.read_text())['results']:
        swaps={}
        for ia,ib in t['pairs']:
            i,j=ia-76,ib-76;ga,gb=i//b,j//b
            swaps.setdefault(ga,[]).append((i,j));swaps.setdefault(gb,[]).append((j,i))
        lower=base
        for g,ex in swaps.items():
            key=(g,tuple(sorted(ex)))
            if key not in cache:
                new=np.arange(g*b,(g+1)*b)
                before,after=np.array(ex).T
                new[before-g*b]=after
                S,_=la.qr(dual[:,after],mode='economic',check_finite=False)
                V,_=la.qr(R[:,new],mode='economic',check_finite=False)
                Y=Fq@S
                A=Y-V@(V.T@Y)
                U,RU=la.qr(S-V@(V.T@S),mode='economic',check_finite=False)
                if np.min(abs(np.diag(RU)))<1e-12:raise ValueError('rank')
                B=A-U@(U.T@A)
                cache[key]=max(la.norm(A)**2,2*la.norm(B)**2)
            lower=max(lower,base+cache[key])
        ans.append(dict(d=t['d'],control=t['control'],bias=t['bias'],lower_mha=float(1e3*np.sqrt(lower)),projected_mha=t['projected_e2_mha']))
    result=dict(global_union_floor_mha=1e3*np.sqrt(base),partitions=len(ans),above_20=sum(x['lower_mha']>20 for x in ans),range=[min(x['lower_mha'] for x in ans),max(x['lower_mha'] for x in ans)],results=ans)
    out.write_text(json.dumps(result,indent=2));print({k:v for k,v in result.items() if k!='results'},flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['parent','reference','screen','out']:p.add_argument(k,type=Path)
    a=p.parse_args();run(a.parent,a.reference,a.screen,a.out)
