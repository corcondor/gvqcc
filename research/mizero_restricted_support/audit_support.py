#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Full-domain band-support audit, exact owner-selected #466 source.
No new candidate, no official score claim. Inherited NOTICE and license apply:
Syed Asad Ali, maoxin123, Elias T.-H. Shieh and team, Mizero Lucky Gall.
"""
import base64,lzma,collections,json,sys,random
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'mizero_rank_code'))
import audit as old
from audit import read,write,reconstruct,sha,DONOR_B64,fuse
SOURCE='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
def add(B,v):
    while v:
        j=v.bit_length()-1
        if j in B:v^=B[j]
        else:B[j]=v;return
def intersect(U,V):
    B={j:(v,0) for j,v in U.items()};out={}
    for v in V.values():
        x=w=v
        while x:
            j=x.bit_length()-1
            if j in B:a,b=B[j];x^=a;w^=b
            else:B[j]=(x,w);break
        if not x:add(out,w)
    return out
def mv(M,v):
    return sum(((v&r).bit_count()%2)<<i for i,r in enumerate(M))
def capture(rows,nb,seed):
    U={};counts=collections.Counter()
    for start in range(1,3133453,262144):
        xs=np.arange(start,min(start+262144,3133453),dtype=np.uint32)
        sn=old.capture(rows,xs,seed+start,nb)
        n=len(xs);q=sn[34713];m=old.get_masks(sn,n)
        data=np.zeros(n,np.uint32)
        for i in range(20):data|=old.pack(q[i],n).astype(np.uint32)<<i
        for p,g in m.items():
            B=U.setdefault(p,{})
            for v in np.unique(data[old.pack(g,n).astype(bool)]):add(B,int(v)|(1<<20))
            counts[p]+=g.bit_count()
    assert sum(counts.values())==3133452
    return U,counts
def main():
    raw=fuse(reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True))))
    assert sha(raw)==SOURCE
    h,regs,rows=read(raw)
    U,c=capture(rows,h[3],4312);V,d=capture(rows,h[3],9981)
    assert U.keys()==V.keys() and all(len(B)==len(V[p])==len(intersect(B,V[p])) for p,B in U.items())
    ps=sorted(U);M={p:old.extract(rows,34713,35039,list(range(20)),p) for p in ps};m=len(ps)
    pairs=list(combinations(range(m),2));D=[];cert={}
    for i,j in pairs:
        p,q=ps[i],ps[j];J=intersect(U[p],U[q])
        delta=[mv(M[p],v)^mv(M[q],v) for v in J.values()]
        B={}
        for v in delta:add(B,v)
        D.append(len(B));cert[f'{p},{q}']={'intersection_basis':list(J.values()),'delta':delta,'rank':len(B)}
    assert [cert[k]['rank'] for k in ('0,256','0,512','256,512')]==[16,18,18]
    assert sum(D)==430
    masks=np.arange(1,1<<(m-1),dtype=np.uint32)
    C=np.stack([((masks>>i)^(masks>>j))&1 for i,j in pairs]).astype(float)
    obj=np.ones(len(masks))
    lp=linprog(obj,A_ub=-C,b_ub=-np.array(D),bounds=(0,None),method='highs')
    ilp=milp(obj,integrality=np.ones(len(masks)),bounds=Bounds(0,np.inf),constraints=LinearConstraint(csc_matrix(C),D,np.inf),options={'time_limit':20})
    assert lp.success and abs(lp.fun-26)<1e-7 and ilp.success and abs(ilp.fun-26)<1e-7
    out={'source':SOURCE,'qubits':36,'whole_input_panels':[3133452,3133452],'affine_rank':{p:len(U[p])-1 for p in ps},'supports':{p:list(U[p].values()) for p in ps},'counts':dict(c),'pair_certificates':cert,'sum_distances':sum(D),'plotkin':15,'lp':lp.fun,'integer_mask_code':ilp.fun,'cut_masks':[int(v) for v,x in zip(masks,ilp.x) if x>0.5],'cut_multiplicity':[int(round(x)) for x in ilp.x if x>0.5],'official':False,'adopted':False}
    Path('restricted_support_receipt.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['source','whole_input_panels','affine_rank','sum_distances','lp','integer_mask_code']},indent=2))
if __name__=='__main__':main()
