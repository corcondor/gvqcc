"""Find physically group-preserving nonlinear address involutions driven by the five persistent word tags."""
import argparse,json
from pathlib import Path
import numpy as np

def nullspace(constraints,n):
    basis={}
    for val in constraints:
        x=int(val)
        while x:
            j=x.bit_length()-1
            if j not in basis:basis[j]=x;break
            x^=basis[j]
    null=[]
    for free in sorted(set(range(n))-set(basis)):
        v=1<<free
        for j,x in sorted(basis.items()):
            if (v&x).bit_count()&1:v|=1<<j
        null.append(v)
    return null

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('family',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--permute-head',action='store_true');a=ap.parse_args()
    z=np.load(a.family/'submission.npz');w=z['angle_words'].reshape(1219,15,5);tag=((w>>6)^(w>>5))&1
    assert np.all(tag==tag[:,0:1,:])
    tags=(tag[:,0,:]*(1<<np.arange(5))).sum(axis=1)
    addr=np.arange(len(w));g=(addr-76)//127
    labels=addr|(tags<<11)|(1<<16)
    candidates={}
    for v in range(1,2048):
        partner=addr^v;safe=np.minimum(partner,len(w)-1)
        good=((addr>=76)|a.permute_head)&(partner<len(w))&(g==g[safe])&(tags==tags[safe])
        if not good.any():continue
        equations=list(labels[~good])+[v]
        gen=nullspace(equations,17)
        coeff=[0]
        for f in gen:coeff += [x^f for x in coeff]
        for a0 in coeff[1:]:
            active=addr[np.array([(int(y&a0).bit_count()&1)!=0 for y in labels])]
            if not len(active):continue
            assert np.all(good[active]) and set(active.tolist())==set((active^v).tolist())
            dest=tuple(np.sort(active).tolist())
            k=(v,dest)
            if k not in candidates or a0.bit_count()<candidates[k].bit_count():candidates[k]=a0
    rows=sorted([dict(translation=v,control=f,groups=np.unique(g[list(ii)]).tolist(),active_rows=ii) for (v,ii),f in candidates.items()],key=lambda r:len(r['active_rows']))
    result=dict(count=len(rows),one_group=sum(len(x['groups'])==1 for x in rows),smallest=[(len(x['active_rows']),x['groups']) for x in rows[:5]],maps=rows)
    a.out.write_text(json.dumps(result)+'\n');print({k:v for k,v in result.items() if k!='maps'})
if __name__=='__main__':main()
