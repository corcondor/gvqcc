"""Finite rank witnesses; input extracted from pinned 3185 physical KMB."""
import json, random, collections, sys
from pathlib import Path

def add(B,v):
    while v:
        p=v.bit_length()-1
        if p not in B: B[p]=v; return True
        v^=B[p]
    return False

def witness(rows,ct,lo,hi):
    formal=[0 if s=='0' else 1 if s=='1' else 1<<(i+1) for i,s in enumerate(ct)]
    raw={};k=0;mask=((1<<901)-1)^1
    for o,a,b,t,m,c in rows:
        if o==17: formal[a]^=1
        elif o==33: formal[b]^=formal[a]
        elif o==34: formal[a],formal[b]=formal[b],formal[a]
        elif o==49:
            add(raw,formal[a]&mask);add(raw,formal[b]&mask)
            formal[t]^=1<<(901+k);k+=1
        else:raise ValueError(o)
    assert k==72
    piv=sorted(p-1 for p in raw);N=1024;T=(1<<N)-1;seed=318500000+lo;rng=random.Random(seed)
    q=[T if s=='1' else 0 for s in ct]
    for j,w in enumerate(piv):
        assert ct[w] not in '01'
        q[w]=(rng.getrandbits(N-len(piv)-1)<<(len(piv)+1))|(1<<(j+1))
    V={};add(V,T)
    for v in q:add(V,v)
    r0=len(V);k=0;rec={}
    for o,a,b,t,m,c in rows:
        if o==17:q[a]^=T
        elif o==33:q[b]^=q[a]
        elif o==34:q[a],q[b]=q[b],q[a]
        elif o==49:
            p=q[a]&q[b];q[t]^=p;k+=1
            if k<=42:add(V,p)
            if k==57:
                H=V.copy()
                for x in q:add(H,x)
                rec[57]=len(H)-len(V)
    assert k==72
    H=V.copy()
    for x in q:add(H,x)
    return dict(lo=lo,hi=hi,variables=len(piv),pivots=piv,affine_rank=r0,prefix_product_rank=len(V)-r0,residual57=rec[57],residual72=len(H)-len(V),seed=seed)

def main():
    D=Path(sys.argv[1]);out=Path(sys.argv[2]);C={}
    for line in (D/'constants72.tsv').read_text().splitlines():
        a,b,n,s=line.split()
        if n=='entry':C[int(a)]=s
    sites=[tuple(map(int,l.split())) for l in (D/'blocks.tsv').read_text().splitlines() if int(l.split()[2]) in (70,72)]
    results=[]
    with open(D/'rows7270.tsv') as f:
        for lo,hi,n,d in sites:
            rows=[]
            for i in range(lo,hi):
                j,*r=map(int,next(f).split());assert i==j;rows.append(r)
            if n==72:results.append(witness(rows,C[lo],lo,hi))
        assert not f.readline()
    out.write_text(json.dumps(results,indent=2))
    print('blocks',len(results),'lanes',1024)
    for key in ('prefix_product_rank','residual57','residual72'):
        print(key,dict(collections.Counter(r[key] for r in results)))
    print('fixed-prefix reduction upper bound',sum(30-x['residual72'] for x in results))
if __name__=='__main__':main()
