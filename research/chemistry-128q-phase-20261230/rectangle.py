"""Second pass for terminal 8-slot windows. Only separable regular controls."""
from drop import read, add, ids, app, N
import json
import argparse
from pathlib import Path
from itertools import combinations

def rank(seq):
    B={}
    for v in seq:add(B,v)
    return len(B)

def column(v,j):
    return sum(((v>>(16*i+j))&1)<<i for i in range(76))

def rect(cols,v):
    a=column(v,cols[0])
    M=(1<<76)-1
    return [(b^a)^(M*((b^a)&1)) for b in (column(v,j)for j in cols[1:])]

def supplementary(folder,r):
    k=r['bank']
    vals,steps,mxy,u,lin=read(folder,k)
    slots=r['windows']['exceptions']
    product=[v&((1<<N)-1) for v in vals[47:]]
    nh=next(i for i,(pos,d,l) in enumerate(steps) if d<46)
    controlset=vals[:12]+[vals[j]^vals[j-1]for j in (18,25,32,39,46)]+product[:nh]
    regular=[0]+[j for j in range(1,16)if not any(rect([0,j],v)[0] for v in controlset)]
    assert len(regular)==13
    for s in slots:
        mask=sum(1<<(47+i)for i in s)
        assert min(s)>=nh and not any((a|b)&mask for a,b in mxy)
        R=[rect(regular,product[i]) for i in s]
        mats=[sum(z<<(76*j) for j,z in enumerate(t)) for t in R]
        image=[(v&mask)>>47 for v in lin[:46]]
        coords=[sum(((v>>i)&1)<<j for j,i in enumerate(s))for v in image]
        assert rank(mats)==len(s)
        F={0}
        for c in coords:F|={x^c for x in F}
        possible=[]
        for x in F-{0}:
            if rank(app([t[j]for t in R],x) for j in range(len(regular)-1))<=2:
                possible.append(x)
        yield dict(bank=k,start=s[0],regular=regular,dimension=rank(coords),
                   rank_at_most_two=len(possible),span=rank(possible))
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('results',type=Path)
    a=p.parse_args()
    z=json.loads(a.results.read_text())
    records=[v for r in z['results'] if r['windows']['exceptions'] for v in supplementary(a.folder,r)]
    print(json.dumps(records,indent=2))
