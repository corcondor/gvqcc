"""Reconstruct a five-level chain by affine cuts on the exact R=erased care set. First witness only."""
from functools import reduce,lru_cache
from itertools import combinations
from pathlib import Path
import json
U,Y0=json.loads(Path('projection333.json').read_text())
M=(1<<len(U))-1
def pack(values,j=0):return sum(((v>>j)&1)<<k for k,v in enumerate(values))
Y=pack(Y0)
i,o,j,l,h,n,z,r,b,c,d,e=[pack(U,j0)for j0 in range(12)]
I=i&j;J=(d^r)&(c^r)
C=(l^j)&(i^j^n)
E=Y^M^i^j^(I&n)
assert not E&~C
A=[i,o,j,h,z,r,b,c,d,e,I,J,C]
def reduce_gf2(K,v,p=0,insert=False):
    while v:
        d=v.bit_length()
        if d not in K:break
        x,y=K[d];v^=x;p^=y
    if v and insert:K[v.bit_length()]=v,p
    return v,p
def fit(care):
    K={};basis=[]
    for j0,a in enumerate(A):
        if reduce_gf2(K,a&care,1<<j0,True)[0]:basis.append(j0)
    v,u=reduce_gf2(K,E&care)
    return (u if not v else None),basis
def admit(care,k):
    K={}
    for d0 in range(k+1):
        for S in combinations(A[:-1],d0):reduce_gf2(K,reduce(int.__and__,S,care),insert=True)
    return not reduce_gf2(K,E&care)[0]
@lru_cache(None)
def go(care,k):
    x,B=fit(care)
    if x is not None:return (), (x,)
    if not k or not admit(care,k+1):return None
    pairs=[(0,0)]
    for j0 in B:pairs.extend([(u^(A[j0]&care),v^(1<<j0))for u,v in pairs])
    for u,v in pairs:
        if not u or u==care:continue
        aff=fit(care^u)[0]
        if aff is None:continue
        rem=go(u,k-1)
        if rem:return (v,)+rem[0],(aff,)+rem[1]
if __name__=='__main__':
    assert go(C,4)is None
    AA,LL=go(C,5)
    print('A:',AA,'L:',LL)
    assert AA==(21,18,1050,419,65)and LL==(1025,6,17,2729,514,2048)
    print('PASS first five-hyperplane witness')

