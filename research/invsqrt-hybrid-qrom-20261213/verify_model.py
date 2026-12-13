"""Independent integer certificate, NOT a complete quantum circuit."""
import math
import json
from pathlib import Path
import numpy as np

p=Path(__file__).parent
rows=np.loadtxt(p/"coefficients.csv",delimiter=",",dtype=np.int64)
assert rows.shape==(96,10)
offsets=[33685696,4,-8038,97,-39,0]
widths=[25,5,14,12,6,1]
starts=np.cumsum([0]+widths[:-1]).tolist()
for a,row in enumerate(rows,32):
    packed=0
    for value,offset,width,start in zip(row[4:],offsets,widths,starts):
        v=int(value)-offset
        assert 0<=v<1<<width
        packed|=v<<start
    for mask,f in [(0x100000000000,24),(0x100000000000000,212)]:
        assert (packed&mask).bit_count()%2==((a&f).bit_count()+(f>>7))%2

W=32768
r=np.arange(W,dtype=np.int64)
u=2*r+1-W
def rnd(v,b): return (v+(1<<(b-1)))>>b
ys=[]
minv=0
maxv=0
minres=0
maxres=0
for h0,h1,h2,h3,A,D,c1,c2,c3,rho in rows:
    v=rnd(h3*u,15)+h2
    v=rnd(v*u,14)+h1
    y=rnd(v*u,15)+h0
    vp=rnd(c3*u,15)+c2
    vp=rnd(vp*u,14)+c1
    assert np.array_equal(vp,v+D*(1<<14))
    E=(vp*u+((1+rho)<<14))>>15
    assert np.array_equal(y,A-D*r+E)
    minv=min(minv,int(vp.min()))
    maxv=max(maxv,int(vp.max()))
    minres=min(minres,int(E.min()))
    maxres=max(maxres,int(E.max()))
    ys.append(y)
ys=np.concatenate(ys)
assert len(ys)==3145728
N=3133452
x=np.arange(1,N+1,dtype=np.int64)
s=(22-(np.floor(np.log2(x)).astype(np.int64)+1))//2
m=x<<(2*s)
y=ys[m-(1<<20)]
ticks=y.astype(np.uint64)<<(28+s).astype(np.uint64)
roots=[math.isqrt((1<<130)//int(v)) for v in x]
target=np.array([((v+1)>>1)&((1<<64)-1) for v in roots],np.uint64)
tol=np.array([v>>25 for v in roots],np.uint64)
err=np.abs((ticks-target).view(np.int64)).view(np.uint64)
assert np.all(err<=tol)
margin=int(np.min(tol-err))
ratio=float(np.max(err/tol))
assert margin==52909855
assert ratio<.95
print(json.dumps(dict(scope="integer approximation and exact gauge identity only, no physical oracle",normalized_points=len(ys),legal_points=N,violations=0,max_error_ratio=ratio,margin_ticks=margin,intermediate_range=[minv,maxv],residual_range=[minres,maxres]),indent=2))
