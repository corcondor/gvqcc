import math, json
import numpy as np
from scipy.special import roots_genlaguerre
MAX=3133452
nodes, weights=roots_genlaguerre(24,-.5)
weights/=math.sqrt(math.pi)
def coefs(L,w):
    m=math.log2(w)
    assert m==int(m)
    allm=np.zeros(w)
    for t,v in zip(nodes, weights):
        row=np.array([v])
        for i in range(int(m)):
            row=np.concatenate((row,row*np.expm1(-t*(1<<i)/L)))
        allm+=row
    return allm/math.sqrt(L)
def keep(L,w,cutoff=.42):
    c=coefs(L,w)
    mag=np.abs(c)
    order=np.argsort(mag)
    prune=np.searchsorted(np.cumsum(mag[order]),cutoff*2**-24/(math.sqrt(L+w-1)))
    c[order[:prune]]=0
    return c
def tune():
    out={}
    for p in range(1,10):
        count=0; ntiles=0; max_deg=0; dsum=0
        for j in range(22):
            width=1<<max(0,j-p)
            for L in range(1<<j,min(1<<(j+1),MAX+1),width):
                masks=np.flatnonzero(keep(L,width))
                ntiles+=1
                count+=len(masks)
                dsum+=sum(int(m).bit_count() for m in masks)
                max_deg=max(max_deg,max((int(m).bit_count() for m in masks),default=0))
        out[p]=[ntiles,count,dsum,max_deg]
        print(p,out[p],flush=True)
if __name__=='__main__': tune()
