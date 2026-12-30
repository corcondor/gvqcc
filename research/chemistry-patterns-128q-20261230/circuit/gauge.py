import numpy as np
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors as dec
def retag(w,h,edges):
    w=w.astype(int)
    tags=np.zeros((len(w),76),dtype=int)
    v=np.zeros_like(w)
    for k in range(74,-1,-1):
        i,j=edges[k]
        # Retain sign conditions on outgoing branches, choose the incoming sign.
        x=((-1)**(tags[:,i]^tags[:,j])*w[:,k]+64*tags[:,i])%128
        sign=h[:,k]^((x>>5 &1)^(x>>6))
        v[:,k]=x^(sign<<6)
        tags[:,i]=sign
    return v
def h(w):
 return ((w.astype(int)>>5)&1)^(w.astype(int)>>6)
