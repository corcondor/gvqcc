"""All pair swaps by exact orthogonal projection, holding the old 44-column factors."""
import json
import numpy as np
from pathlib import Path
import time
n,g,m=127,9,44
N=n*g
ids=np.arange(N)
def setup():
    z=np.load("matrix.npz")
    R=z['R'];Q=z['Q'];F=z['F']
    A=np.load("refined44.npz")['A']
    D=(Q@R).transpose(1,0,2).reshape(len(F),N)
    W,R0=np.linalg.qr(D)
    Q0=W.T@Q
    B=W.T@F@W
    X=Q0@A
    Xc=X.transpose(1,0,2).reshape(N,-1)
    H=B-Xc@Xc.T
    base=np.linalg.norm(F-W@(B-H)@W.T)
    T=np.linalg.inv(R).transpose(0,2,1)
    T/=np.linalg.norm(T,axis=1,keepdims=True)
    Z=T.transpose(0,2,1)@A
    q=Q0@T
    x=X@Z.transpose(0,2,1)
    l=(Z**2).sum(axis=2)
    return Q0,A,R0,H,q,x,l,base
def pair(a,b,D,H,q,x,l,Q):
    qa,xa,la=q[a],x[a],l[a]
    qb,xb,lb=q[b],x[b],l[b]
    def geo(a,b):
        Db=D[:,b*n:(b+1)*n]
        r=Db-Q[a]@(Q[a].T@Db)
        d=q[a].T@Db
        inv=1/((r*r).sum(0)+d*d)
        e=(r*r).sum(0)*inv
        h=-d*inv
        he=H@q[a]
        hr=H@r
        fhx=e*(he*x[a]).sum(0)[:,None]+h*(x[a].T@hr)
        fhf=e**2*(he*q[a]).sum(0)[:,None]+2*e*h*(q[a].T@hr)+h**2*(hr*r).sum(0)
        delta=2*e*(x[a]**2).sum(0)[:,None]-(e*l[a][:,None])**2+4*fhx-2*l[a][:,None]*fhf
        return r,e,h,delta
    ra,ea,ha,da=geo(a,b)
    rb,eb,hb,db=geo(b,a)
    eb,hb=eb.T,hb.T
    ff=ea*eb*(qa.T@qb)+ha*hb*(rb.T@ra)+ea*hb*(qa*rb).sum(0)[:,None]+ha*eb*(ra*qb).sum(0)
    xx=xa.T@xb
    fx=ea*(qa.T@xb)+ha*(ra*xb).sum(0)
    xf=eb*(xa.T@qb)+hb*(xa*rb).sum(0)[:,None]
    cross=2*(ff*xx+fx*xf)-2*lb*ff*xf-2*la[:,None]*ff*fx+la[:,None]*lb*ff*ff
    return da,db,da+db.T+2*cross

def scan():
    Q,A,D,H,q,x,l,base=setup()
    table=np.full((N,N),np.inf)
    one=table.copy()
    for a in range(g):
      for b in range(a+1,g):
        i,j=slice(a*n,(a+1)*n),slice(b*n,(b+1)*n)
        one[i,j],one[j,i],table[i,j]=pair(a,b,D,H,q,x,l,Q)
    order=np.argsort(table.ravel())
    p=np.stack(np.unravel_index(order,table.shape),axis=1)[:g*(g-1)//2*n*n]
    np.savez('scan.npz',base=base,table=table,one=one,p=p)
    print('base',base,'swaps',len(p),'improving',np.sum(table<0),'cheapest',p[:4],np.sqrt(base**2+table[p[:4,0],p[:4,1]]),flush=True)
    print('directional',np.sum(one<0),np.min(one),np.sqrt(base**2+np.min(one)),flush=True)
if __name__=='__main__':scan()
