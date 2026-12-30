"""Ceiling for simultaneous dual bounds over all 9! group orders."""
import json
from relax import F,np,z,f,time,sys
from scipy.linalg.lapack import dpotrf,dpotri
def choose(B):
    G=z['H']
    P={}
    t=time.perf_counter()
    for m in range(1,512):
        I=[i for i in range(9) if m>>i & 1]
        ix=np.concatenate([np.arange(i*127,i*127+127) for i in I])
        L,info=dpotrf(G[ix[:,None],ix],clean=False)
        assert info==0
        H,info=dpotri(L,overwrite_c=True)
        assert info==0
        for j,i in enumerate(I):
            A=np.triu(H[j*127:(j+1)*127,j*127:(j+1)*127])
            A=A+np.triu(A,1).T
            P[m^(1<<i),i]=np.linalg.inv(np.linalg.cholesky(A))
        if m%64==0:print(m,time.perf_counter()-t,flush=True)
    C={};O={0:(np.zeros(6),[[] for _ in range(6)])}
    for m in range(1,512):
        I=[i for i in range(9) if m>>i&1]
        costs=[]
        for i in I:
            l=m^(1<<i);r=m^511
            key=(i,min(l,r))
            if key not in C:
                s=np.linalg.svd(P[l,i]@B[i]@P[r,i].T,compute_uv=False)
                C[key]=np.array([np.sum(np.maximum(s, np.min(np.cumsum(s[::-1])[::-1][:k]/(k-np.arange(k))))[:k]**2)-s@s for k in range(40,46)])
            costs.append(C[key]+O[l][0])
        costs=np.array(costs)
        O[m]=(costs.max(0),[O[m^(1<<I[a])][1][j]+[I[a]] for j,a in enumerate(costs.argmax(0))])
    print('opt',O[511],time.perf_counter()-t,flush=True)
    print('value',np.sqrt(f(B)**2+O[511][0]),flush=True)
    return O[511]


if __name__=='__main__':
    raw=np.load(sys.argv[1])['B']
    B=(raw+raw.transpose(0,2,1))*.5+1e-14*np.eye(127)
    minimum=float(np.linalg.eigvalsh(B).min())
    assert minimum>0.
    U=z['Q'].transpose(1,0,2).reshape(len(F),-1)
    Y=U@(B@U.T.reshape(9,127,-1)).reshape(1143,-1)
    base=float(np.sum((F-Y)**2))
    assert abs(base-f(B)**2)<1e-10
    score,orders=choose(B)
    with open('ceiling44.json','w') as fh:
        json.dump(dict(c=44,order=orders[4],residual_sq=base,penalty=score[4],
                       min_eigenvalue=minimum,ceiling=float(np.sqrt(base+score[4]))),fh,indent=2)
