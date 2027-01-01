from rank import *
import json,sys
def search(N):
    V=z['Q']
    with np.load('dual.npz') as dw:
        Z=dw['Z'];dual=float(dw['lower'])
    P=F-Z
    U=V.transpose(1,0,2).reshape(len(F),-1)
    A=U.T@P@U
    G=U.T@U
    order=list(range(9))
    rng=np.random.default_rng(710)
    rows=[]
    cs=np.arange(20,46)
    for test in range(N):
        if test:rng.shuffle(order)
        t=np.concatenate([np.arange(j*127,j*127+127) for j in order])
        k=t[::-1]
        L=np.linalg.cholesky(G[t[:,None],t])
        R=np.linalg.cholesky(G[k[:,None],k])
        C=np.linalg.solve(R,np.linalg.solve(L,A[t[:,None],k]).T).T[:,::-1]
        bl=C.reshape(9,127,9,127).transpose(0,2,1,3)
        lower=sum(power(bl[i,:i]) for i in range(9))
        spectra=np.linalg.svd(np.stack([bl[i,i]for i in range(9)]),compute_uv=False)
        lb=np.array([max(0,dual+lower+(spectra[:,c:]**2).sum())**.5 for c in cs])
        rows.append([order.copy(),lower,lb])
        if test%10==0:print(test,lb[-2],max(r[-1][-2] for r in rows),flush=True)
    ans={}
    for i,c in enumerate(cs):
        rec=max(rows,key=lambda r:r[-1][i])
        ans[str(c)]=dict(order=rec[0],lower_triangle_sq=rec[1],error_lower=rec[2][i])
    print(json.dumps(ans))
    with open('orders.json','w') as f:json.dump(ans,f,indent=2)
if __name__=='__main__':search(int(sys.argv[1]))
