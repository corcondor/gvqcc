from fit import *
a=W/norm(W,axis=1,keepdims=True)
Dbar=w@a[:,:,None]
R=trans(np.linalg.cholesky(np.stack([blocks[i,i] for i in range(9)])))
Ri=np.linalg.inv(R)
K=trans(Ri)[:,None]@blocks@Ri[None]
KT=trans(K)
T=trans(Ri)@JJ@Ri
B=R@B0@trans(R)
d=R@Dbar
def grad(X):return ((K@(X-B)[None])@KT).sum(1)+T
def sq(X):
    X=X-B
    return e2sq+(X*(((K@X[None])@KT).sum(1)+2*T)).sum()
def prj(G):
    E,V=np.linalg.eigh(G)
    return V[:,:,-43:]*np.sqrt(np.maximum(E[:,-43:],0))[:,None,:]
def run(n):
    U=selfgram(d)
    X=U+selfgram(prj(B-U));hist=[]
    best=2
    for j in range(n):
        Y=prj(X-grad(X)-U)
        Z=U+selfgram(Y)
        e=sq(Z)
        if e<best:
            best=e;np.save('Z.npy',np.concatenate([Dbar,Ri@Y],axis=-1))
        if j%20==0:print(j,np.sqrt(e),np.sqrt(best),norm(Z-X),flush=True)
        hist.append((Z,Z-X))
        if len(hist)>9:hist.pop(0)
        X+=.4*(Z-X)
        if j<3:continue
        A=np.stack([g.ravel() for z,g in hist])
        H=A@A.T;u=np.linalg.solve(H+np.trace(H)*1.e-11*np.eye(len(H)),np.ones(len(H)))
        u/=u.sum()
        trial=sum(q*z for q,(z,_) in zip(u,hist))
        if abs(u).max()<80 and norm(trial-X)<.08:X=trial
    print('done',np.sqrt(best),flush=True)
if __name__=='__main__':run(320)
