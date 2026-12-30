import numpy as np,sys
from scipy.linalg import eigh
z=np.load('matrix.npz')
H=z['H'];A=z['A'];R=z['R'];F=z['F']
H=H.reshape(9,127,9,127).transpose(0,2,1,3).copy()
T=z['T'].reshape(9,127,9,127)
T=np.stack([T[k,:,k] for k in range(9)])
Ht=H.transpose(0,1,3,2).copy()
def proj(X,c):
    l,V=np.linalg.eigh(X)
    return V[:,:, -c:]*np.sqrt(np.maximum(l[:,-c:],0))[:,None,:]
def grad(X):
    return ((H@X[None])@Ht).sum(1)-T
def power(X):return np.einsum('ijk,ijk',X,X)
def f(X):return np.sqrt((X*(grad(X)-T)).sum()+target)
target=np.sum(F*F)
def gram(A):return A@A.transpose(0,2,1)
def run(c,n,seed=A,depth=8):
    X=gram(proj(gram(seed),c))
    print('first',c,f(X),flush=True)
    best=1
    hist=[]
    for step in range(n):
        G=grad(X)
        Y=proj(X-G,c)
        B=gram(Y)
        d=B-X
        err=f(B)
        if err<best:
            best=err
            np.savez('best%d'%c,B=B,A=Y,step=step)
        if step%25==0:print(c,step,err,best, np.linalg.norm(d),flush=True)
        if np.linalg.norm(d)<3e-11:break
        hist.append((B,d))
        if len(hist)>depth:hist.pop(0)
        X=X+.4*d
        if step<3:continue
        D=np.stack([r.ravel() for _,r in hist])
        K=D@D.T
        w=np.linalg.solve(K+np.eye(len(K))*np.trace(K)*1.e-11,np.ones(len(K)))
        w/=w.sum()
        trial=sum(xi*b for xi,(b,_) in zip(w,hist))
        if abs(w).max()<80 and np.linalg.norm(trial-X)<.08:X=trial
    print('done',c,best,flush=True)
if __name__=='__main__':
    for c in map(int,sys.argv[1:]):run(c,260)
