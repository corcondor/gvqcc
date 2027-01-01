"""Restart rank-44 projection from four different PSD fits."""
import time, json
from rank import *
start=time.perf_counter()
def load(c):
    return np.load(('refined' if c==44 else 'best')+str(c)+'.npz')['B']
def plus(c):
    X=load(c);d=grad(X);A=gram(proj(X-d,44))
    return A
def optimize(X,n,prefix,depth=12):
    best=1
    hist=[]
    for k in range(n):
        G=grad(X)
        B=gram(proj(X-G,44))
        d=B-X
        # Steepest step (d) and acceleration.
        err=f(B)
        if err<best:
            best=err

        if k%50==0 or k+1==n:
            print(prefix,k,err,best,np.linalg.norm(d),int(time.perf_counter()-start),flush=True)
        if np.linalg.norm(d)<3e-10:break
        hist.append((B,d))
        if len(hist)>depth:hist.pop(0)
        X=X+.47*d
        if k<3:continue
        D=np.stack([r.ravel() for _,r in hist])
        K=D@D.T
        w=np.linalg.solve(K+np.eye(len(K))*np.trace(K)*1.e-12,np.ones(len(K)))
        w/=w.sum()
        trial=sum(xi*b for xi,(b,_) in zip(w,hist))
        if abs(w).max()<100 and np.linalg.norm(trial-X)<.08:X=trial
    return dict(steps=k+1,best=best,last=err)
if __name__=='__main__':
    record={}
    for c in (43,127,42,45):
        record[str(c)]=optimize(plus(c),350,'m%d'%c)
    with open('restarts.json','w') as f:json.dump(record,f,indent=2)
