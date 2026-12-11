"""Reduce the number of mandatory exceptions by pivoting between active sets."""
from forced import *
import warnings
warnings.filterwarnings('ignore')
u0=gapfull(start)
pool=np.argsort(u0)[:10000]
def run(job):
    m,seed=job
    rng=np.random.default_rng(seed)
    I=np.union1d(pool[:700],np.arange(0,len(t),11000))
    h=start.copy()
    x=B[I].astype(float);b=x[:,-1];n=len(x)
    G=sp.hstack((sp.vstack([sp.csc_matrix(x),sp.csc_matrix(-x)]),-sp.vstack([sp.diags(1.-b),sp.diags(b)]))).tocsc()
    rhs=np.r_[t[I]-m-r[I],t[I]-m+r[I]]
    def score(h):return np.maximum(m-(t[I]-abs(r[I]+x@h)),0.)
    z=score(h)
    best=None
    for it in range(45):
        if it<7 or best is None:
            weights=1/(z+.015)
            if it==0 and m>.02: weights=np.ones(n)
        else:
            z=best[2]
            weights=np.where(z>1.e-5,0.00001,1.)
            s=rng.choice(np.flatnonzero(z>1.e-5),rng.integers(1,7),replace=False,p=(1/(z[z>1.e-5]+.25)) / np.sum(1/(z[z>1.e-5]+.25)))
            weights[s]=1.0
        weights*=np.exp(rng.normal(0,rng.uniform(.1,1.2),len(z)))
        sol=linprog(np.r_[np.zeros(32),weights],G,rhs,bounds=[(y-0.28,y+0.28) for y in start[:-1]]+[(-32.53,-31.99)]+[(0,10)]*n,method='highs',options={'threads':1})
        if not sol.success:break
        h=sol.x[:32]; z=score(h)
        num=np.sum(z>1.e-5)
        if not best or num<=best[0]:
            if best and num==best[0] and rng.random()<.6:continue
            gap=gapfull(h)
            if (gap<m-.0015).sum()>num: continue
            if best is None or num<best[0]:
                print(m,seed,it,num,flush=True)
                with open(f'runs/polish_{m}_{seed}.json','w') as f:
                    json.dump(dict(m=m,seed=seed,n=int(num),h=h.tolist()),f)
            best=num,h,z
        if best is None: continue
if __name__=='__main__':
    with Pool(3) as p:p.map(run,[(m,i+1) for i in range(1) for m in [.006,.019,.045,.07,.115,.165,.22,.28,.35,.42]],chunksize=1)
