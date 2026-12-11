"""LP upper envelope for a selector allowed to flip only on a fixed region.
Numbers in 10^-12 turns. This is a numeric screen, distinct from proofs/."""
from grow import *
import warnings
warnings.filterwarnings('ignore')
w=words32()
prior=A[:,27].copy()
def feature(v):
    return (np.bitwise_count(w & v) & 1)==0
def exact(h):
    E=r.copy()
    for j,c in enumerate(h): E+=A[:,k[j] if j<31 else 27].astype(np.float64)*c
    return E
def envelope(allowed):
    # x0 = error with tag off. With tag on, x1=x0+h[-1] <= x0.
    # For both allowed, x1<=t-m and x0>=-t+m are necessary.
    # Otherwise force original state in both inequalities.
    hi=np.maximum(prior,allowed).astype(np.uint8)
    lo=np.minimum(prior,~allowed).astype(np.uint8)
    I=np.union1d(np.arange(0,len(t),3400),np.argsort(gapfull(start))[:400])
    for _ in range(42):
        mat=F[I].astype(float)
        o=np.r_[np.zeros(32),-1.]
        G=np.vstack((np.c_[mat,hi[I],np.ones(len(I))],np.c_[-mat,-lo[I].astype(float),np.ones(len(I))]))
        b=np.r_[t[I]-r[I],t[I]+r[I]]
        sol=linprog(o,G,b,bounds=[(-1e4,1e4)]*31+[(-40,-26),(-500,500)],method='highs',options={'threads':1})
        assert sol.success
        h=sol.x[:-1];m=sol.x[-1]
        e=r+F@h[:-1].astype('f')
        slack=t-np.maximum(e+h[-1]*hi,-e-h[-1]*lo)
        if np.min(slack)>m-.001:
            E=exact(h)
            s=t-abs(E);sf=t-abs(E+h[-1]*(1.-2.*prior))
            actual=np.where(allowed,np.maximum(s,sf),s)
            return dict(count=int(allowed.sum()),lp=m,checked=float(actual.min()),mandatory_at_zero=int(np.sum(s<0)),mandatory_at_breakeven=int(np.sum(s<1.02306)))
        add=np.argpartition(slack,200)[:200]
        I=np.union1d(I,add[slack[add]<m-.0005])
    raise RuntimeError('not converged')
if __name__=='__main__':
    y=feature(1<<25 | 1<<31)
    d=feature(1<<24 | 1<<25)
    z=feature(1<<29 | 1<<25)
    X=np.arange(1,len(t)+1)
    out={}
    for name,v in [('none',X<0),('all',X>0),('q25=q31',y),('q24=q25=q31',d&y),('q25=q31!=q29',y&~z),('q25=q31=q29',y&z),('x>=1048576',X>=1048576),('x>=2097152',X>=2097152),('1048576<=x<2097152',(X>=1048576)&(X<2097152)),('q25=q31 and x>=1048576',y&(X>=1048576))]:
        out[name]=envelope(v)
        print(name,out[name],flush=True)
        Path('runs/regions.json').write_text(json.dumps(out,indent=2))
