"""Two incident stars repair the dual bound for every swap."""
from scan import *
def col(x,y):return np.sum(x*y,axis=0)
def star(d,q,B,Z,P):
    # gamma is the part of d orthogonal to destination span P.
    s=col(d,q)
    gamma=d-P@(P.T@d)
    den=col(gamma,gamma)-.5*s*s
    assert min(den)>1e-8
    r=(B-Z)@q
    v=r-.5*q*col(q,r)
    v-=P@(P.T@(v+(Z@d)/s))
    t=(-.5*col(d,Z@d)/s-col(d,v))/den
    v+=(gamma-.5*q*s)*t
    return v

def paircredit(qi,qj,vi,vj,B,Z):
    def credit(q,v):
        return 4*col(v,(B-Z)@q)-2*(col(v,v)+col(q,v)**2)
    return credit(qi,vi)[:,None]+credit(qj,vj)[None,:]-4*((qi.T@qj)*(vi.T@vj)+(qi.T@vj)*(vi.T@qj))
def certificate():
    z=np.load("matrix.npz")
    F=z['F']
    Q=z['Q']
    z0=np.load("cache.npz")
    W=z0['W']
    q=z0['U']
    D=z0['R']
    B=z0['B']
    P=np.stack([W.T@x for x in Q])
    Z=W.T@np.load('dual.npz')['Z']@W
    Z=(Z+Z.T)*.5
    Z-=np.eye(N)*(max(np.linalg.eigvalsh(p.T@Z@p)[-1] for p in P)+1e-11)
    base=np.sum((F-W@B@W.T)**2)
    fz=np.sum(B*Z)
    zz=np.sum(Z*Z)
    print('base',base,'fz',fz,'zz',zz,flush=True)
    out=np.zeros((N,N))
    for a in range(g):
      i=slice(a*n,(a+1)*n)
      for b in range(a+1,g):
        j=slice(b*n,(b+1)*n)
        def credit(t):
            A=Z*t
            return (base+2*t*fz-t*t*zz+paircredit(q[:,i],q[:,j],star(D[:,i],q[:,i],B,A,P[b]),star(D[:,j],q[:,j],B,A,P[a]),B,A))
        l,v,u=credit(0.),credit(1.),credit(.5)
        r=2*(l+v-2*u)
        s=v-l-r
        assert np.max(r)<0
        opt=np.clip(-s/(2*r),0.,1.)
        out[i,j]=l+opt*(s+opt*r)
      t=out[out>1e-30]
      print(a,len(t),np.quantile(np.sqrt(t),[0,.01,.1,.5,.9,1]),(t>.02**2).sum(),flush=True)
    np.save("cert.npy",out)
if __name__=='__main__':certificate()
