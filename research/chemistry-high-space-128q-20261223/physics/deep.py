"""Projected Newton step with active one-body assignment inequalities."""
# Modified from ritz.py. Use all coefficients for mode selection and
# tighten the physical residual targets before the next tangent solve.
from finish import *
v0[1]=.5*.01999999995**2
v0[2]=3.91489800008
v0[4]=.25*.01999999997**2
import hmodel
"""Optimization with a differential of the overlap-assignment margin."""
from gaps import *
from scipy.linalg import lu_factor,lu_solve
def mat(c):return u2.T@(u2*c.reshape(-1,1))
def cof(x):return np.einsum("ij,ij->i",u2,u2@x).reshape(9,127)
hmodel.mat=mat;hmodel.cof=cof
def hessian(s,m,p,reg):
    w,q,l,V,Q,diag,S,H=s
    a,b,d=m[:3];S=S.copy();S[61]=np.sign(l[61])
    Z=(1+b)*S-b+a*diag
    R=Q.T*l@Q-V*l@V.T;Z[60]+=m[3];Z[61]+=m[4]
    O=Q@V;A=np.zeros_like(O);B=np.zeros_like(O)
    for pm,t in zip(p,m[3+len(pins):]):
        i=np.arange(76);z=np.zeros_like(O)
        z[i,i]=np.sign(O[i,i]);z[i,pm]-=np.sign(O[i,pm])
        A+=t*(O.T@z)
        B+=t*dier(V,Q,l,pm)
    g=-cof(V@(np.diag(Z)+B)@V.T-a*R)
    inverse=1./(l[None,:]-l[:,None]+np.eye(76))
    np.fill_diagonal(inverse,0)
    W=w.astype(np.float32)
    P=Kf@W
    T=bt(W)[None,:,:,:]@P.transpose(1,0,2,3)
    def apply(t):
        dw,dq=wq(t)
        dx=-mat(dw@q[...,None]+w@dq[...,None])
        Y=V.T@dx@V
        dl=Y.diagonal();Omega=Y*inverse
        dA=-Omega@A
        dB=(.5*(dA-dA.T)-B*(dl[None,:]-dl[:,None]))*inverse
        D=Omega@(np.diag(Z)+B)-(np.diag(Z)+B)@Omega+dB
        dr=Q.T*dl@Q-dx
        D[np.diag_indices(76)]=D.diagonal()+a*np.sum((Q@dr)*Q,axis=1)
        dy=V@D@V.T-a*dr+reg*dx
        out=db(w,q,-cof(dy),b*dq[:,None,:])+.5*F*np.sum(t*F,axis=1,keepdims=True)
        rw=dw.astype(np.float32)
        y=(Kf@rw@T+P@(bt(rw)[None,:,:,:]@P.transpose(1,0,2,3))).sum(1).astype(np.float64)
        out+=db(dw,dq,g)
        out[:,:-1]+=d*(y+H@dw)
        return out
    return apply

from rectangles import competing
from transport import metric
from scipy.optimize import minimize
pins[:]=[(60,60),(61,61)]
target=float(sys.argv[11]); t60=float(sys.argv[12]); tmarg=float(sys.argv[13])
def constrained_correction(c,Q,p,t,R):
    for k in range(12):
        v,g,s,e,C=evaluate(c,Q,p,t)
        e[3]=s[2][60]+t60;e[4]=s[2][61]-target
        if np.max(abs(e)/np.array([3.e-16,2.e-12,8.e-17,2.e-14,2.e-14]+[9e-9]*len(p)))<1:
            actualQ=state(c)[2][4]
            if np.array_equal(actualQ,Q):return c,v
            print("disputed",np.where(np.any(actualQ!=Q,axis=1))[0],flush=True);return None,None
        C=C.reshape(len(e),-1)
        if np.max(abs(e))>.2:return None,None
        c-=(np.linalg.solve(C@R.T,e)@R).reshape(c.shape)
    print("residual",e,flush=True);return None,None
cache=[];sub=[]
probe=None
def direction(d,n,rho0,curv,rel,clip,maxstep):
    global probe
    F[:]=np.sign(d)
    v,_,s=actual(d)
    w,q,l,V,Q,diag,S,H=s
    comp=[(u,p) for u,p in competing(V,Q) if u<.0002]
    for i,j in ((18,19),):
        q1=np.arange(76);q1[[i,j]]=q1[[j,i]]
        if not any(np.array_equal(q1,pm)for val,pm in comp):
            comp.append((margin(V,Q,q1),q1))
    p=[a for u,a in comp]
    t=np.array([u for u,a in comp])
    v,g,s,E,C=evaluate(d,Q,p,t)
    E[3]=l[60]+t60;E[4]=l[61]-target
    mat=C.reshape(len(C),-1)
    live=(abs(d)>clip)
    mask=live.copy()
    b=mat[:,mask.ravel()]
    m=-np.linalg.solve(b@b.T,b@g[mask])
    print("observed",m,flush=True)
    m[0]=np.clip(m[0],4000.,12000.)
    m[1]=np.clip(m[1],2.,8.)
    m[2]=np.clip(m[2],180000.,670000.)
    yc=.5*abs(d).sum(1,keepdims=True)
    smooth=g+(m@mat).reshape(d.shape)-F*yc
    # Evaluate release signs in the tangent of the physical constraints.
    if probe is None:
        probe=smooth
    add=(~live)&(abs(probe)>yc+rel)
    if np.sum(add)>38:
        # A signed derivative is useful only after balancing with the
        # two-body curvature. Retain the 38 strongest release signals.
        bscale=(np.einsum("ij,ij->j",w.reshape(-1,45),w.reshape(-1,45))[None,None,:]+1.e-4)**.5
        strength=np.where(add,(abs(probe)-yc)/bscale,-1.)
        chosen=np.argpartition(strength.ravel() ,-38)[-38:]
        add[:]=False;add.ravel()[chosen]=True
    mask|=add
    F[add]=-np.sign(probe[add])
    rho=rho0+(3.e-15*yc)/np.maximum(abs(d),.000002)**2
    inv=metric(d,mask,rho,[m[0],m[1],0,m[2]],curv,s)
    def projection():
        def pc(x):return inv(x)
        A=inv.batch(C).reshape(len(E),-1)
        B=A@mat.T; W=1./np.sqrt(abs(B.diagonal()))
        L=W[:,None]*solve(W[:,None]*B*W,W[:,None]*A,assume_a='gen')
        def proj(x):
            r=pc(x)
            return r-((mat@r.ravel())@L).reshape(d.shape)
        return L,proj
    L,proj=projection()
    dual=-L@g.ravel()
    m[:3]=np.clip(.91*m[:3]+.09*dual[:3],[3500.,1.6,120000.],[11000.,5.6,395000.])
    print('initial' ,score(v),'m',m[:3],'dual',dual[:3],'zero',np.sum(~live),'released',add.sum(),'margin',t,'lag',dual[-len(t):],flush=True)
    h=hessian(s,m,p,curv)
    hv=lambda x:h(x)+rho*x
    grad=smooth+F*yc
    k=len(t)
    dt=np.maximum(tmarg-t,-maxstep)
    E[-k:]-=dt
    y=np.zeros_like(d)
    y[~live]=-d[~live]
    y-=((E+mat@y.ravel())@L).reshape(y.shape)
    r=grad+hv(y)
    z=-proj(r);rr=-np.sum(z*r)
    # Retain a Galerkin space for deflating already visited flat directions.
    U=None
    # Pass the affine tangent accumulated before a coordinate is deleted
    # to the next face. Keep the directions with the largest observed leverage.
    # Keep conjugate directions normalized by the Hessian, not the Euclidean norm.
    # On a fixed face these columns are an energy orthonormal basis.
    # The Euclidean Gram of such columns is the Ritz problem for the inverse Hessian.
    # The Gram here uses all 51840 coefficients in double precision.
    events=[];track=[]
    def update_modes():
        if len(track)<12:return
        T=np.array(track)
        D=T
        A=D@D.T
        vals,U0=np.linalg.eigh(A)
        keep=vals[-9:]>.00000005*vals[-1]
        new=U0[:,-9:][:,keep].T@T
        new=new/np.linalg.norm(new,axis=1)[:,None]
        print('Ritz',len(track),np.round(vals[-4:],7),flush=True)
        events.extend(list(new.reshape((-1,)+y.shape)))
        track.clear()
    refresh=False
    for j in range(n):
        if (j==6 or refresh) and cache:
            # Recycle earlier tangent directions in the current active face.
            history=(sub+cache) if not refresh else (sub[-3:]+cache[-3:]+events[-11:])
            refresh=False
            D=inv.bridge(np.stack(history),mask).reshape(len(history),-1)
            D-=(D@mat.T)@L
            hD=np.array([hv(a.reshape(y.shape)).ravel() for a in D])
            coeff=D@hD.T
            values,vectors=np.linalg.eigh((coeff+coeff.T)*.5)
            take=values>max(1.e-16,1.e-8*max(values))
            if np.any(take):
                Vp=(vectors[:,take]/np.sqrt(values[take])).T
                D=Vp@D;hD=Vp@hD
                coeff=D@hD.T
                alpha=np.linalg.solve(coeff,-D@r.ravel())
                update=(alpha@D).reshape(y.shape)
                print("transport",j,norm(update),.5*428600*r.ravel()@update.ravel(),flush=True)
                if norm(update)<.004:
                    U=(np.linalg.solve(coeff,D),hD)
                    y+=update;r+=(alpha@hD).reshape(y.shape)
                    z=-proj(r);rr=-np.sum(z*r)
        if U is not None:
            # H-orthogonal projection of z onto the complement of used directions.
            z-=((U[1]@z.ravel())@U[0]).reshape(z.shape)
        h1=hv(z);cur=np.sum(z*h1)
        if cur<0 and rr>0:
            step=.0018/norm(z);y+=step*z; r+=step*h1; print("negative",j,flush=True);break
        if min(cur,rr)<1.e-24:break
        if j>7 and (j%2==0 or j<14):track.append(z.ravel()/np.sqrt(cur))
        alpha=rr/cur;y+=alpha*z;r+=alpha*h1
        if j%90==89:print("krylov",j,norm(y),.5*428600*np.sum(y*(r+grad)),flush=True)
        cross=mask & ((d+y)*F<-1.e-15)
        if cross.any() and j in [0,4,n//2,n-4,n-1]:
            if 6 < j < n-7:
                update_modes();refresh=True;events.append(y.copy())
            U=None
            print("cross",j,np.sum(cross),norm((d+y)[cross]),flush=True);inv.drop(y,cross);mask[cross]=False
            L,proj=projection()
            y-=((mat@y.ravel()+E)@L).reshape(y.shape)
            r=grad+hv(y);z=-proj(r);rr=-np.sum(r*z)
            continue
        b=-proj(r);rr2=-np.sum(b*r);z=b+(rr2/rr)*z;rr=rr2
    update_modes()
    if events:sub[:]=events[-11:]
    # Directional score within the current affine constraint tangent.
    probe=r-((L@r.ravel())@mat).reshape(d.shape)-F*yc
    print('released tangent defects',np.count_nonzero((~live)&(abs(probe)>yc+rel)),np.max((abs(probe)-yc)[~live]),flush=True)
    pred=.5*428600*np.sum(y*(r+grad))
    print('predicted',pred,'norm',norm(y),'left',mask.sum(),flush=True)
    slope=np.sum(y*grad)
    curve=np.sum(y*(r-grad))
    a=1.
    if curve>0 and slope<0:
        a=min(2.5,max(1.,-slope/curve))
        inc=mask & ((d+a*y)*F<0)
        if inc.any():a=max(1.,min(a,float(np.min(-d[inc]/y[inc]))))
    return y,dt,t,Q,p,L,v,a
def step(d,*args):
    y,dt,t,Q,p,L,v,alpha=direction(d,*args)
    weights=[1.,.64,.4,.24,.12,.0625,.03125,.015625]
    if alpha>1.05:weights.insert(0,alpha)
    for a in np.array(weights)*min(1.,.010/norm(y)):
        c=d+a*y
        c[F*c<0]=0
        c,vc=constrained_correction(c,Q,p,t+a*dt,L)
        if c is not None:
            print('trial',a,score(vc),score(vc)-basecost,vc-v0,flush=True)
            if vc[0]<v[0]-1.e-11:
                cache.append(c-d)
                if len(cache)>5:cache.pop(0)
                return c
    return d

if __name__=='__main__':
    d=read(sys.argv[2]);t0=time.time()
    if len(sys.argv)>14:
        ds=[read(u)for u in sys.argv[14:]]+[d]
        cache.extend([b-a for a,b in zip(ds[:-1],ds[1:])])
    for j in range(int(sys.argv[4])):
        old=d
        d=step(d,int(sys.argv[5]),*map(float,sys.argv[6:11]))
        if d is old:break
        save(sys.argv[3]+str(j)+'.npz',d)
        print('elapsed',time.time()-t0,flush=True)
