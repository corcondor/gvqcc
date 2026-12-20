from model27 import *
import sys
src = Path(sys.argv[1])
params=dict(np.load(src))
m=Model(params)
x=m.origin.copy()
eff,g,v,J,A=m.phase_metrics(x)
def sparse_descent(x,g,J):
 w,a=m.unpack(x);n=np.sum(abs(w),axis=1)+abs(a+w.sum(axis=1));s=0.5*v[2]/eff*n
 active=np.r_[abs(x[:m.nw])>1e-11,np.ones(x.size-m.nw,bool)]
 g1=g.copy()
 for j in m.pinned:
  pres=np.sign((a+w.sum(axis=1)).ravel()[j])
  g1-=pres*s.ravel()[j]*m.ident_jac[list(m.pinned).index(j)]
 z=J[:,active]
 c=np.linalg.lstsq(z.T,g1[active],rcond=1e-14)[0]
 d=g1-c@J
 h=np.broadcast_to(s[:,None,:],w.shape).ravel()
 d0=d.copy()
 d0[:m.nw]=np.sign(d[:m.nw])*np.maximum(0,abs(d[:m.nw])-h)
 d0[active]=d[active]
 print('KKT',c,'norm',np.linalg.norm(d),'free subgrad',np.linalg.norm(d[active]),'slack at zeros',np.linalg.norm(d0[~active]),(abs(d0[~active])>0).sum(),np.max(abs(d0[~active])),np.unravel_index(np.argmax(abs(d0[:m.nw])),m.shape),'pinned grad',c[4:]/s.ravel()[m.pinned], 'max free grad',np.max(abs(d[active])),flush=True)
 return active,c,d0
active,c,d=sparse_descent(x,g,J)
w,a=m.unpack(x)
print('min singular values across 9 groups',np.linalg.svd(w,compute_uv=False)[:,-1].tolist())
