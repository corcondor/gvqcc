"""Optimise the added ensemble while fixing w @ a and the norm of the identity offsets."""
from grow import *

def iterate(s,eps,loops):
 U=s.initial(eps)
 scale=np.sqrt((U*(s.G@U)).sum(1)+1e-7)
 M=t(s.free)@s.G@s.free
 e,V=np.linalg.eigh(M+.0003*np.eye(45))
 W=(V/np.sqrt(e)[:,None,:])@t(V)
 W-=((W@s.A[:,:,None])*s.A[:,None,:])
 def decode(x):
  r=np.exp(x[-9:]*.12)
  r*=np.sqrt((s.aa.sum()-2*eps)/(s.aa@(r*r)))
  z=s.S@x[:-9].reshape(9,127,46)
  fixed=s.Z/r[:,None,None]*s.A[:,None,:]
  w=s.free+fixed+z[:,:,:45]@W
  v=U+z[:,:,45:]/scale[:,None,:]
  a=r[:,None]*s.a
  return np.concatenate((w,v),axis=2),np.c_[a,np.zeros(9)],fixed,r
 x=np.zeros(9*127*46+9)
 def stats(y,a):
  return ((abs(y).sum(1)+abs(y.sum(1)+a))**2).sum()/4-s.base
 for steps,pen,delta in loops:
  def loss(x):
   y,a,fixed,r=decode(x)
   f,J=s.eval(y@t(y))
   g=J@y
   off=a+y.sum(1)
   so=np.hypot(off,delta)
   sy=np.hypot(y,delta)
   L=so+sy.sum(1)
   co=pen*.5*L
   ga=co*(off/so)
   g+=ga[:,None,:]+co[:,None,:]*(y/sy)
   o=(ga*a).sum(1)-(g[:,:,:45]*fixed).sum((1,2))
   rr=s.aa*r*r
   out=.12*(o-o.sum()*rr/rr.sum())
   g=t(s.S)@g
   g[:,:,:45]=g[:,:,:45]@t(W)
   g[:,:,45:]/=scale[:,None,:]
   return (f-.0004+pen*((L*L).sum()-4*s.base))*.25,np.r_[g.ravel(),out]
  sol=minimize(loss,x,method='L-BFGS-B',jac=True,options={'gtol':1e-14,'ftol':1e-18,'maxiter':steps,'maxcor':20})
  x=sol.x
  y,a,F,r=decode(x)
  assert np.max(abs(y@a[:,:,None]-s.d))<5e-12
  f=s.eval(y@t(y))[0]
  print(steps,pen,delta,'e2',np.sqrt(f),'L increment',stats(y,a),'d',np.linalg.norm(y[:,:,:45]-s.w),'r',r.min(),r.max(),flush=True)
  yield y,a
