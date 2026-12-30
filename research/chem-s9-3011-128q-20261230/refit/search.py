"""Trace the accuracy/normalization trade-off and interpolate on the feasible side."""
from flexible import *
def search(m,eps,save,loops):
 last=None
 best=1e99
 for num,(y,a) in enumerate(iterate(m,eps,loops)):
  def evaluate(w):
   f,g=m.eval(w@t(w))
   return f
  f=evaluate(y)
  if f<.01999999995**2:
   last=(y,a)
  elif last is not None:
   # All points use the same one-body products but the nine offset lengths vary.
   # Interpolate the complementary coordinates; normalize the offset and restore the means.
   w0,a0=last
   def interp(alpha):
    v=a0*(1-alpha)+a*alpha
    v*=np.linalg.norm(a0)/np.linalg.norm(v)
    s=w0*(1-alpha)+y*alpha
    s+=(m.d-s@v[:,:,None])*(v/(v*v).sum(1)[:,None])[:,None,:]
    return s,v
   lo,hi=0.,1.
   for _ in range(31):
    x=.5*(lo+hi)
    if evaluate(interp(x)[0])<.01999999995**2:lo=x
    else:hi=x
   y,a=interp(lo)
   f=evaluate(y)
  else:continue
  inc=((abs(y).sum(1)+abs(y.sum(1)+a))**2).sum()/4-m.base
  print('trial',num,'eps',eps,'L increment',inc,'error',np.sqrt(f),flush=True)
  if inc<best:
   assert np.max(abs(y@a[:,:,None]-m.d))<5e-12
   assert abs(.5*(m.aa.sum()-(a*a).sum())-eps)<1e-10
   best=inc
   np.savez(save,W=y,H2_I=a+y.sum(1))
 return best
if __name__=='__main__':
 s=Augment(sys.argv[1])
 for eps in map(float,sys.argv[2:]):
  print('best',eps,search(s,eps,'gain'+str(eps),[(110,2e-8,8e-6),(95,7e-8,1e-6),(100,1.5e-7,2e-7),(140,3.5e-7,1e-7),(120,6e-7,1e-7)]),flush=True)
