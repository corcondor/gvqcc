from model27 import *
import time,sys
from scipy.optimize import minimize
src = Path(sys.argv[2])
params=dict(np.load(src))
m=Model(params);x=m.origin.copy()
eff,g,v,J,A=m.phase_metrics(x)
t=time.time()
mask=np.r_[abs(x[:m.nw])>3e-6,np.ones(x.size-m.nw,dtype=bool)]
# baseline accuracy targets
target=v.copy()
target[:3]=(.01999999998,.01999999998,3.91489800005)
P=J[:,mask].T @ np.linalg.inv(J[:,mask]@J[:,mask].T)
m0=x[mask].copy()
sc=1e-7
best=[eff,0]
def fun(y):
 X=x.copy()
 X[mask]+=sc*y
 for ii in range(7):
  f,g,w,D,ass=m.phase_metrics(X)
  residual=target-w
  if np.max(abs(residual))<9e-13:break
  if ii==6 or np.max(abs(residual))>1e-4:return 1e6+y@y,2*y
  X[mask]+=P @ np.linalg.solve(D[:,mask]@P,residual)
 if not np.array_equal(ass,m.match):raise RuntimeError('assignment')
 G=g[mask]
 red=G-np.linalg.solve((D[:,mask]@P).T,G@P)@D[:,mask]
 if f<best[0]:
  best[0]=f
  np.save('best.npy',X)
 best[1]+=1
 if (best[1]<10 or best[1]%10==1):print(best[1],ii+1,np.linalg.norm(y),np.linalg.norm(red),round((f-eff)*405*12706,8),round((best[0]-eff)*405*12706,8),round(time.time()-t,2),flush=True)
 return (f-eff)*1e12,red*sc*1e12
result=minimize(fun,np.zeros_like(m0),jac=True,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-8,'maxiter':int(sys.argv[1]) if len(sys.argv)>1 else 200,'maxcor':20,'maxls':10})
print(result.message)
