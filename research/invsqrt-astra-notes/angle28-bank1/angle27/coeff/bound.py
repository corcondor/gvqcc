"""Constrained chemistry refinement at fixed angles.
The right inverse used for nonlinear corrections has support away from the
weight sign boundaries. This makes box constraints on the other coordinates
exact, including immediately after projection.
"""
from model_fast import *
import sys,time
from scipy.optimize import minimize,Bounds
parser=argparse.ArgumentParser()
parser.add_argument('src',type=Path)
parser.add_argument('--start',type=Path)
parser.add_argument('--save',type=Path,default=Path("bound.npy"))
parser.add_argument('--steps',type=int,default=350)
a=parser.parse_args()
assert hashlib.sha256(a.src.read_bytes()).hexdigest()=='b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0'
params=dict(np.load(a.src,allow_pickle=False))
m=Model(params);x=m.origin.copy()
eff,g,v,J,A=m.phase_metrics(x)
t=time.time()
mask=np.r_[abs(x[:m.nw])>1e-8,np.ones(x.size-m.nw,dtype=bool)]
target=v.copy()
target[:3]=(.01999999998,.01999999998,3.91489800005)
support=np.r_[abs(x[:m.nw])>1e-4,np.ones(x.size-m.nw,dtype=bool)]
K=J[:,support]
P=np.zeros((mask.sum(),len(v)))
P[support[mask]]=K.T @ np.linalg.inv(K@K.T)
m0=x[mask].copy()
sc=1e-5
base=np.zeros_like(m0)
if a.start:base=(np.load(a.start,allow_pickle=False)[mask]-m0)/sc
# bound small weights within original orthant and larger ones within a half-radius
lb=np.full_like(m0,-np.inf);ub=np.full_like(m0,np.inf)
pos=(m0>0)&~support[mask];neg=(m0<0)&~support[mask]
lb[pos]=(-m0[pos]+1e-16)/sc; ub[neg]=(-m0[neg]-1e-16)/sc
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
  np.save(a.save,X)
 best[1]+=1
 if (best[1]<10 or best[1]%10==1):print(best[1],ii+1,np.linalg.norm(y),np.linalg.norm(red),round((f-eff)*405*12706,8),round((best[0]-eff)*405*12706,8),round(time.time()-t,2),flush=True)
 return (f-eff)*1e8,red*sc*1e8
result=minimize(fun,base,jac=True,method='L-BFGS-B',bounds=Bounds(lb,ub),options={'ftol':1e-14,'gtol':1e-8,'maxiter':a.steps,'maxcor':30,'maxls':15})
print(result.message)
