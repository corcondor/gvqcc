"""Refit W and H2_I with both a and W a fixed after rotation."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from pack44 import inputs
parent,rotated,out=map(Path,sys.argv[1:])
D,F,_=inputs(parent)
G=(D.T@D).reshape(9,127,9,127).transpose(0,2,1,3).copy()
B=np.array([x.T@F@x for x in np.split(D,9,axis=1)])
s=dict(np.load(rotated))
T=np.concatenate([s['W'],s['H2_I'][:,None]],axis=1)
a=(T[:,-1]-T[:,:127].sum(1))[:,None,:]
b=np.array([-1.]*127+[1.])[None,:,None]
norm=a/np.linalg.norm(a,axis=2,keepdims=True)
def proj(v):
    v=v-b*((b.transpose(0,2,1)@v)/128)
    return v-(v@norm.transpose(0,2,1))*norm
def cost(t):
    return .25*np.sum(abs(t).sum(1)**2)
def grad(t):
    w=t[:,:127]
    q=G@w[None]
    r=q.reshape(81,127,44)
    z=(r@r.transpose(0,2,1)).reshape(9,9,127,127).sum(1)-B
    raw=(t[:,:127]@t[:,:127].transpose(0,2,1))
    return z,raw
z0,x0=grad(T)
def fun(v,mu,eps):
    t=T+proj(v.reshape(T.shape))
    z,x=grad(t)
    diff=((z+z0)*(x-x0)).sum()
    absval=np.sqrt(t*t+eps**2)
    u=absval.sum(1,keepdims=True)
    gl=.5*(t/absval)*u
    gl[:,:127]+=4*mu*(z@t[:,:127])
    return .25*np.sum(u*u)+mu*diff,proj(gl).ravel()
def show(v):
    t=T+proj(v.reshape(T.shape))
    z,x=grad(t)
    return [float(cost(t)),float(1e3*np.sqrt(.019999998**2+((z+z0)*(x-x0)).sum()))]
v=np.zeros_like(T).ravel()
def residual(t):
    Y=np.column_stack([d@w for d,w in zip(np.split(D,9,axis=1),t[:,:127])])
    return float(np.linalg.norm(Y@Y.T-F))
assert abs(residual(T)-.019999998)<1.e-12
records=[]
best=T.copy()
def consider(t):
    global best
    if cost(t)<cost(best) and residual(t)<=.019999997:
        best=t.copy()
def move(x,y):
    """Search the segment from a valid to an invalid iterate. Keep the valid end."""
    for _ in range(33):
        m=.5*(x+y)
        if show(m)[1] <= 19.999996:
            x=m
        else:
            y=m
    return x
good=v.copy()
for mu,eps,steps in [(500000,5e-6,190),(1000000,2e-6,190),(1150000,1e-6,400),
                     (1150000,2e-7,500),(1150000,5e-8,400),(950000,5e-8,320),
                     (820000,3e-7,620),(860000,8e-8,540),(960000,4e-8,480)]:
    res=minimize(fun,v,args=(mu,eps),method='L-BFGS-B',jac=True,
                 options=dict(maxiter=steps,ftol=1e-15,maxcor=10))
    v=res.x
    val=show(v)
    if val[1]<=19.999996:
        good=v
        keep=v
    elif show(good)[1]<=19.999996:
        keep=move(good,v)
    else:
        keep=good
    consider(T+proj(keep.reshape(T.shape)))
    records.append(dict(mu=mu,epsilon=eps,iterations=int(res.nit),trial=val,retained=show(keep),
                        best=float(cost(best))))
    print(records[-1],flush=True)
w=best[:,:127]
new_a=(best[:,-1]-w.sum(1))[:,None,:]
d1=float(np.max(abs(a-new_a)))
d2=float(np.max(abs((best@new_a.transpose(0,2,1))-(T@a.transpose(0,2,1)))))
assert max(d1,d2)<1.e-11 and residual(best)<.02
s['W']=np.ascontiguousarray(w)
s['H2_I']=np.ascontiguousarray(best[:,-1])
np.savez_compressed(out/'submission.npz',**s)
report=dict(history=records,lambda2=float(cost(best)),e2=residual(best),max_da=d1,max_dTa=d2)
(out/'refinement.json').write_text(json.dumps(report,indent=2)+'\n')
