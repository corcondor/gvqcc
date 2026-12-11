"""Local continuous relaxation of the normalized two-body orbitals.
Compares against the unperturbed dictionary. No one-body fit or lambda claim.
"""
import numpy as np, scipy.linalg as la, json,sys,time
from scipy.optimize import minimize
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from pathlib import Path
from fit import P,T,orig,zold,augment,c12,R,H,E0,projection
n=76;i,j=np.tril_indices(n);s=np.where(i==j,1.,2**.5)
z=np.load('base.npz'); u=reconstruct_u_vectors(z['angle_words']/64,z['tree_edges'])[76:]
u/=la.norm(u,axis=1,keepdims=True)
def seed(groups,k,cycles):
 Gs=[]; Zs=[];Ls=[]
 for ix,g in enumerate(groups):
  Q,r=la.qr(R[:,g],mode='economic')
  Gs.append(Q);Ls.append(r)
  if ix<9:
   tmp=Q.T@zold[ix]
   Zs.append(projection(tmp@tmp.T,k))
  else: Zs.append(np.zeros((len(g),k)))
 Q=np.hstack(Gs)
 G=Q.T@Q; B=Q.T@H@Q
 cuts=np.cumsum([0]+[len(g) for g in groups])
 slices=[slice(x,y) for x,y in zip(cuts,cuts[1:])]
 for t in range(cycles):
  for a,r in enumerate(slices):
   M=B[r,r].copy()
   for b,c in enumerate(slices):
    if a==b:continue
    x=G[r,c]@Zs[b]
    M-=x@x.T
   Zs[a]=projection(M,k)
 return np.ascontiguousarray(u[np.array(groups)]),np.stack([la.solve_triangular(L,Z) for L,Z in zip(Ls,Zs)])
def optimize(groups,k,name,steps):
 start=time.time()
 U,W=seed(groups,k,100);m=U.size
 if len(sys.argv)>3:
  previous=np.load(sys.argv[3]);U,W=previous['U'],previous['W']
 # Diagonal scaling using actual derivatives of the Gram factors.
 p=U[:,:,i]*U[:,:,j]*s
 x=W.transpose(0,2,1)@p
 wg=x@x.transpose(0,2,1)
 wt=np.sqrt(np.maximum(.0001,np.diagonal(wg,axis1=1,axis2=2)))[:,None,:]
 ut=np.sqrt(np.maximum(1e-6,2*np.sum((W@wg)*W,axis=2)))[:,:,None]
 def decode(y):
  v=U+y[:m].reshape(U.shape)/ut
  if name.startswith("freeze9_"):v[:9]=U[:9]
  a=la.norm(v,axis=2,keepdims=True)
  return v/a,W+y[m:].reshape(W.shape)/wt,a
 def pack(du,dw):return np.r_[du.ravel(),dw.ravel()]
 const=np.sum(T*T)
 cnt=0;best=[1e9,None];hist=[]
 def f(y):
  nonlocal cnt
  v,w,a=decode(y)
  vf=v.reshape(-1,n)
  p=(vf[:,i]*vf[:,j]*s).reshape(*v.shape[:2],-1)
  x=(w.transpose(0,2,1)@p).reshape(-1,len(i))
  xx=x@x.T;xt=x@T
  score=.25*(const+np.sum(xx*xx)-2*np.sum(xt*x))
  dx=(xx@x-xt).reshape(len(groups),k,-1)
  dw=p@dx.transpose(0,2,1)
  dp=(w@dx).reshape(len(vf),-1)
  # Convert the off-diagonal weights back into a symmetric matrix.
  a1=np.zeros((len(vf),n,n));a1[:,i,j]=dp*s
  du=(np.einsum('bij,bj->bi',a1,vf)+np.einsum('bij,bi->bj',a1,vf)).reshape(v.shape)
  du=(du-np.sum(v*du,axis=2,keepdims=True)*v)/a
  if name.startswith("freeze9_"):du[:9]=0
  cnt+=1
  if score<best[0]:best[:]=score,y.copy()
  if cnt==1 or cnt%10==0:
   print(name,cnt,round(2000*np.sqrt(best[0]),6),'mHa',round(time.time()-start,2),'sec',flush=True)
   hist.append([cnt,float(2000*np.sqrt(best[0]))])
  return score,pack(du/ut,dw/wt)
 y0=np.zeros(U.size+W.size)
 sol=minimize(f,y0,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,ftol=1e-15,gtol=1e-13,maxcor=18))
 v,w,_=decode(best[1])
 def exact(v,w):
  p=v[:,:,i]*v[:,:,j]*s
  x=(w.transpose(0,2,1)@p).reshape(-1,len(i))
  return la.norm(x.T@x-T)*1000
 # Undo tree by eliminating children to choose a nearest 7-bit angle at each stage.
 def snap(v):
  w=v.copy().reshape(-1,n); theta=[]
  for r,c in z['tree_edges'][::-1]:
   th=np.arctan2(w[:,c],w[:,r]);theta.append(th)
   w[:,r]=np.hypot(w[:,r],w[:,c]);w[:,c]=0.
  t=np.stack(theta[::-1],axis=1)/np.pi
  assert np.max(np.abs(reconstruct_u_vectors(t,z['tree_edges'])-v.reshape(-1,n)))<1e-9
  vs=reconstruct_u_vectors(np.rint(t*64)/64,z['tree_edges']).reshape(v.shape)
  if name.startswith("freeze9_"):vs[:9]=U[:9]
  return vs
 # Within the small perturbation region, test reverting to the original grid as well.
 res=dict(seed_mHa=exact(U,W),continuous_mHa=exact(v,w),same_angles_mHa=exact(U,w),independent_round_mHa=exact(snap(v),w),max_rotation_norm_change=float(la.norm(v-U,axis=2).max()),iterations=int(sol.nit),evaluations=cnt,history=hist)
 print(name,res,flush=True)
 Path('chemistry/'+name+'.json').write_text(json.dumps(res,indent=2))
 np.savez_compressed(name+'_scratch.npz',U=v,W=w)
if __name__=='__main__':
 cases={'freeze9_C40':(augment(40),40),'freeze9_C41':(augment(41),41),'freeze9_C38':(augment(38),38),'freeze9_C39':(augment(39),39),'10x127_C38':(augment(38),38),'12x95_C34':(c12,34),'9x127_C44':(orig,44)}
 name=sys.argv[1];optimize(*cases[name],name+('_extended' if len(sys.argv)>3 else ''),int(sys.argv[2]))
