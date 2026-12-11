"""Re-fit only native g at fixed 7-bit angles and fixed two-body weights.
Optimize the exact matched one-body objective plus a smooth gap penalty.
Keep only accepted words. Never load or assume any new ANGLE KMB.
"""
from words_test import *
from dfthcsos.verify import passes_accuracy
name='freeze9_C41'
src=np.load('chemistry/'+name+'_rotated.npz')
w=src['W'];g0=(src['H2_I']-w.sum(axis=1)).ravel();v=src['U'];k=w.shape[-1]
V=reconstruct_u_vectors(z['angle_words'][:76]/64,z['tree_edges']);V/=la.norm(V,axis=1,keepdims=True)
p=v[:,:,i]*v[:,:,j]*s
X=(w.transpose(0,2,1)@p).reshape(-1,len(i))
Z=A[:,:76]
ev,U=la.eigh(X@X.T)
C=(U/np.sqrt(ev[None,:]+1.e-6))@U.T
lam2=np.sum(np.abs(w),axis=1).ravel()
K=559.1324731485038
target=3.914901
best=[np.inf,None];hist=[]
def evaluate(t):
 g=g0+C@t
 b=h-g@X
 H=np.empty((76,76));H[i,j]=H[j,i]=b/s
 ev,E=np.linalg.eigh(H)
 ids=linear_sum_assignment(-np.abs(V@E))[1]
 diff=b-Z@ev[ids]
 D=(E[:,ids]*(Z.T@diff))@E[:,ids].T
 d=diff-D[i,j]*s
 e1=la.norm(diff)
 gap=-K-2*np.minimum(ev,0).sum()+.5*g@g
 neg=E[:,ev<0];P=neg@neg.T
 dg=g+2*X@(P[i,j]*s)
 h2=g+w.sum(axis=1).ravel()
 lam=np.sum(np.abs(ev))+.25*np.sum((lam2+np.abs(h2))**2)
 leff=np.sqrt(gap*(2*lam-gap)) if gap>0 else np.inf
 if 3.91489802<gap and e1<.01999995 and leff<best[0]:
  best[:]=leff,g.copy()
 return e1,gap,leff,(-X@d),dg
def f(t):
 e1,gap,leff,de,dg=evaluate(t)
 return .5*(e1*e1+coef*(gap-target)**2),C@(de+coef*(gap-target)*dg)
t=np.zeros(len(g0));evaluate(t)
for coef in (0.,.00002,.0002,.002,.02,.2,2.,20.):
 sol=minimize(f,t,jac=True,method='L-BFGS-B',options={'maxiter':100,'ftol':1e-16,'gtol':1e-12,'maxcor':18})
 t=sol.x
 row=[coef,*map(float,evaluate(t)[:3]),float(best[0])];hist.append(row);print(row,flush=True)
g=best[1].reshape(10,k);rec=dict(src);rec['H2_I']=g+w.sum(axis=1)
out=Path('chemistry')/(name+'_gap.npz');np.savez_compressed(out,**rec)
metrics=evaluate_words(load_inputs(out),src['angle_words'],src['tree_edges'],7)
assert passes_accuracy(metrics)
assert abs(metrics['lambda_eff']-best[0])<1.e-7
assert np.array_equal(src['angle_words'][:1219],z['angle_words'])
Amax=(242778329.13144565/(405*metrics['lambda_eff'])-6465)/2
result=dict(passes_accuracy=passes_accuracy(metrics),unchanged_angle_words=91425,loader_exclusive_cap_405Q=float(Amax),history=hist,metrics={key:float(val) if key!='gap_in_domain' else bool(val) for key,val in metrics.items()})
print(result,flush=True);out.with_suffix('.json').write_text(json.dumps(result,indent=1))
