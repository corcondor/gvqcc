"""Joint word-level fit with a fixed 7-bit table. Original builder Syed Asad Ali.
Keep the shifts g constant, tune factor columns, and re-evaluate with official metrics.
"""
from words_test import *
from quantize import T
def fit(name,alpha=.6,steps=100):
 origin=Path('chemistry')/(name+'_words.npz')
 src=np.load(origin);w=src['W'];g=src['H2_I']-w.sum(axis=1)
 v=src['U'];k=w.shape[-1]
 V=reconstruct_u_vectors(z['angle_words'][:76]/64,z['tree_edges'])
 V/=la.norm(V,axis=1,keepdims=True)
 p=v[:,:,i]*v[:,:,j]*s
 Q=[];R=[]
 for b in p:
  q,r=la.qr(b.T,mode='economic')
  Q.append(q);R.append(r)
 Q=np.hstack(Q);R=np.stack(R)
 y0=R@w
 D=Q.T@Q; B=(Q.T@T)@Q
 rows=[slice(r*127,(r+1)*127) for r in range(10)]
 Z=A[:,:76]
 const=np.sum(T*T)
 # Right preconditioner incorporates coupling to the one-body term.
 g2=y0.transpose(0,2,1)@y0+alpha*g[:,:,None]*g[:,None,:]
 eig,U=np.linalg.eigh(g2)
 right=(U/np.sqrt(eig[:,None,:]+1.e-6))@U.transpose(0,2,1)
 history=[];best=[np.inf,None];ncall=0
 def f(t):
  nonlocal ncall
  y=y0+t.reshape(y0.shape)@right
  # X^T X, X^T T X and derivative with respect to each block.
  M=np.concatenate([D[:,r]@u for r,u in zip(rows,y)],axis=1)
  L=np.concatenate([B[:,r]@u for r,u in zip(rows,y)],axis=1)
  S=np.concatenate([u.T@M[r] for r,u in zip(rows,y)])
  obj2=const+np.sum(S*S)-2*sum(np.sum(u*L[r,a*k:(a+1)*k]) for a,(r,u) in enumerate(zip(rows,y)))
  dy=np.stack([M[r]@S[:,a*k:(a+1)*k]-L[r,a*k:(a+1)*k] for a,r in enumerate(rows)])
  b=h-Q@np.einsum('rbc,rc->rb',y,g).ravel()
  H=np.empty((76,76));H[i,j]=H[j,i]=b/s
  ev,E=np.linalg.eigh(H)
  ids=linear_sum_assignment(-np.abs(V@E))[1]
  diff=b-Z@ev[ids]
  D1=(E[:,ids]*(Z.T@diff))@E[:,ids].T
  d=diff-D1[i,j]*s
  dy-=alpha*(Q.T@d).reshape(10,127,1)*g[:,None,:]
  obj1=diff@diff
  loss=.25*obj2+.5*alpha*obj1
  m1,m2=np.sqrt(obj1)*1e3,np.sqrt(obj2)*1e3
  if max(m1,m2)<best[0]:best[:]=max(m1,m2),y.copy()
  ncall+=1
  if ncall%10==0 or ncall==1:
   history.append([ncall,float(m1),float(m2)])
   print(name,ncall,m1,m2,flush=True)
  return loss,(dy@right).ravel()
 sol=minimize(f,np.zeros(y0.size),jac=True,method='L-BFGS-B',options={'maxiter':steps,'ftol':1e-16,'gtol':1e-11,'maxcor':18})
 y=best[1];w=np.stack([la.solve_triangular(r,b) for r,b in zip(R,y)])
 rec={key:src[key] for key in src.files}
 rec.update(W=w,H2_I=g+w.sum(axis=1))
 out=origin.with_name(name+'_joint.npz');np.savez_compressed(out,**rec)
 metrics=evaluate_words(load_inputs(out),src['angle_words'],src['tree_edges'],7)
 assert abs(max(metrics['error_1'],metrics['error_2'])*1000-best[0])<.0001
 target={'alpha':alpha,'steps':int(sol.nit),'metrics':{key:float(val) if key!='gap_in_domain' else bool(val) for key,val in metrics.items()},'history':history}
 print(name,metrics,flush=True);out.with_suffix('.json').write_text(json.dumps(target,indent=1))
if __name__=='__main__':fit(sys.argv[1],float(sys.argv[2]),int(sys.argv[3]))
