"""Snap angle words, re-fit the two-body weights, and test the one-body span."""
from continuous import u,z,orig,augment,c12,T,n,i,j,s,reconstruct_u_vectors,projection
from fit import A,h
import numpy as np, scipy.linalg as la,json,sys
from pathlib import Path
def snap(v,words_only=False):
 w=v.copy().reshape(-1,n);theta=[]
 for r,c in z['tree_edges'][::-1]:
  th=np.arctan2(w[:,c],w[:,r]);theta.append(th)
  w[:,r]=np.hypot(w[:,r],w[:,c]);w[:,c]=0.
 theta=np.stack(theta[::-1],axis=1)/np.pi
 words=np.rint(theta*64).astype(int)%128
 if words_only:return words
 return reconstruct_u_vectors(words/64,z['tree_edges']).reshape(v.shape)
def column_error(Y):
 q=la.qr(Y,mode='economic')[0]
 return 1000*la.norm(h-q@(q.T@h))
def score(v,w,refit=True,weights=False):
 p=v[:,:,i]*v[:,:,j]*s
 X=(w.transpose(0,2,1)@p).reshape(-1,len(i))
 k=w.shape[-1]
 def obj(X):return float(1000*la.norm(T-X.T@X))
 before=obj(X)
 # Fixed H1 angle table. Even if the one-body eigenvalues and all corrections
 # were independently adjustable, the target has to lie within this span.
 edict=column_error(np.c_[A[:,:76],p.reshape(-1,len(i)).T])
 efix=column_error(np.c_[A[:,:76],X.T])
 if not refit:return dict(e2=before,h1_dictionary=edict,h1_fixed_w=efix)
 Zs=[];Qs=[]
 for g,b in zip(p,w):
  q,l=la.qr(g.T,mode='economic'); Qs.append(q);Zs.append(l@b)
 Q=np.hstack(Qs);G=Q.T@Q;B=(Q.T@T)@Q
 slices=[slice(a*len(g),(a+1)*len(g)) for a in range(len(p))]
 for t in range(100):
  for a,r in enumerate(slices):
   M=B[r,r].copy()
   for b,c in enumerate(slices):
    if a==b:continue
    x=G[r,c]@Zs[b];M-=x@x.T
   Zs[a]=projection(M,k)
 if weights:return np.stack([la.solve_triangular(q.T@g.T,b) for g,q,b in zip(p,Qs,Zs)])
 X=np.hstack([q@b for q,b in zip(Qs,Zs)]).T
 return dict(e2=before,h1_dictionary=edict,h1_fixed_w=efix,e2_refit=obj(X),h1_refit_w=column_error(np.c_[A[:,:76],X.T]))
cases={'freeze9_C40':augment(40),'freeze9_C41':augment(41),'freeze9_C39_extended':augment(39),'freeze9_C38':augment(38),'freeze9_C39':augment(39),'10x127_C38':augment(38),'9x127_C44':orig,'12x95_C34':c12,'12x95_C34_extended':c12}
if __name__=="__main__":
 for name in sys.argv[1:]:
  a=np.load(name+'_scratch.npz');v,w=a['U'],a['W'];old=u[np.array(cases[name])]
  b=snap(v)
  if name.startswith("freeze9_"):
   assert np.max(np.abs(v[:9]-old[:9]))<1e-10
   b[:9]=old[:9]
  ok=np.abs(np.sum(v*b,axis=2))>np.abs(np.sum(v*old,axis=2))+1.e-12
  c=np.where(ok[:,:,None],b,old)
  result={'continuous':score(v,w,False)}
  for key,y in [('round',b),('closer_of_old_and_round',c)]:
   result[key]=score(y,w)
   result[key]['n_vectors_changed']=int(np.sum(np.abs(np.sum(y*old,axis=2))<1-1e-12))
   print(name,key,result[key],flush=True)
  Path('chemistry/'+name+'_quant.json').write_text(json.dumps(result,indent=1))
