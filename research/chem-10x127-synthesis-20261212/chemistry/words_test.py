"""Fit one-body shifts of a quantized 10-group solution. Word metrics only.
The fixed S, H1_I, first 1,219 words and full tree are kept throughout.
"""
from quantize import snap,score, h,i,j,s,z,reconstruct_u_vectors,A,la,np,sys,Path,json
from scipy.optimize import linear_sum_assignment,minimize
from dfthcsos.verify import load_inputs, evaluate_words
def fit_shift(name):
 inp=np.load(name+'_scratch.npz');v=inp['U'];k=inp['W'].shape[-1]
 words=np.concatenate([z['angle_words'],snap(v[-1:],True)])
 vec=reconstruct_u_vectors(words/64,z['tree_edges'])
 vec/=np.linalg.norm(vec,axis=1,keepdims=True)
 v=vec[76:].reshape(10,127,76)
 w=score(v,inp['W'],weights=True)
 p=v[:,:,i]*v[:,:,j]*s
 X=(w.transpose(0,2,1)@p).reshape(-1,len(i))
 Z=A[:,:76];V=vec[:76]
 initial=la.lstsq(np.c_[Z,X.T],h)[0][76:]
 pre=np.maximum(la.norm(X,axis=1),1.e-5)
 def get(q):
  g=q/pre
  b=h-g@X
  mat=np.empty((76,76));mat[i,j]=mat[j,i]=b/s
  eig,E=np.linalg.eigh(mat)
  ids=linear_sum_assignment(-np.abs(V@E))[1]
  diff=b-Z@eig[ids]
  w_eig=Z.T@diff
  D=(E[:,ids]*w_eig)@E[:,ids].T
  d=diff-D[i,j]*s
  gap=-559.1324731485038-2*np.minimum(eig,0).sum()+.5*g@g
  return .5*diff@diff, -(X@d)/pre,gap
 def f(x):return get(x)[:2]
 x=initial*pre
 history=[]
 for it in range(3):
  value,grad,gap=get(x)
  history.append([float(np.sqrt(2*value)*1000),float(gap)])
  if it<2:
   sol=minimize(f,x,jac=True,method='L-BFGS-B',options={'maxiter':200,'gtol':1e-12,'ftol':1e-16,'maxcor':24})
   x=sol.x
 g=(x/pre).reshape(10,k)
 out=Path('chemistry')/(name+'_words.npz')
 np.savez_compressed(out,U=v,W=w,H2_I=g+w.sum(axis=1),Hsym_lower=z['Hsym_lower'],H1_I=z['H1_I'],tree_edges=z['tree_edges'],angle_words=words)
 metrics=evaluate_words(load_inputs(out),words,z['tree_edges'],7)
 assert abs(metrics['error_1']-history[-1][0]*1e-3)<1.e-8
 assert abs(metrics['E_gap']-history[-1][1])<1.e-7
 chk=json.load(open('chemistry/'+name+'_quant.json'))
 assert abs(metrics['error_2']*1000-chk['round']['e2_refit'])<1.e-5
 r={'kind':'words_only_unconstrained_H2_I','H1_mHa_gap_history':history,'metrics':{key:float(val) if key!='gap_in_domain' else bool(val) for key,val in metrics.items()}}
 out.with_suffix('.json').write_text(json.dumps(r,indent=2));print(name,r,flush=True)
if __name__=='__main__':
 for name in sys.argv[1:]:fit_shift(name)
