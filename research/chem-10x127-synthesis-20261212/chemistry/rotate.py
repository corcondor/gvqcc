"""Factor rotations within each group leave both errors and the gap invariant.
Each column of the tall matrix stacks w_b and H2_I.
"""
from words_test import *
def run(name):
 src=np.load('chemistry/'+name+'_joint.npz')
 w=src['W'];base=np.concatenate([w,src['H2_I'][:,None,:]],axis=1)
 z0=np.concatenate([z['W'],z['H2_I'][:,None,:]],axis=1)
 k=w.shape[-1];I=np.eye(k)
 def cost(m):return .25*np.sum(np.abs(m).sum(axis=1)**2,axis=1)
 # Match the original columns with largest norm as a second starting point.
 Q=[]
 for a,b in zip(base[:9],z0):
  t=b[:,np.argsort(-la.norm(b,axis=0))[:k]]
  Q.append(la.orthogonal_procrustes(a,t)[0])
 q=np.stack(Q+[I])
 def choose(old,new):return np.where((cost(new)<cost(old))[:,None,None],new,old)
 a=choose(base,base@q);history=[float(sum(cost(base))),float(sum(cost(a)))]
 for eps in [1.e-3,1.e-4,1.e-5,1.e-6,1.e-7,1.e-8]:
  def decode(t):
   x=t.reshape(q.shape)
   h=np.linalg.inv(I+x-x.transpose(0,2,1))
   return a@(2*h-I),h
  def f(t):
   b,h=decode(t);D=np.sqrt(b*b+eps**2);sc=D.sum(axis=1,keepdims=True)
   d=b/D*sc*.5
   L=h.transpose(0,2,1)
   dx=-2*(L@a.transpose(0,2,1)@d@L)
   return .25*np.sum(sc*sc),(dx-dx.transpose(0,2,1)).ravel()
  sol=minimize(f,np.zeros(q.size),jac=True,method='L-BFGS-B',options={'maxiter':160,'maxcor':12,'gtol':1e-10,'ftol':1e-15})
  a=choose(a,decode(sol.x)[0]);history.append(float(sum(cost(a))));print(eps,history[-1],flush=True)
 params=dict(src);params.update(W=a[:,:-1,:],H2_I=a[:,-1,:])
 out=Path('chemistry')/(name+'_rotated.npz');np.savez_compressed(out,**params)
 metrics=evaluate_words(load_inputs(out),src['angle_words'],src['tree_edges'],7)
 before=json.load(open('chemistry/'+name+'_joint.json'))['metrics']
 for key in ['error_1','error_2','E_gap']:
  assert abs(before[key]-metrics[key])<1.e-8
 result=dict(lambda2=history,metrics={key:float(val) if key!='gap_in_domain' else bool(val) for key,val in metrics.items()})
 print(result,flush=True);out.with_suffix('.json').write_text(json.dumps(result,indent=1))
if __name__=='__main__':run(sys.argv[1])
