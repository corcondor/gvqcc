"""Full-input anchor component, NOT an InvSqrt submission."""
from coarse import D, NativeKMB, Op, parent, sha
from decimal import Decimal,localcontext
import json, numpy as np
MOD=1<<128
N=3133452
def theta(x):
 with localcontext() as c:
  c.prec=90
  return int((Decimal(MOD)/Decimal(x).sqrt()).to_integral_value())%MOD
def build():
 k=parent();ops=[];ang=[];coins=0
 def x(q):ops.append(Op(17,(q,)))
 def cx(a,b):ops.append(Op(33,(a,b)))
 def cc(a,b,t):ops.append(Op(49,(a,b,t)))
 def clear(a,b,t):
  nonlocal coins
  ops.append(Op(80,(t,),measurement=coins));ops.append(Op(160,(a,b),condition=coins));coins+=1
 def phase(q,v):
  v=(v+MOD//2)%MOD-MOD//2
  if v:ops.append(Op(19,(q,)));ang.append(v)
 phase(20,theta(1<<20));phase(21,theta(2<<20))
 x(20);x(21);cc(20,21,22);x(20);x(21)
 u,v=32,33
 for s in range(1,11):
  p=21+s;a=20-2*s;b=a+1;t0=1<<a
  th1,th2,th3=[theta(i*t0) for i in (1,2,3)]
  if s<10:cx(p,p+1)
  cc(p,a,u);phase(u,th1)
  if s<10:cx(u,p+1)
  cc(p,b,v);phase(v,th2)
  if s<10:cx(v,p+1)
  clear(p,b,v)
  cc(u,b,v);phase(v,th3-th1-th2)
  if s<10:cx(v,p+1)
  clear(u,b,v);clear(p,a,u)
 for s in range(10,1,-1):
  p=21+s;a=20-2*(s-1);b=a+1
  x(a);x(b);cc(a,b,v);clear(p-1,v,p);clear(a,b,v);x(a);x(b)
 x(20);x(21);clear(20,21,22);x(20);x(21)
 h=list(k.header);h[1]=34;h[2]=coins;h[10]=len(ang);k.header=tuple(h);k.ops=ops
 k.sections=[(i,b''.join(a.to_bytes(16,'little',signed=True) for a in ang) if i==10 else v) for i,v in k.sections]
 out=D/'ANCHOR_ONLY_NOT_SUBMISSION.kmb';out.write_bytes(k.to_bytes())
 assert sha(out)=='089ecfa6ce658ad5a543aeb6e054dd3dd17fc144b3e4e8ea196467bbdcb7f559'
 return out
def verify_anchor(path):
 import kickmix as km
 from verify_submission_invsqrt import ProblemSpecInvSqrt,validate_registers,to_bits,from_bits,half_turns_to_units,reference_values
 circuit=km.Circuit.from_file(str(path),format='kmb')
 spec=ProblemSpecInvSqrt.for_n_p(10)
 reg,scratch=validate_registers(circuit,spec)
 all_x=np.arange(1,N+1,dtype=np.uint64)
 s=((22-(np.floor(np.log2(all_x)).astype('int64')+1))//2).astype(np.uint64)
 x0=((all_x<<(2*s))&np.uint64(3<<20))>>(2*s)
 reps,inv=np.unique(x0,return_inverse=True)
 target,_=reference_values(spec,reps);target=target[inv]
 batch=2044;assert N%batch==0
 results=[]
 for seed in (20261213,20261214):
  sim=km.Simulator(batch_size=batch,debug_print=False,counting_operations=True,seed=seed);worst=0
  for i in range(0,N,batch):
   xs=all_x[i:i+batch];sim.clear_for_shot();sim.write_across_shots(reg,to_bits(xs,spec.width));sim.do(circuit)
   assert np.array_equal(from_bits(sim.read_across_shots(reg)),xs)
   assert not sim.read_across_shots(scratch).any()
   got=np.array([half_turns_to_units(sim.read_shot_phase(j)) for j in range(batch)],dtype=np.uint64)
   err=np.abs((got-target[i:i+batch]).view(np.int64)).view(np.uint64)
   worst=max(worst,int(err.max()));assert worst<=1
  st=sim.operation_statistics()
  results.append(dict(seed=seed,shots=N,executed_paid=st.num_toffoli_like/N,generic_rotations=st.num_z_pow(min_clifford_hierarchy_level=4)/N,max_anchor_error_ticks=worst))
  print('ANCHOR_ONLY',json.dumps(results[-1]),flush=True)
 return results
def residual_model():
 c=[-0.16537315574311415,-0.1437341615301612,0.018518736179785347,-0.002649420008908715,0.0003979016259916165,-6.146247671682175e-05,9.673310295685653e-06,-1.546594981813603e-06,2.5401627295555637e-07]
 m=np.arange(1<<20,1<<22,dtype=np.int64);a=m>>20;u=m/(a<<20)-1
 e=np.abs((1+np.polynomial.chebyshev.chebval(2*u-1,c))*np.sqrt(1+u)-1)*2**24
 assert e.max()<1
 return dict(scope='numerical_model_only_residual_not_compiled',degree=8,normalized_points=len(m),ratio=float(e.max()),violations=int(np.count_nonzero(e>1)),coefficients=c)
if __name__=='__main__':
 p=build();r=dict(scope='ANCHOR_ONLY_NOT_SUBMISSION',eligible_for_submission=False,sha256=sha(p),native=verify_anchor(p),residual=residual_model());(D/'anchor_receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True)
