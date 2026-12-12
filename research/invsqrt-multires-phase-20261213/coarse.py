"""Restricted-domain architecture experiment; NEVER a submission circuit."""
from pathlib import Path
import sys, json, zlib, base64, hashlib, functools, collections
import numpy as np
D=Path(__file__).resolve().parent
UP=D.parent/'invsqrt36-encoded-regions-20261213'/'next'
sys.path.insert(0,str(UP/'base'))
from native_kmb import NativeKMB,Op
from inv_guard import audit
PARENT='b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def parent():
 p=UP/'early36.kmb'
 assert sha(p)=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
 k=NativeKMB.read(p)
 d=json.loads(zlib.decompress(base64.b64decode((D/'parent_delta.b64').read_text())))
 k.header=tuple(d['header']);k.prefix16=base64.b64decode(d['prefix'])
 changes={i:base64.b64decode(v) for i,v in d['nonop']}
 k.sections=[(i,changes.get(i,v)) for i,v in k.sections]
 for i,j,ops in reversed(d['edits']):
  k.ops[i:j]=[Op(r,tuple(w),m,c) for r,w,m,c in ops]
 p=D/'parent.kmb';p.write_bytes(k.to_bytes());assert sha(p)==PARENT
 return k
def add(a,b):
 c=a.copy()
 for m,v in b.items():
  t=c.get(m,0)^v
  if t:c[m]=t
  else:c.pop(m,None)
 return c
def mul(a,b):
 c={}
 for m,v in a.items():
  for n,w in b.items():
   t=c.get(m|n,0)^(v&w)
   if t:c[m|n]=t
   else:c.pop(m|n,None)
 return c
def basis(cols):
 B={}
 for j,x in enumerate(cols):
  s=1<<j
  while x:
   m=max(x);p=(m,x[m].bit_length())
   if p not in B:B[p]=(x,s);break
   v,t=B[p];x=add(x,v);s^=t
 return B
def solve(B,x):
 s=0
 while x:
  m=max(x);p=(m,x[m].bit_length())
  if p not in B:return None
  v,t=B[p];x=add(x,v);s^=t
 return s
def representatives(b):
 x=np.arange(1,3133453,dtype=np.uint32)
 s=(22-(np.floor(np.log2(x)).astype('int32')+1))//2
 return np.unique(((x<<(2*s))&~np.uint32((1<<b)-1))>>(2*s))
def trace(k,xs,rewrite=False):
 allbits=(1<<len(xs))-1
 one={0:allbits}
 B,guards,dep,dead,p=audit(k)
 @functools.lru_cache(None)
 def anf(i):
  if i<2:return frozenset([0]) if i else frozenset()
  v,l,h=B.nodes[i];a,b=anf(l),anf(h)
  return a^frozenset(t|(1<<v) for t in a^b)
 init=[{0:int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
 init=[{m:v for m,v in a.items() if v} for a in init];q=init[:]
 edits=[];sign={};hmr=[];rot=[];peak=0
 for i,o in enumerate(k.ops):
  c=o.raw&127;w=o.wires;gg=anf(guards[i]);g={m:allbits for m in gg};p_i=B.prob(guards[i])
  def phase():
   v=g
   for j in w:v=mul(v,q[j])
   return v
  if rewrite and (c in (48,49,50,80) or (o.condition is not None or dep[i]) and c in (17,33,34)):
   peak=max(peak,len(basis([one]+q))-1)
  if rewrite and gg and c in (48,49,50):
   if c==49:
    a,d,t=w;inds=[j for j in range(36) if j!=t]
    v=mul(mul(q[a],q[d]),g)
    sol=solve(basis([g]+[mul(q[j],g) for j in inds]),v)
    if sol is not None:
     ops=[]
     if sol&1:ops.append(Op(17|(o.raw&128),(t,),condition=o.condition))
     for j,z in enumerate(inds,1):
      if sol>>j&1:ops.append(Op(33|(o.raw&128),(z,t),condition=o.condition))
     edits.append((i,ops,p_i))
   elif c==50:
    a,d,t=w;v=mul(mul(q[a],add(q[d],q[t])),g)
    if not v:edits.append((i,[],p_i))
    elif mul(q[a],g)==g:edits.append((i,[Op(34|(o.raw&128),(d,t),condition=o.condition)],p_i))
   elif not phase():edits.append((i,[],p_i))
  if c in (0,16,32,48):sign=add(sign,phase())
  elif c==19:rot.append(phase())
  elif c==80:
   hmr.append((o.measurement,gg,mul(q[w[0]],g)))
   q[w[0]]=mul(q[w[0]],add(one,g))
  elif c==17:q[w[0]]=add(q[w[0]],g)
  elif c==33:q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
  elif c==49:q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
  elif c in (34,50):
   a,b=w[-2:];v=add(q[a],q[b])
   if c==50:v=mul(v,q[w[0]])
   v=mul(v,g);q[a]=add(q[a],v);q[b]=add(q[b],v)
 assert q==init
 return (sign,hmr,rot),edits,peak
def native(p,xs):
 import kickmix as km
 from verify_submission_invsqrt import ProblemSpecInvSqrt,validate_registers,to_bits,from_bits,reference_values,half_turns_to_units
 k=km.Circuit.from_file(str(p),format='kmb')
 spec=ProblemSpecInvSqrt.for_n_p(10)
 reg,scratch=validate_registers(k,spec)
 results=[]
 for seed in (20261213,20261214):
  values=np.tile(xs.astype(np.uint64),64)
  # Pad to 64 shots for the native batch ABI; all padded lanes are valid representatives.
  sim=km.Simulator(batch_size=64,debug_print=False,counting_operations=True,seed=seed)
  worst=0.
  for start in range(0,len(values),64):
   x=values[start:start+64]
   sim.clear_for_shot()
   sim.write_across_shots(reg,to_bits(x,spec.width));sim.do(k)
   assert np.array_equal(from_bits(sim.read_across_shots(reg)),x)
   if len(scratch):assert not sim.read_across_shots(scratch).any()
   target,tol=reference_values(spec,x)
   theta=np.array([half_turns_to_units(sim.read_shot_phase(i)) for i in range(64)],dtype=np.uint64)
   used=np.abs((theta-target).view(np.int64)).view(np.uint64)
   assert np.all(used<=tol)
   worst=max(worst,float((used/tol).max()))
  st=sim.operation_statistics()
  results.append(dict(seed=seed,shots=len(values),executed_paid=st.num_toffoli_like/len(values),worst_error_over_tolerance=worst))
 return results
def main():
 k=parent();rows=[]
 for b in (12,14,16,18,20):
  xs=representatives(b);a,edits,peak=trace(k,xs,True);q=NativeKMB.read(D/'parent.kmb')
  for i,ops,p in reversed(edits):q.ops[i:i+1]=ops
  fn=D/f'RESTRICTED_{b}.kmb';fn.write_bytes(q.to_bytes());c,_,_=trace(q,xs)
  assert a==c
  expected=sum(audit(q)[-1][j] for j in (48,49,50))
  r=dict(bits=b,representatives=len(xs),rank_peak=peak,expected_paid=expected,edits=len(edits),sha256=sha(fn),exact_all_HMR_histories=True,eligible_for_submission=False)
  if b>=18:r['native_restricted_diagnostic']=native(fn,xs)
  rows.append(r);print(json.dumps(r),flush=True)
 (D/'receipt.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':main()
