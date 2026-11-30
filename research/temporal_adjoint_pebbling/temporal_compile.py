"""Physical width-bounded compiler for a fixed quadratic-closure witness.
Does not assume the witness is correct on inputs outside its sampled domain.
Pinned V112; replace only the first conditional cubic repayment. No new HMR.
"""
import argparse, collections, hashlib, json, random
from pathlib import Path
import numpy as np
from native_kmb import NativeKMB,Op
ROOT=Path(__file__).resolve().parent
BASE=[None,0,1,2,3,4,6,8,10,11,12,13,14,15,16,17,18,19,21,22,23,24,25,27,28,30,31,32,33,34,36]
FREE=[5,7,9,20,26,29]
PIN='a545e8cf34f95cfbdaf0db475409e3a56dc4edefe3010cc5fa6cf4af89797e1a'

def load_witness(path):
 w=json.loads(path.read_text());assert w['base_rank']==len(BASE)
 return w,{h['direction']:h['quadratic_factors'] for h in w['helpers']}

def count(ops):
 a=collections.Counter(o.raw&127 for o in ops)
 return dict(ops=len(ops),CCX=a[49],CCZ=a[48],CSWAP=a[50],HMR=a[80],paid=a[49]+a[48]+a[50])

class Compiler:
 def __init__(self,defs):
  self.defs=defs;self.free=FREE[:];self.live={};self.ops=[];self.max_live=0;self.computations=collections.Counter()
 def emit(self,t,*w):self.ops.append(Op(t|128,tuple(w),condition=880))
 def take(self,i):
  if i in self.live:raise AssertionError('recursive cycle')
  assert self.free,'width exceeded'
  w=self.free.pop();self.live[i]=w;self.max_live=max(self.max_live,len(self.live));return w
 def release(self,i):self.free.append(self.live.pop(i))
 def value(self,i):
  if i<len(BASE):return BASE[i]
  if i in self.live:return self.live[i]
  raise AssertionError(i)
 def eval(self,i):
  if i<len(BASE) or i in self.live:return False
  t=self.take(i);self.computations[i]+=1
  for a,b in self.defs[i]:self.term(a,b,t)
  return True
 def uncompute(self,i,mark):
  self.ops.extend(reversed(self.ops[mark[0]:mark[1]]));self.release(i)
 def term(self,a,b,t=None):
  m=[]
  for i in dict.fromkeys([a,b]):
   p=len(self.ops)
   if self.eval(i):m.append((i,(p,len(self.ops))))
  x,y=self.value(a),self.value(b)
  if x is None and y is None:
   if t is None:self.emit(0)
   else:self.emit(17,t)
  elif x is None or y is None or x==y:
   z=y if x is None else x
   if t is None:self.emit(16,z)
   else:self.emit(33,z,t)
  else:
   if t is None:self.emit(32,x,y)
   else:self.emit(49,x,y,t)
  for i,p in reversed(m):self.uncompute(i,p)
 def phase(self,w):
  for i in w['target_representation']:
   if i in self.defs:
    for a,b in self.defs[i]:self.term(a,b)
   else:self.term(i,0)
  assert not self.live and set(self.free)==set(FREE)
  return self.ops

def states(c,xs,seed,cut=None):
 n=len(xs); F=(1<<n)-1; rng=random.Random(seed)
 q=[int.from_bytes(np.packbits((xs>>i)&1,bitorder='little').tobytes(),'little')for i in range(22)]+[0]*15
 b=[0]*c.header[2];s=[F];phase=0;rot=[]
 for i,o in enumerate(c.ops):
  if cut is not None and i==cut:return q,b,phase
  t=o.raw&127;w=o.wires;g=s[-1]
  if o.condition is not None:g&=b[o.condition]
  if o.raw==129:s.append(g)
  elif o.raw==1:s.pop()
  elif t==17:q[w[0]]^=g
  elif t==33:q[w[1]]^=g&q[w[0]]
  elif t==49:q[w[2]]^=g&q[w[0]]&q[w[1]]
  elif t in (34,50):
   if t==50:g&=q[w[0]]
   a,d=w[-2:];v=g&(q[a]^q[d]);q[a]^=v;q[d]^=v
  elif t==80:
   coin=rng.getrandbits(n);phase^=g&q[w[0]]&coin;q[w[0]]&=F^g;b[o.measurement]=(b[o.measurement]&(F^g))^(g&coin)
  elif t in (64,65):b[o.measurement]=(b[o.measurement]&(F^g))^(g if t==65 else 0)
  elif t==66:b[o.measurement]^=g
  elif t in (0,16,32,48):
   for j in w:g&=q[j]
   phase^=g
  elif t==19:rot.append(g&q[w[0]])
  else:raise ValueError((i,o))
 assert len(s)==1
 return q,b,phase,rot

def verify_witness(c,w,defs,xs,seed):
 q,_,_=states(c,xs,seed,27293);F=(1<<len(xs))-1
 vals=[F]+[q[i]for i in BASE[1:]]
 vals={i:v for i,v in enumerate(vals)}
 for i,pairs in sorted(defs.items()):
  z=0
  for a,b in pairs:z^=vals[a]&vals[b]
  vals[i]=z
 got=0
 for i in w['target_representation']:got^=vals[i]
 return dict(shots=len(xs),mismatches=(got^q[9]).bit_count(),zero_at_cut=[i for i in FREE if i!=9 and q[i]==0])

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--parent',type=Path,default=ROOT/'parent.kmb');ap.add_argument('--witness',type=Path,default=ROOT/'closure_witness.json');ap.add_argument('--output',type=Path,default=ROOT/'candidate_REJECTED.kmb');a=ap.parse_args()
 assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
 c=NativeKMB.read(a.parent);assert c.to_bytes()==a.parent.read_bytes()
 w,defs=load_witness(a.witness);p=Compiler(defs);new=p.phase(w)
 assert c.ops[27293]==Op(80,(9,),measurement=880)
 assert c.ops[27295]==Op(176,(17,19,36),condition=880)
 out=NativeKMB(c.prefix16,c.header,c.sections,c.ops[:27294]+new+c.ops[27298:]);a.output.write_bytes(out.to_bytes());out=NativeKMB.read(a.output)
 print('compiled',count(c.ops),count(out.ops),'peak extra',p.max_live,flush=True)
 r=random.Random(20261130);orig=np.concatenate([np.arange(1,8193,dtype=np.uint32),np.array([r.randrange(1,3133453)for _ in range(24576)],dtype=np.uint32)])
 rng=random.Random(703218);fresh=np.array([rng.randrange(1,3133453)for _ in range(32768)],dtype=np.uint32)
 checks=[]
 for name,xs,seed in [('original',orig,20261130),('fresh',fresh,703218),('fresh2',fresh,138249)]:
  v=verify_witness(c,w,defs,xs,seed);x=states(c,xs,seed);y=states(out,xs,seed)
  mm=[sum((a^b).bit_count() for a,b in zip(x[k],y[k])) for k in (0,1,3)];row=dict(panel=name,**v,quantum_bit_mismatches=mm[0],classical_bit_mismatches=mm[1],rotation_control_bit_mismatches=mm[2],phase_mismatches=(x[2]^y[2]).bit_count());checks.append(row);print(row,flush=True)
 rec=dict(parent_sha256=PIN,candidate_sha256=hashlib.sha256(a.output.read_bytes()).hexdigest(),physical_width=out.header[1],scratch_peak=p.max_live,helpers=len(defs),old=count(c.ops),new=count(out.ops),extra_conditional_ccx=count(new)['CCX'],expected_paid_delta_under_fair_coin=(count(new)['CCX']-1)/2,checks=checks,disposition='REJECTED: cost regression and sample-only witness, not a score candidate')
 (a.output.parent/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
if __name__=='__main__':main()
