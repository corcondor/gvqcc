#!/usr/bin/env python3
"""Joint signed reversible resynthesis on two distant arithmetic regions.
No fixed product controls, target lines, or individual carry values.
Physical 36Q compiler, all-legal-input / all-history certificate, official CI gate.
Original parent circuit: Syed Asad Ali, inherited Apache-2.0 LICENSE and NOTICE.
"""
import argparse, bisect, collections, functools, hashlib, itertools, json, operator, random, time
from pathlib import Path
import numpy as np
import z3
from native_kmb import NativeKMB, Op
from inv_guard import audit

N=3133452; Q=36; SHA="be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d"
HERE=Path(__file__).resolve().parent
P=HERE.parent/"invsqrt36-tensor-geometry-invariants-20261214/gemini/invsqrt36_1420_5000.kmb"
PLANS={
 "division-triple": [(3250,3425),(15198,15443)],
 "division-upper": [(2800,3030),(15750,16084)],
 "division-lower": [(3500,3897),(14619,15080)],
 "division-full": [(2783,3897),(14619,16084)],
 "square-pair": [(1395,2780),(18350,19360)],
 "suffix": [(20013,20153)],
 "early": [(646,723)],
}
def load():
 b=P.read_bytes(); assert hashlib.sha256(b).hexdigest()==SHA
 c=NativeKMB.parse(b); assert c.to_bytes()==b and c.header[1]==Q
 return c
def pack(a):return int.from_bytes(np.packbits(a,bitorder="little").tobytes(),"little")
def bit_indices(m):
 while m:
  b=m&-m; yield b.bit_length()-1; m^=b
def parity(n):return n.bit_count()&1
def combo(mask,q,one):
 v=one if mask>>Q&1 else 0
 for j in bit_indices(mask&((1<<Q)-1)):v^=q[j]
 return v

# Exact reduced decision DAG, with packed input truth tables as leaves.
class Formal:
 def __init__(self,xs,nb):
  self.one=(1<<len(xs))-1;self.q=[pack(xs>>j&1) for j in range(22)]+[0]*14
  self.b=[0]*nb;self.stack=[self.one];self.nodes=[];self.unique={};self.cache={}
 def node(self,v,l,h):
  if l==h:return l
  k=(v,l,h)
  if k not in self.unique:self.unique[k]=-len(self.nodes)-1;self.nodes.append(k)
  return self.unique[k]
 def top(self,x):return self.nodes[-x-1][0] if x<0 else -1
 def parts(self,x,v):return self.nodes[-x-1][1:] if x<0 and self.top(x)==v else (x,x)
 def f(self,op,a,b):
  if a>=0 and b>=0:return (a^b) if op==0 else (a&b)
  if not a:return b if op==0 else 0
  if not b:return a if op==0 else 0
  if a==b:return 0 if op==0 else a
  if op==1 and a==self.one:return b
  if op==1 and b==self.one:return a
  if a>b:a,b=b,a
  key=(op,a,b)
  if key not in self.cache:
   v=max(self.top(a),self.top(b));al,ah=self.parts(a,v);bl,bh=self.parts(b,v)
   self.cache[key]=self.node(v,self.f(op,al,bl),self.f(op,ah,bh))
   if len(self.cache)>200000:self.cache.clear()
   return self.node(v,self.f(op,al,bl),self.f(op,ah,bh)) if key not in self.cache else self.cache[key]
  return self.cache[key]
 def step(self,i,o):
  X=lambda a,b:self.f(0,a,b);A=lambda a,b:self.f(1,a,b)
  k=o.raw&127;w=o.wires;g=self.stack[-1];one=self.one;q=self.q
  if o.condition is not None:
   v=self.b[o.condition&0x7fffffff]
   if o.condition>>31:v=X(v,one)
   g=A(g,v)
  if k==1:
   if o.condition is None:self.stack.pop()
   else:self.stack.append(g)
  elif not g:return
  elif k==17:q[w[0]]=X(q[w[0]],g)
  elif k==33:q[w[1]]=X(q[w[1]],A(g,q[w[0]]))
  elif k==49:q[w[2]]=X(q[w[2]],A(g,A(q[w[0]],q[w[1]])))
  elif k in (34,50):
   a,b=w[-2:];v=A(g,X(q[a],q[b]))
   if k==50:v=A(v,q[w[0]])
   q[a]=X(q[a],v);q[b]=X(q[b],v)
  elif k==80:
   coin=self.node(i,0,one);self.b[o.measurement]=X(A(self.b[o.measurement],X(one,g)),A(coin,g));q[w[0]]=A(q[w[0]],X(one,g))
  elif k in (64,65,66):
   b=o.measurement;self.b[b]=X(self.b[b],g) if k==66 else X(A(self.b[b],X(one,g)),g if k==65 else 0)
  elif k not in (0,16,19,32,48):raise ValueError((i,k))
def capture(c,xs,cuts):
 s=Formal(xs,c.header[2]);out={}
 for i in range(max(cuts)+1):
  if i in cuts:
   if s.stack!=[s.one] or any(v<0 for v in s.q):raise ValueError("not an unconditional, history-independent boundary: "+str(i))
   out[i]=s.q[:]
  if i<max(cuts):s.step(i,c.ops[i])
 return out

def epoch_table(c):
 w=collections.defaultdict(list)
 for i,o in enumerate(c.ops):
  if o.measurement is not None:w[o.measurement].append(i)
 return w
def epoch(w,b,i):
 a=w[b];j=bisect.bisect_left(a,i);return (b,a[j-1] if j else -1)
CONST=(-1,-1)
def add(d,k,v):d[k]=d.get(k,0)^v
def original_params(o):
 a,b,t=o.wires
 if o.raw==49:return (1<<a,1<<b,1<<t)
 if o.raw==50:return (1<<a,(1<<b)|(1<<t),(1<<b)|(1<<t))
 raise ValueError(o)
def paid(p):
 u,v,w=p;u&=(1<<Q)-1;v&=(1<<Q)-1
 return int(bool(w and u and v and u!=v))
def allslots(c,regions,extra):
 slots={}
 for a,b in regions:
  for i in range(a,b):
   if c.ops[i].raw in (49,50):slots[(i,0)]=original_params(c.ops[i])
   # Free to generate new intermediate nonlinear directions at measurement boundaries.
   if extra and c.ops[i].raw==80 and (i-a)%3==0:slots[(i,-1)]=(0,0,0)
 return slots
def region_check(c,regions):
 for a,b in regions:
  assert a<b
  for i in range(a,b):
   o=c.ops[i];k=o.raw&127
   assert k in (0,16,17,32,33,34,48,49,50,80),(i,o)
   assert o.condition is None or k in (0,16,32,48),(i,o)
def run_segment(c,a,b,entry,one,writes,params=None,physical=None):
 q=entry[:];ph={}
 def op(i,o):
  k=o.raw&127;w=o.wires
  if k==17:q[w[0]]^=one
  elif k==33:q[w[1]]^=q[w[0]]
  elif k==34:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
  elif k==49:q[w[2]]^=q[w[0]]&q[w[1]]
  elif k==50:
   v=q[w[0]]&(q[w[1]]^q[w[2]]);q[w[1]]^=v;q[w[2]]^=v
  elif k==80:
   add(ph,(o.measurement,i),q[w[0]]);q[w[0]]=0
  elif k in (0,16,32,48):
   f=one
   for j in w:f&=q[j]
   if o.condition is None:add(ph,CONST,f)
   else:
    add(ph,epoch(writes,o.condition&0x7fffffff,i),f)
    if o.condition>>31:add(ph,CONST,f)
  else:raise ValueError((i,o))
 def general(p):
  u,v,w=p;f=combo(u,q,one)&combo(v,q,one)
  for j in bit_indices(w):q[j]^=f
 for i in range(a,b):
  for pos in (-1,0):
   k=(i,pos)
   if physical is not None and k in physical:
    for o in physical[k]:op(i,o)
   elif params is not None and k in params:general(params[k])
   elif pos==0:op(i,c.ops[i])
 return q,ph
def gf_basis(items):
 d={};labs=[]
 for v,lab in items:
  r=v
  while r:
   p=r.bit_length()-1
   if p in d:r^=d[p]
   else:d[p]=r;labs.append((v,lab));break
 return labs

def correction_bank(keys,cuts,states,writes,one,degree):
 # Correction at a boundary whose data is fixed, and only while the exact
 # classical register epoch is live. Every chosen feature is a physical Z/CZ.
 out={}
 if degree==0:return {k:[] for k in keys}
 for k in keys:
  vals=[]
  for t in cuts:
   if k!=CONST and (k[1]<0 or epoch(writes,k[0],t)!=k):continue
   q=states[t]
   vals.append((one,(t,())))
   vals.extend((v,(t,(j,))) for j,v in enumerate(q))
   if degree==2:vals.extend((q[i]&q[j],(t,(i,j))) for i in range(Q) for j in range(i+1,Q))
  out[k]=gf_basis(vals)
 return out

def xors(vs,zero):return functools.reduce(operator.xor,vs,zero)
def synth(c,regions,states,n,writes,slots,degree,seconds,seed,drop):
 one=(1<<n)-1;Z=z3.BitVecVal(0,n);O=z3.BitVecVal(one,n);s=z3.Solver()
 s.set(timeout=max(1000,int(seconds*1000)),random_seed=seed)
 V=lambda x:z3.BitVecVal(x,n)
 def bt(m,j):return z3.Extract(j,j,m)==1
 def lin(m,q):
  return xors((z3.If(bt(m,j),v,Z) for j,v in enumerate(q+[O])),Z)
 def dot0(a,b):return z3.Extract(0,0,xors((z3.Extract(j,j,a)&z3.Extract(j,j,b) for j in range(Q)),z3.BitVecVal(0,1)))==0
 var={};cost=[]
 for (i,pos),p in slots.items():
  tag=str(i)+("_new" if pos<0 else "")
  u=z3.BitVec("u"+tag,Q+1);v=z3.BitVec("v"+tag,Q+1);w=z3.BitVec("w"+tag,Q)
  a=z3.Extract(Q-1,0,u);b=z3.Extract(Q-1,0,v)
  s.add(dot0(a,w),dot0(b,w),z3.ULE(u,v))
  # Zero direction or affine update is free. Both controls and all output
  # directions are unrestricted, including controls changed by earlier gates.
  cost.append(z3.If(z3.And(w!=0,a!=0,b!=0,a!=b),1,0));var[(i,pos)]=(u,v,w)
  if hasattr(s,"set_initial_value"):
   s.set_initial_value(u,z3.BitVecVal(min(p[:2]),Q+1));s.set_initial_value(v,z3.BitVecVal(max(p[:2]),Q+1));s.set_initial_value(w,z3.BitVecVal(p[2],Q))
 s.add(z3.Sum(cost)<=sum(paid(p) for p in slots.values())-drop)
 target={};got={}
 def ap(d,k,x):d[k]=d.get(k,Z)^x
 for a,b in regions:
  out,ph=run_segment(c,a,b,states[a],one,writes)
  assert out==states[b]
  for k,v in ph.items():add(target,k,v)
  q=list(map(V,states[a]))
  for i in range(a,b):
   for pos in (-1,0):
    if (i,pos) in var:
     u,v,w=var[i,pos];p=lin(u,q)&lin(v,q)
     # Materialize each step, avoiding exponentially expanded expressions.
     z=[z3.BitVec("q%d_%s_%d"%(i,"n" if pos<0 else "o",j),n) for j in range(Q)]
     s.add(*(z[j]==q[j]^z3.If(bt(w,j),p,Z) for j in range(Q)));q=z
    elif pos==0:
     o=c.ops[i];k=o.raw&127;w=o.wires
     if k==17:q[w[0]]=q[w[0]]^O
     elif k==33:q[w[1]]=q[w[1]]^q[w[0]]
     elif k==34:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
     elif k==80:ap(got,(o.measurement,i),q[w[0]]);q[w[0]]=Z
     elif k in (0,16,32,48):
      f=O
      for j in w:f=f&q[j]
      if o.condition is None:ap(got,CONST,f)
      else:
       ap(got,epoch(writes,o.condition&0x7fffffff,i),f)
       if o.condition>>31:ap(got,CONST,f)
     else:raise ValueError((i,o))
  s.add(*(q[j]==V(states[b][j]) for j in range(Q)))
 keys=sorted(set(target)|set(got));bank=correction_bank(keys,sorted(states),states,writes,one,degree);corvars={}
 for k in keys:
  labs=bank[k];bs=[z3.Bool("phase_%d_%d_%d"%(k[0],k[1],j)) for j in range(len(labs))]
  # Negative register IDs cannot be in an SMT symbol unquoted, z3 handles this.
  s.add(got.get(k,Z)^xors((z3.If(a,V(v),Z) for a,(v,lab) in zip(bs,labs)),Z)==V(target.get(k,0)))
  corvars[k]=list(zip(bs,labs))
 print(json.dumps(dict(event="solver",rows=n,slots=len(slots),paid_before=sum(map(paid,slots.values())),phase_epochs=len(keys),phase_basis=sum(map(len,bank.values())),timeout_seconds=seconds,seed=seed)),flush=True)
 status=s.check()
 if status!=z3.sat:return str(status),None
 m=s.model();params={k:tuple(m.eval(x,model_completion=True).as_long() for x in v) for k,v in var.items()}
 corr=[(k,t,ws) for k,bs in corvars.items() for x,(_, (t,ws)) in bs if z3.is_true(m.eval(x,model_completion=True))]
 assert sum(map(paid,params.values()))<=sum(map(paid,slots.values()))-drop
 return "sat",(params,corr)

def compile_gate(p):
 """Conjugate generalized reversible rank-one product to one physical CCX,
 or synthesize its affine degeneration using X/CX/SWAP. No extra wire."""
 u,v,w=p;mask=(1<<Q)-1;a,b=u&mask,v&mask;ca,cb=u>>Q,v>>Q
 assert not parity(a&w) and not parity(b&w)
 if not w:return []
 if not a:
  if not ca:return []
  a,ca=b,cb;b,cb=0,1
 elif not b:
  if not cb:return []
 elif a==b:
  if ca!=cb:return []
  b,cb=0,1
 if not a:
  return [Op(17,(j,)) for j in bit_indices(w)] if ca and cb else []
 ctrl=[a]+([b] if b else []);const=[ca]+([cb] if b else [])
 t=(w&-w).bit_length()-1
 rows=ctrl[:];basis={}
 def insert(x):
  while x:
   k=x.bit_length()-1
   if k not in basis:basis[k]=x;return True
   x^=basis[k]
  return False
 for x in rows:assert insert(x)
 for j in range(Q):
  if j!=t:
   x=(1<<j)^(((w>>j)&1)<<t)
   if insert(x):rows.append(x)
 assert len(rows)==Q-1
 rows.append(1<<t);g=[]
 for j in range(Q):
  i=next(i for i in range(j,Q) if rows[i]>>j&1)
  if i!=j:rows[i],rows[j]=rows[j],rows[i];g.append(Op(34,(i,j)))
  for k in range(Q):
   if k!=j and rows[k]>>j&1:rows[k]^=rows[j];g.append(Op(33,(j,k)))
 assert rows==[1<<i for i in range(Q)]
 pre=list(reversed(g))+[Op(17,(j,)) for j,c in enumerate(const) if c]
 mid=Op(49,(0,1,Q-1)) if b else Op(33,(0,Q-1))
 return pre+[mid]+list(reversed(pre))
def physical_model(c,params):
 return {k:([c.ops[k[0]]] if k[1]==0 and p==original_params(c.ops[k[0]]) else compile_gate(p)) for k,p in params.items()}
def check_batch(c,regions,writes,params,corr,xs,physical):
 cuts={t for ab in regions for t in ab}|{t for _,t,_ in corr};st=capture(c,xs,cuts);one=(1<<len(xs))-1;bad=0;delta={}
 for a,b in regions:
  ref,p=run_segment(c,a,b,st[a],one,writes);assert ref==st[b]
  out,g=run_segment(c,a,b,st[a],one,writes,physical=physical)
  for x,y in zip(ref,out):bad|=x^y
  for k,v in p.items():add(delta,k,v)
  for k,v in g.items():add(delta,k,v)
 for k,t,ws in corr:
  f=one
  for j in ws:f&=st[t][j]
  add(delta,k,f)
 for v in delta.values():bad|=v
 return bad
def verify(c,regions,writes,params,corr,physical,batch=131072):
 bad=[];n=0
 for lo in range(1,N+1,batch):
  xs=np.arange(lo,min(lo+batch,N+1),dtype=np.uint32)
  d=check_batch(c,regions,writes,params,corr,xs,physical);n+=d.bit_count()
  if d:
   bad.extend(lo+j for j in itertools.islice(bit_indices(d),128));return bad,n
  print("exact physical batch",int(xs[-1]),"/",N,flush=True)
 return bad,n
def emit(c,params,corr,physical,out):
 ins=collections.defaultdict(list)
 for k,t,ws in corr:
  raw={0:0,1:16,2:32}[len(ws)]
  ins[t].append(Op(raw if k==CONST else raw|128,tuple(ws),None,None if k==CONST else k[0]))
 new=[]
 for i,o in enumerate(c.ops):
  new+=ins[i]+physical.get((i,-1),[])
  new+=physical.get((i,0),[o])
 new+=ins[len(c.ops)]
 before=audit(c)[4];oldops=len(c.ops);c.ops=new;after=audit(c)[4]
 cost=lambda a:sum(a[k] for k in (48,49,50))
 assert cost(after)<cost(before) and after[19]==before[19]
 data=c.to_bytes();assert NativeKMB.parse(data).to_bytes()==data
 out.write_bytes(data);return dict(sha256=hashlib.sha256(data).hexdigest(),parent_ops=oldops,ops=len(new),old_paid=cost(before),new_paid=cost(after),width=Q,all_input_and_all_history_signed_equivalence=True)
def selftest(c):
 rng=random.Random(20261214)
 for i in range(200):
  w=rng.randrange(1,1<<Q);t=(w&-w).bit_length()-1
  def control():
   a=rng.randrange(1<<(Q+1))
   return a^((1<<t) if parity(a&w) else 0)
  u,v=control(),control()
  if i%4==0:v=1<<Q
  if i%5==0:v=u^(1<<Q)
  p=(u,v,w);q=[rng.getrandbits(64) for _ in range(Q)];one=(1<<64)-1
  f=combo(u,q,one)&combo(v,q,one);target=[a^(f if w>>j&1 else 0) for j,a in enumerate(q)]
  ops=compile_gate(p)
  for o in ops:
   k=o.raw;s=o.wires
   if k==17:q[s[0]]^=one
   elif k==33:q[s[1]]^=q[s[0]]
   elif k==34:q[s[0]],q[s[1]]=q[s[1]],q[s[0]]
   elif k==49:q[s[2]]^=q[s[0]]&q[s[1]]
   else:raise AssertionError(o)
  assert q==target and sum(o.raw==49 for o in ops)==paid(p)
 for plan,regions in PLANS.items():
  region_check(c,regions);w=epoch_table(c);xs=np.unique(np.r_[np.arange(1,65),np.random.default_rng(17).integers(1,N+1,64)]).astype(np.uint32)
  slots=allslots(c,regions,True)
  assert not check_batch(c,regions,w,slots,[],xs,physical_model(c,slots))
 print("SELFTEST_PASS compiler:200; all actual parent plans:",list(PLANS),flush=True)
def main():
 p=argparse.ArgumentParser();p.add_argument("--plan",choices=PLANS,default="division-triple");p.add_argument("--seconds",type=int,default=15400);p.add_argument("--sample",type=int,default=160);p.add_argument("--seed",type=int,default=41);p.add_argument("--degree",type=int,choices=[0,1,2],default=1);p.add_argument("--drop",type=int,default=1);p.add_argument("--extra",action="store_true");p.add_argument("--selftest",action="store_true");p.add_argument("--out",default="out");a=p.parse_args()
 c=load()
 if a.selftest:selftest(c);return
 regions=PLANS[a.plan];region_check(c,regions);writes=epoch_table(c);slots=allslots(c,regions,a.extra)
 out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 rec=dict(parent_sha256=SHA,plan=a.plan,regions=regions,arguments=vars(a),status="NO_ACCEPTED_CANDIDATE",attempts=[])
 def save(): (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
 save();end=time.monotonic()+a.seconds
 rng=np.random.default_rng(a.seed);xs=np.unique(np.r_[np.arange(1,65),rng.integers(1,N+1,a.sample),[716,1482,1024,262143,262144,1048575,1048576,N]]).astype(np.uint32)
 # The carry basis is not fixed. Joint endpoint data and per-epoch phase
 # equivalence permit arbitrary changes to intermediate carry values.
 cuts={t for ab in regions for t in ab}
 iteration=0
 while time.monotonic()+3<end:
  t=time.monotonic();st=capture(c,xs,cuts)
  status,row=synth(c,regions,st,len(xs),writes,slots,a.degree,max(1,min(3600,end-time.monotonic())),a.seed+iteration,a.drop)
  r=dict(iteration=iteration,samples=len(xs),status=status,seconds=time.monotonic()-t);rec["attempts"].append(r);save();iteration+=1
  print("solver status",r,flush=True)
  if status=="unsat":rec["status"]="UNSAT_IN_DECLARED_SCAFFOLD";save();break
  if row is None:continue
  params,corr=row;physical=physical_model(c,params)
  r["new_slot_paid"]=sum(map(paid,params.values()));r["old_slot_paid"]=sum(map(paid,slots.values()))
  r["model"]=[(i,pos,*v) for (i,pos),v in params.items()];r["corrections"]=corr;save()
  d=check_batch(c,regions,writes,params,corr,xs,physical);assert not d,"compiler/sample mismatch"
  bad,count=verify(c,regions,writes,params,corr,physical);r["counterexamples"]=bad;r["first_failing_batch_count"]=count;save()
  if bad:
   xs=np.unique(np.r_[xs,bad]).astype(np.uint32);continue
  rec["candidate"]=emit(c,params,corr,physical,out/"candidate.kmb")
  rec["status"]="EXACT_CANDIDATE_PENDING_OFFICIAL";save();break
if __name__=="__main__":main()
