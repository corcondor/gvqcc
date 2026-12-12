from native_kmb import *
from inv_guard import audit
from carry_dp_base import solve
from block37 import simulate
from fractions import Fraction
from collections import defaultdict
import contextlib,io,json,sys
from pathlib import Path

class Emitter:
 def __init__(self,A,D,c,scratch,oldbits,bstart,plan,initial_flip=False):
  self.A=A;self.D=D;self.c=c;self.free=scratch;self.oldbits=oldbits;self.b=bstart;self.ops=[];self.plan=plan;self.flip=initial_flip
 def g(self,k,*w,cond=None,measurement=None):self.ops.append(Op(k+(128 if cond is not None else 0),w,measurement,cond))
 def cx(self,a,b):self.g(33,a,b)
 def x(self,a):self.g(17,a)
 def z(self,a,cond=None):self.g(16,a,cond=cond)
 def hmr(self,a):
  b=self.b;self.b+=1;self.g(80,a,measurement=b);return b
 def push(self,b,neg=False):self.g(1,cond=b|(0x80000000 if neg else 0))
 def pop(self):self.g(1)
 def prev(self,i,live):return self.c if i==0 else live[i-1]
 def frame(self,i,live):
  a,b,c=self.A[i],self.D[i],self.prev(i,live);self.cx(a,b);self.cx(c,a);return a,b,c
 def unframe(self,a,b,c):self.cx(c,a);self.cx(a,b)
 def pay(self,R,live):
  for i in range(len(self.A)):
   if not R>>i&1:continue
   if i in live:self.z(live[i]);continue
   a,b,c=self.frame(i,live);self.g(32,a,b);self.unframe(a,b,c);self.z(c)
 def rec(self,h,z,live):
  states,pol,root,ep,norm=self.plan;p,S,R=states[z];assert S==sum(1<<i for i in live);action=pol[h][z];n=len(self.A)
  if action[0]=='done':assert not live;return
  if action[0]=='m':
   _,i,z0,z1=action;new=live.copy();m=self.hmr(new.pop(i))
   for bit,zz in enumerate([z0,z1]):
    self.push(m,not bit);r=R^((1<<i) if bit else 0);self.pay(r^states[zz][2],new);self.rec(h,zz,new);self.pop()
   return
  _,i,zz=action
  if i==n:
   c=live[n-1];b,t=self.D[-2:];self.x(c);self.x(b);self.g(49,c,b,t);self.x(b);self.x(c);self.cx(c,t);self.rec(h-1,zz,live);return
  new=live.copy();t=next(v for v in self.free if v not in live.values());a,b,c=self.frame(i,live);self.g(49,a,b,t);self.unframe(a,b,c);self.cx(c,t);new[i]=t
  self.pay(R^states[zz][2],new)
  if i==p:
   self.z(t,self.oldbits[i]);b=self.D[i+1]
   if i+1==n:self.x(b)
   else:self.cx(self.A[i+1],b)
   self.cx(t,b)
  self.rec(h-1,zz,new)
 def build(self,H):
  # Merge exclusive histories at the same DP state, using canonical physical carry assignments.
  states,pol,root,ep,norm=self.plan;n=len(self.A)
  def mapping(z):
   S=states[z][1];return dict(zip([i for i in range(n) if S>>i&1],self.free))
  def successors(h,z):
   a=pol[h][z]
   if a[0]=='done':return []
   if a[0]=='m':return [(h,a[2]),(h,a[3])]
   return [(h-1,a[2])]
  seen=set();todo=[(H,root)]
  while todo:
   u=todo.pop()
   if u in seen:continue
   seen.add(u);todo.extend(successors(*u))
  # Compute edges lower h, measurement edges at equal h lower population.
  order=sorted(seen,key=lambda t:(-t[0],-states[t[1]][1].bit_count(),t[1]));flags={}
  for u in order:
   flags[u]=self.b;self.b+=1;self.g(64,measurement=flags[u])
  self.g(65,measurement=flags[H,root]);self.cx(self.A[0],self.D[0]);self.cx(self.c,self.D[0])
  def transition(h,z,live):
   # Inactive scratch is zero. Permute the slots using only SWAPs.
   target=mapping(z);where=live.copy()
   for i,t in target.items():
    v=where[i]
    if v==t:continue
    other=next((j for j,w in where.items() if w==t),None)
    self.g(34,v,t);where[i]=t
    if other is not None:where[other]=v
   assert where==target
   self.g(65,measurement=flags[h,z])
  for h,z in order:
   p,S,R=states[z];action=pol[h][z];live=mapping(z)
   if action[0]=='done':assert not live;continue
   self.push(flags[h,z])
   if action[0]=='m':
    _,i,z0,z1=action;new=live.copy();m=self.hmr(new.pop(i))
    for bit,zz in enumerate([z0,z1]):
     self.push(m,not bit);r=R^((1<<i) if bit else 0);self.pay(r^states[zz][2],new);transition(h,zz,new);self.pop()
   else:
    _,i,zz=action
    if i==n:
     c=live[n-1];b,t=self.D[-2:];self.x(c);self.x(b);self.g(49,c,b,t);self.x(b);self.x(c);self.cx(c,t);transition(h-1,zz,live)
    else:
     new=live.copy();t=next(v for v in self.free if v not in live.values());a,b,c=self.frame(i,live);self.g(49,a,b,t);self.unframe(a,b,c);self.cx(c,t);new[i]=t
     self.pay(R^states[zz][2],new)
     if i==p:
      self.z(t,self.oldbits[i]);b=self.D[i+1]
      if i+1==n:self.x(b)
      else:self.cx(self.A[i+1],b)
      self.cx(t,b)
     transition(h-1,zz,new)
   self.pop()
  if self.flip:self.x(self.c)
  return self.ops,self.b

def dead_writes(k,lo,hi,G):
 # Conservative: every changed classical value must be overwritten unconditionally before any read.
 ws={o.measurement for o in k.ops[lo:hi] if o.measurement is not None}
 for i in range(hi,len(k.ops)):
  o=k.ops[i];c=o.raw&127
  if o.condition is not None and o.condition&0x7fffffff in ws:return False,(i,o,'read')
  if c==66 and o.measurement in ws:return False,(i,o,'toggle')
  if c in (64,65,80) and G[i]==1:ws.discard(o.measurement)
  if not ws:break
 return True,len(ws)

def prove(k,B,G,coins,lo,hi,rr,free,oldbits,external):
 # Compare full local Boolean maps and phase polynomial for arbitrary initial quantum values (except clean workspace) and all independent HMR outcomes.
 head=list(k.header);head[1]=max(head[1],max(free)+1);head[2]=max(head[2],max((o.measurement or 0) for o in rr)+1)
 kp=NativeKMB(k.prefix16,tuple(head),k.sections,k.ops)
 with contextlib.redirect_stdout(io.StringIO()):q0,p0,_,_=simulate(kp,B,G,lo,hi,set(free),coins)
 b=external.copy();gg=[];cc={};stk=[1]
 for i,o in enumerate(rr):
  c=o.raw&127;co=o.condition;v=1 if co is None else b[co&0x7fffffff];v=B.NOT(v) if co is not None and co>>31 else v;g=B.AND(stk[-1],v);gg.append(g)
  if c==1:
   if co is None:stk.pop()
   else:stk.append(g)
  elif c==80:cc[i]=B.fresh();b[o.measurement]=B.mux(g,cc[i],b.get(o.measurement,0))
  elif c in (64,65):b[o.measurement]=B.mux(g,c-64,b.get(o.measurement,0))
 assert len(stk)==1
 kc=NativeKMB(k.prefix16,tuple(head),k.sections,rr)
 with contextlib.redirect_stdout(io.StringIO()):q1,p1,_,_=simulate(kc,B,gg,0,len(rr),set(free),cc)
 return q0==q1,p0==p1,sum(B.prob(g) for o,g in zip(rr,gg) if o.raw&127 in (48,49,50)),sum(B.prob(g) for o,g in zip(rr,gg) if o.raw&127==80)

def main(src,dst=None):
 k=NativeKMB.read(src);B,G,d,dead,p=audit(k);coins={i:B.node(v,0,1) for v,i in enumerate(i for i,o in enumerate(k.ops) if o.raw&127==80 and G[i])};H=18
 plan=solve(7,4,H);patch=[];fresh=k.header[2]+1;rows=[]
 chain=[24,29,25,31]+list(range(15))+[23,26,30,35];A=list(range(15,22));free=[22,27,34,35]
 for z in range(13):
  if z==0:lo,hi=12974,13466;c=5;D=chain[:9];oldbits=list(range(438,445));flip=False
  else:lo=13523+(z-1)*587;hi=14050+(z-1)*587;c=chain[z-1];D=chain[z:z+9];oldbits=list(range(438-z*7,445-z*7));flip=True
  # Recover actual physical output order from source, including wrapped end of the bank.
  lo-=103;hi-=103;srcops=k.ops[lo:hi]
  D=[next(o.wires[1] for o in srcops if o.raw&127==49 and o.wires[0]==a) for a in A]
  terminal=next(o for o in srcops if o.raw&127==49 and o.wires[0] in free and o.wires[1] not in A+D and o.wires[2] not in free)
  D+=list(terminal.wires[1:]);c=next(o.wires[0] for o in srcops[:10] if o.raw==33 and o.wires[1]==D[0] and o.wires[0]!=A[0])
  if len(set(A+D+[c]+free))!=len(A+D+[c]+free):print('REJECT alias',z,A,D,c);continue
  safe,why=dead_writes(k,lo,hi,G)
  if not safe:print('REJECT classical',z,why,flush=True);continue
  # Read external classical conditions from matching first phase taps in original block.
  ext={}
  for o,g in zip(k.ops[lo:hi],G[lo:hi]):
   if o.raw==144 and o.condition in oldbits and o.condition not in ext:ext[o.condition]=g
  for bit in oldbits:
   if bit in ext:continue
   for i in range(lo-1,-1,-1):
    o=k.ops[i]
    if o.raw&127==80 and o.measurement==bit and G[i]==1:
     ext[bit]=coins[i];break
  if len(ext)!=7:print('REJECT external',z,ext,flush=True);continue
  e=Emitter(A,D,c,free,oldbits,fresh,plan,flip);rr,new=e.build(H)
  try:qq,ph,paid,hmr=prove(k,B,G,coins,lo,hi,rr,free,oldbits,ext)
  except Exception as ex:print('REJECT exception',z,repr(ex),flush=True);continue
  old=sum(B.prob(G[i]) for i in range(lo,hi) if k.ops[i].raw&127 in (48,49,50));r=dict(z=z,lo=lo,hi=hi,old=old,new=paid,value_equal=qq,phase_equal=ph,old_hmr=sum(B.prob(G[i]) for i in range(lo,hi) if k.ops[i].raw&127==80),new_hmr=hmr,new_ops=len(rr),old_ops=hi-lo);rows.append(r);print(r,flush=True)
  if qq and ph and paid<old:patch.append((lo,hi,rr));fresh=new
 assert len(patch)==13;return k,patch,fresh
