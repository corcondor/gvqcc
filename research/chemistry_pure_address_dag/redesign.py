#!/usr/bin/env python3
"""Recompile pure-address product DAG; no target word used as control, no host dispatch."""
import argparse,json,random,shutil
from pathlib import Path
import numpy as np
from gvqcc_e0_e1 import NativeKMB,Op

def bits(x):
 while x:
  y=x&-x;yield y.bit_length()-1;x^=y
class Basis:
 def __init__(self):self.d={};self.v=[]
 def red(self,x):
  c=0
  for i in sorted(self.d,reverse=True):
   if x>>i&1:r,m=self.d[i];x^=r;c^=m
  return x,c
 def add(self,x):
  r,c=self.red(x)
  if not r:return c,False
  i=len(self.v);self.v.append(x);self.d[r.bit_length()-1]=(r,c^(1<<i));return 1<<i,True
 def rep(self,x):
  r,c=self.red(x);assert not r;return c

def extract(p,W,k):
 n=len(W);M=(1<<n)-1;pack=lambda x:int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
 addr=[pack((np.arange(n)>>i)&1)for i in range(11)];old=W[:,5*(k-1):5*k] if k else np.zeros((n,5),np.int64);new=W[:,5*k:5*k+5]
 a=[pack((old[:,j]>>i)&1)for j in range(5)for i in range(7)];z=[pack((new[:,j]>>i)&1)for j in range(5)for i in range(7)];s=addr+a+[0]*82
 b=Basis();b.add(M)
 for v in addr:assert b.add(v)[1]
 node={}
 if k:
  for j,(u,v) in enumerate([(0,1),(0,2),(1,2),(0,3),(1,3)]):
   val=addr[u]&addr[v];assert val==a[7*j+5]^a[7*j+6];idx=len(b.v);assert b.add(val)[1];node[idx]=(1<<(u+1),1<<(v+1))
 var=[0]*11+[1<<(6*j+min(i,5) if k else 7*j+i)for j in range(5)for i in range(7)]+[0]*82
 c=NativeKMB.read(p/f'angle_k_{k}.kmb')
 for o in c.ops:
  q=o.wires
  if o.raw==17:s[q[0]]^=M
  elif o.raw==33:s[q[1]]^=s[q[0]];var[q[1]]^=var[q[0]]
  elif o.raw==34:
   for v in (s,var):v[q[0]],v[q[1]]=v[q[1]],v[q[0]]
  elif o.raw==49:
   x,y,t=q;assert not(var[x] or var[y]);u,v=b.rep(s[x]),b.rep(s[y]);product=s[x]&s[y];idx=len(b.v);co,ind=b.add(product)
   if ind:node[idx]=(u,v)
   s[t]^=product
  elif o.raw==80:s[q[0]]=var[q[0]]=0
 assert s[:11]==addr and s[11:46]==z and not any(s[46:])
 delta=[b.rep(x^y)for x,y in zip(a,z)];output={j:sum(((v>>j)&1)<<i for i,v in enumerate(delta)) for j in range(len(b.v))}
 need=set();stack=[j for j in node if output[j]]
 while stack:
  j=stack.pop()
  if j in need:continue
  need.add(j);stack.extend(x for x in bits(node[j][0]|node[j][1]) if x in node)
 node={j:node[j] for j in sorted(need)}
 return c,node,output,len(b.v),n

def schedule(node,trials,seed):
 deps={j:set(bits(u|v))&node.keys()for j,(u,v)in node.items()};children={j:set()for j in node}
 for j,ds in deps.items():
  for d in ds:children[d].add(j)
 cached={j for j in node if children[j]};rng=random.Random(seed);best=None
 ancestor={}
 for j in node:ancestor[j]=deps[j]|set().union(*(ancestor[d]for d in deps[j])) if deps[j] else set()
 for it in range(trials):
  remaining={j:len(children[j])for j in node};computed=set();live=set();seq=[];peak=0
  def clear(j):
   if j in live and remaining[j]==0:
    live.remove(j);seq.append(('free',j))
    for d in deps[j]:remaining[d]-=1;clear(d)
  def emit(j):
   nonlocal peak
   if j in computed:return
   ds=sorted(deps[j],key=lambda x:(-len(children[x]),x)if it==0 else (rng.random(),x))
   for d in ds:emit(d)
   computed.add(j);seq.append(('make',j))
   if j in cached:live.add(j);peak=max(peak,len(live))
   else:
    for d in deps[j]:remaining[d]-=1;clear(d)
  sinks=[j for j in node if not children[j]]
  if it==0:sinks.sort()
  elif it%3==1:rng.shuffle(sinks)
  else:
   rng.shuffle(sinks);sinks.sort(key=lambda j: min(ancestor[j],default=j) if it%3==2 else max(ancestor[j],default=j))
  for j in sinks:emit(j)
  assert len(computed)==len(node) and not live and not any(remaining.values())
  if best is None or peak<best[0]:best=(peak,seq,it)
 return best,cached

def compile_ops(node,output,sched,cached):
 ops=[];wire={i:i-1 for i in range(1,12)};free=[];nextwire=46;peak=46
 def emit(op,*q,cond=None,meas=None):ops.append(Op(op,tuple(q),measurement=meas,condition=cond))
 def addform(mask,pivot):
  for j in bits(mask>>1):
   q=wire[j+1]
   if q!=pivot:emit(33,q,pivot)
  if mask&1:emit(17,pivot)
 def product(u,v,target=None,condition=None):
  a,b=u&~1,v&~1;assert a and b and a!=b
  if not a&~b:u,v=v,u;a,b=b,a
  p=next(bits(a&~b));q=next(bits(b));pw,qw=wire[p],wire[q]
  addform(u,pw);addform(v,qw)
  if condition is None:emit(49,pw,qw,target)
  else:emit(160,pw,qw,cond=condition)
  addform(v,qw);addform(u,pw)
 def fanout(t,mask):
  for i in bits(mask):emit(33,t,11+i)
 for i in bits(output.get(0,0)):emit(17,11+i)
 for j in range(1,12):fanout(wire[j],output.get(j,0))
 for act,j in sched:
  u,v=node[j];o=output[j]
  if act=='make':
   if j in cached:
    if free:t=free.pop()
    else:t=nextwire;nextwire+=1;peak=max(peak,nextwire)
    product(u,v,t);wire[j]=t;fanout(t,o)
   else:
    assert o;t=11+next(bits(o));tail=o^(1<<(t-11));fanout(t,tail);product(u,v,t);fanout(t,tail)
  else:
   t=wire.pop(j);emit(80,t,meas=0);product(u,v,condition=0);free.append(t)
 assert set(wire)==set(range(1,12))
 return ops,peak

def main():
 ap=argparse.ArgumentParser();ap.add_argument('parent',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--trials',type=int,default=1000);ap.add_argument('--banks',type=int,nargs='*',default=list(range(15)));a=ap.parse_args();a.out.mkdir(exist_ok=True,parents=True);W=np.load(a.parent/'submission.npz')['angle_words'];shutil.copy2(a.parent/'submission.npz',a.out/'submission.npz');rows=[]
 for k in a.banks:
  c,node,output,rank,n=extract(a.parent,W,k);old=c.stats();best,cached=schedule(node,a.trials,99117+k);ops,peak=compile_ops(node,output,best[1],cached);assert peak==46+best[0];c.ops=ops;h=list(c.header);h[1]=peak;c.header=tuple(h);f=a.out/f'angle_k_{k}.kmb';f.write_bytes(c.to_bytes());s=NativeKMB.read(f).stats();row=dict(bank=k,parent=old,candidate=s,required_products=len(node),cached=len(cached),original_dictionary_rank=rank,schedule_trials=a.trials,best_trial=best[2],addresses=n);rows.append(row);print(row,flush=True)
 (a.out/'build_receipt.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
