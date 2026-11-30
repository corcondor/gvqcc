#!/usr/bin/env python3
"""Output-kernel lifting: free right factor, joint deletion of 3/4 terminal atoms.
Exact on the two reachable endpoints; not an arbitrary-target certificate.
Run from the directory of the original core.py with phase_bridge_final/ present.
"""
import sys, json, random, time, itertools, hashlib
from pathlib import Path
from chart_extra import run
from core import Basis, lin, FULL, NativeKMB, Op, P
from transport_linalg import frame

def bits(x):
 while x:
  a=x&-x;yield a.bit_length()-1;x^=a

def kernel(a,E,U,nbase):
 # ker of multiplication modulo the entire old product span; track both
 # quotient coordinates and the actual affine right factor.
 K={};Q=Basis();qs=[];rs=[]
 for j,b in enumerate(E.v):
  z,co=U.proj(a&b);co>>=nbase;rhs=1<<j
  while z:
   h=z.bit_length()-1
   if h not in K:K[h]=(z,co,rhs);break
   x,y,w=K[h];z^=x;co^=y;rhs^=w
  else:
   if Q.add(co):qs.append(co);rs.append(rhs)
 return qs,rs

def groups(labels):
 d={z:i for i,z in enumerate(labels)};assert len(d)==len(labels) and all(labels)
 triples=[];pairs={};quads=[]
 for j in range(len(labels)):
  for i in range(j):
   z=labels[i]^labels[j]
   if (k:=d.get(z,-1))>j:triples.append((i,j,k))
   for l,m in pairs.get(z,[]):
    if len({i,j,l,m})==4:quads.append(tuple(sorted((i,j,l,m))))
   pairs.setdefault(z,[]).append((i,j))
 return triples,sorted(set(quads))

def solve_group(ids,kernels):
 # For distinct nonzero labels and a minimal XOR-zero subset of size 3/4,
 # projected target row space is precisely the even parity hyperplane.
 d=len(ids);B=Basis();out=[]
 for a,qs,rs in kernels:
  local=Basis();pc=[];rc=[]
  for q,r in zip(qs,rs):
   z=sum(((q>>i)&1)<<j for j,i in enumerate(ids))
   if local.add(z):pc.append(z);rc.append(r)
  odd=next((j for j,z in enumerate(pc)if z.bit_count()%2),None)
  for j,z in enumerate(pc):
   if j==odd:continue
   r=rc[j]
   if z.bit_count()%2:z^=pc[odd];r^=rc[odd]
   if B.add(z):out.append((a,r,z))
   if len(B)==d-1:return out
 return None

def compile_tail(entry,exit,E,atoms):
 C=Basis(E.v);want=[x for x in exit if C.add(x)];assert len(C)==129
 B=Basis([FULL]+entry);U=Basis(B.v);ind=[]
 for a,b in atoms:
  if U.add(a&b):ind.append((a,b))
 assert all(not U.red(x)for x in exit)
 out=[0]*len(ind);init=[];base=len(B)
 for j,w in enumerate(want):
  z,co=U.proj(w);assert not z
  init.append(lin(B.v,co&((1<<base)-1)))
  for i in bits(co>>base):out[i]|=1<<j
 assert len(Basis(E.v+init))==129
 start=E.v[1:]+init;target=E.v[1:]+want
 ops=[Op(o,q)for o,q,_,_ in frame(entry,start,FULL)];s=start[:];d=len(E)-1
 def emit(op,*q):
  ops.append(Op(op,tuple(q)))
  if op==17:s[q[0]]^=FULL
  elif op==33:s[q[1]]^=s[q[0]]
  elif op==49:s[q[2]]^=s[q[0]]&s[q[1]]
 def form(mask,pivot):
  for j in bits(mask>>1):
   if j!=pivot:emit(33,j,pivot)
  if mask&1:emit(17,pivot)
 for (a,b),z in zip(ind,out):
  if not z:continue
  ra,u=E.proj(a);rb,v=E.proj(b);assert not (ra or rb)
  aa,bb=u>>1,v>>1
  if not aa&~bb:u,v=v,u;aa,bb=bb,aa
  assert aa&~bb and bb
  p=next(bits(aa&~bb));q=next(bits(bb));js=[d+i for i in bits(z)];t=js[0]
  for j in js[1:]:emit(33,t,j)
  form(u,p);form(v,q);emit(49,p,q,t);form(v,q);form(u,p)
  for j in js[1:]:emit(33,t,j)
 assert s==target
 return ops+[Op(o,q)for o,q,_,_ in frame(target,exit,FULL)]

def main(k,extra,outdir):
 t=time.monotonic();c,cut,end,entry,gates,exit,ds,D,I,cb,terms,cand,E,ext,s,ov=run(k);old=len(gates);B=Basis([FULL]+entry);U=Basis(B.v+[p for _,a,b,p in gates]);assert len(U)==len(B)+old
 labels=[ds[j]for j in range(old)];triples,quads=groups(labels)
 ls=list(dict.fromkeys(v for _,a,b,_ in gates for v in (a,b,a^b)));rng=random.Random(61201+k);lefts=ls+E.v[1:]
 for j in range(extra):
  if j%3==0:a=lin(E.v,sum(1<<i for i in rng.sample(range(1,len(E)),rng.choice((2,3,4)))))
  elif j%3==1:a=rng.choice(ls)^rng.choice(ls)
  else:a=lin(E.v,rng.getrandbits(len(E)))
  lefts.append(a)
 seen=set();kernels=[];multi=0;maxrank=0;tested=0
 for a in lefts:
  if a>>(FULL.bit_length()-1)&1:a^=FULL
  if not a or a in seen:continue
  seen.add(a);qs,rs=kernel(a,E,U,len(B));tested+=1
  if qs:kernels.append((a,qs,rs));multi+=sum(q.bit_count()>1 for q in qs);maxrank=max(maxrank,len(qs))
 win=None;group_count=0
 for ids in triples+quads:
  group_count+=1;rep=solve_group(ids,kernels)
  if not rep:continue
  atoms=[(a,b)for i,(_,a,b,p) in enumerate(gates)if i not in ids]+[(a,lin(E.v,r))for a,r,z in rep]
  tail=compile_tail(entry,exit,E,atoms);paid=sum(o.raw==49 for o in tail)
  if paid>=old:continue
  c.ops=c.ops[:cut]+tail+c.ops[end:];p=outdir/f'angle_k_{k}.kmb';p.write_bytes(c.to_bytes());win=dict(ids=ids,old_tail_paid=old,new_tail_paid=paid,old_tail_ops=end-cut,new_tail_ops=len(tail),stats=NativeKMB.read(p).stats(),sha256=hashlib.sha256(p.read_bytes()).hexdigest());break
 r=dict(bank=k,old_tail_paid=old,stable_rank=len(E),old_factor_rank=len(I),entry_rank=len(B),product_rank=len(U)-len(B),output_rank=len(D),tested_lefts=tested,nonzero_left_kernels=len(kernels),multi_product_kernel_generators=multi,max_kernel_rank=maxrank,triples=len(triples),quadruples=len(quads),groups_tested=group_count,win=win,seconds=round(time.monotonic()-t,3),parent_sha256=hashlib.sha256((P/f'angle_k_{k}.kmb').read_bytes()).hexdigest());print(json.dumps(r),flush=True);return r
if __name__=='__main__':
 out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True);rows=[]
 for k in map(int,sys.argv[3:]):
  rows.append(main(k,int(sys.argv[2]),out));(out/'receipt.json').write_text(json.dumps(rows,indent=2)+'\n')
