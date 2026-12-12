"""Reverse-subspace lower bounds. Original InvSqrt builder Syed Asad Ali.
Usage: python reverse_bound.py ../base/witness.json
The input file's directory must also contain verify.mjs.
"""
from pathlib import Path
from functools import lru_cache,reduce
from itertools import combinations
from operator import xor
from heapq import heappop,heappush
from collections import Counter
import json,sys
p=Path(sys.argv[1]);data=json.loads(p.read_text())
assert len(data)==768 and len({t[1] for t in data})==len({t[2] for t in data})==768
EQS=json.loads(p.with_name('verify.mjs').read_text().split('const eqs=')[1].split(';')[0])
one=(1<<len(data))-1
def pack(i):
 return [one]+[sum((r[i]>>j&1)<<k for k,r in enumerate(data)) for j in range(11)]
X,Y=pack(1),pack(2)
B=X[:11]
assert X[11]==one^X[5] and Y[5]==0 and Y[1]==one^X[1]^X[5] and Y[2]==one^X[1]^X[2]
for j,(a,b,c) in enumerate(EQS):
 pick=lambda s:reduce(xor,(B[i] for i in s),0)
 B.append((pick(a)&pick(b))^pick(c))
 y=[3,4,7,None,9,None,10,None,11,6,8][j]
 if y is not None:assert Y[y]==B[11+j]
Y=Y[:5]+Y[6:]
def add(D,v,c=0):
 while v:
  i=v.bit_length()
  if i not in D:D[i]=v,c;return None
  p,q=D[i];v^=p;c^=q
 return c
def dep(V):
 D={};M=[]
 for i,v in enumerate(V):
  z=add(D,v,1<<i)
  if z!=None:M.append(z)
 return D,M
def mat(V):return dep(V)[0]
def rem(D,v):
 t=0
 while v:
  k=v.bit_length()
  if k in D:v^=D[k][0]
  else:y=1<<(k-1);t^=y;v^=y
 return t
def canon(V):
 D=mat(V)
 o=[]
 for i in sorted(D):o.append(rem({j:D[j] for j in D if j<i},D[i][0]))
 return tuple(o)
def span(V):
 z=[0]
 for v in V:z+=[x^v for x in z]
 return z
def lin(V,z):return reduce(xor,[v for i,v in enumerate(V)if z>>i&1],0)
assert len(mat(Y))==11 and len(mat(Y+B))==len(mat(B))==22

def labels(s):return ['+'.join(str(j)for i,j in enumerate(indices)if z>>i&1)for z in s]
def cap(D,W):
 G={};res=[]
 for i,v in enumerate(W):
  x=rem(D,v);t=add(G,x,1<<i)
  if t!=None:res.append(t)
 return canon(res)
@lru_cache(None)
def degrees(s):
 V=Y+[L[i]for i in s];D={};A=[]
 def generate():
  for n in range(11):
   for ids in combinations(V[1:],n):
    v=one
    for y in ids:v&=y
    add(D,v)
   yield cap(D,Z)
   if len(D)==768:break
 return A,generate()
def extension(s,d):
 A,G=degrees(s)
 while len(A)<=d:
  if A and len(A[-1])==len(Z):return A[-1]
  A.append(next(G))
 return A[d]
@lru_cache(None)
def close(s,d=2):
 while len(s)<len(Z):
  e=extension(s,d)
  if e==s:break
  assert len(e)>len(s)
  s=e
 return s
def choices(s,d):
 C=extension(s,d);D=mat(s)
 return set(span([rem(D,i)for i in C]))-{0}

def prepaid():
 # After activation, generously supply any one quadratic helper per group.
 # Induction over doubled budget q. A group of maximum degree d>3 has
 # expected cost >=(d-3)/2, since >=half of its random signs reach degree d.
 cones=[close((),3)]
 while len(cones[-1])<len(Z):
  q=len(cones)
  raw=canon([v for j,s in enumerate(cones) for v in extension(s,3+q-j)])
  cones.append(close(raw,3))
 print('activated cones in half-paid units',[(len(s)+11,labels(s))for s in cones])
 return cones

def solve(limit,mode):
 # Every amount is represented in units of 2^(-N-1). Along any path
 # the group sizes total at most N independent directions.
 N=len(Z);P=1<<(N+1)
 limit=int(limit*P)
 frontier={};Q=[];n=Counter()
 def submit(s,wt,path):
  if wt>limit:return
  if s in frontier and frontier[s][0]<=wt:return
  frontier[s]=(wt,path);heappush(Q,(wt,s))
 submit(close(()),0,[])
 if mode=='one':
  V=[set(span(c))for c in cones]
  def lower(s):
   return next(i*P//2 for i,v in enumerate(V) if all(x in v for x in s))
  for i,t in enumerate(cones):
   # Free to activate by one paid even before the next measurement.
   submit(t,P+i*P//2,[('activate',labels(t))])
 while Q:
  wt,s=heappop(Q)
  if wt!=frontier[s][0]:continue
  n[wt/P]+=1
  if len(s)==N:
   print(mode,'states popped',sum(n.values()),'bound',wt/P,'reverse path',frontier[s][1],flush=True)
   return wt/P
  # In the one-helper relaxation, entering the active mode is free once
  # a nonzero correction is paid. Before activation, a zero outcome passes
  # through value wt, other outcomes require degree excess plus dv.
  dv=lower(s) if mode=='one' else wt
  assert dv<=wt<=dv+P
  c={0:0}
  # A direction of cost j alone already needs (wt + dv + j*P)/2.
  for j in range(1,(2*limit-wt-dv)//P+1):
   if len(c)==2**(N-len(s)):break
   for z in choices(s,j+2):c.setdefault(z,j)
  def step(A,start):
   for v in seq:
    if v<=start:continue
    W=[v^e for e in A]
    # Use the least representative in each coset. Avoid the dependent case.
    if min(W)<v:continue
    T=A+W
    num=wt+dv*(len(T)-1)+P*sum(c[e]for e in T)
    assert num%len(T)==0
    fee=num//len(T)
    if fee>limit:continue
    t=close(canon(s+tuple(T)))
    submit(t,fee,frontier[s][1]+[(fee/P,labels(canon(T)))])
    if mode!='individual':step(T,v)
  seq=sorted(set(c)-{0});step([0],0)
 raise AssertionError('budget too low')

if __name__=="__main__":
 for indices,expected in [
  ([1,3,4,6,7,8,9,10,14,16,18],(2.5,2.5,2.25)),
  ([1,3,4,6,7,9,14,16,18],(3.5,3.25,2.4375)),
  ([4,6,7,14,16,18],(5.5,4.875,3.0))]:
  Z=[B[i]for i in indices];L=span(Z)
  assert len(mat(Y+Z))==11+len(indices)
  degrees.cache_clear();close.cache_clear()
  print('directions',indices,'free',labels(close(())))
  cones=prepaid()
  for mode,cutoff in zip(['one','group','individual'],expected[::-1]):
   val=solve(cutoff,mode)
   assert val==cutoff
