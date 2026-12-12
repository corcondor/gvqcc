"""No fixed intermediate permutations. Exact 3-product reachability inside B.
Use the span of all products so far without paying width or phase costs.
"""
from full import *
import ast
from functools import cache
def geometry(k):
 t,I,Q,C=cuts();q,D=data(t,I,Q,C,k)
 X=[0]*3;Y=[0]*3
 for j,(x,y) in enumerate(D):
  # quotient by per-class constants, rank 2 except class 0
  M=basis([C[j]]+list(x))[0]
  assert len(M)<=3
  for vals,L in [(x,X),(y,Y)]:
   for i,v in enumerate(vals):L[i]|=(solve(M,v)>>1)<<(j*2)
 return canon(X),canon(X+Y)
def search(X,T,W):
 assert len(X)==2 and len(T)==4
 H=[sum(3<<(2*j)for j in inds(v))for v in span(W)if v]
 def extensions(F,L):
  M=basis(F)[0];P=basis(L)[0]
  seen=set()
  for v in span(F)[1:]:
   for h in H:
    y=rem(M,v&h)
    if not y or y in seen or rem(P,y):continue
    seen.add(y);yield canon(F+(y,))
 # one outside product allowed. Saturate T first to absorb early updates.
 F=X
 while len(F)<len(T):
  Y=next(extensions(F,T),None)
  if not Y:break
  F=Y
 if len(F)==len(T):return True,0
 m=basis(F)[0];S=set()
 for h in H:
  for z in span(F):S.add(rem(m,z&h))
 S.discard(0)
 for a in S:
  L=canon(T+(a,))
  # Distinct lifts modulo F matter. Each is realizable with affine moves.
  G=canon(F+(a,))
  while len(G)<len(L):
   Y=next(extensions(G,L),None)
   if not Y:break
   G=Y
  if len(G)==len(L):return True,len(S)
 return False,len(S)
if __name__=='__main__':
 from collections import Counter
 for k in [2,3]:
  X,T=geometry(k);score=Counter()
  for line in open('shortlist.log'):
   if not line.startswith('B '):continue
   W=ast.literal_eval(line[line.index('('):line.index(')')+1])
   ok,n=search(X,T,W);score[ok]+=1
   print(k,line.split()[2],W,ok,n,flush=True)
  print('lane',k,score,flush=True)
