"""Necessary linear relaxation for Q of degree at most two in V."""
from itertools import combinations
from functools import reduce
from operator import and_
M=0xcff0fcf0ff0f0ffffff0ffffff0f0f00
r,y,p,s,a,C,D=[sum(1<<i for i in range(128) if i>>j&1)&M for j in range(7)]
A=a&(M^p^s)
c=C^A^M;d=D^A^M
B=(M^r^A)&(M^s^A)
h=((r^s^d)&(c^d))^d
F=(y&(M^A^B^h))^(B&h)
X=[r,y,p,s,a,c,d]
V=X+[A]
def space(degree):
 return [reduce(and_,u,M)for i in range(degree+1)for u in combinations(V,i)]
def contains(cols,t):
 B={}
 for v in cols:
  while v and v.bit_length() in B:v^=B[v.bit_length()]
  if v:B[v.bit_length()]=v
 while t and t.bit_length() in B:t^=B[t.bit_length()]
 return not t
L=[0]
for x in X+[M]:L+=[u^x for u in L]
Q=space(2)
T=space(3)
assert not contains(T,F)
n=sum(contains(Q+[u&y for u in T],F) for y in L)
assert n==0
print('low-degree selectors',len(L),'surviving',n)
