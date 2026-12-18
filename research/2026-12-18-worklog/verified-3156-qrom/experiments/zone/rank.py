from state import *
from itertools import combinations
def basis(lst):
 b={}
 for i,v in enumerate(lst):
  m=1<<i
  while v:
   k=v.bit_length()
   if k not in b:b[k]=v,m;break
   w,n=b[k];v^=w;m^=n
 return b
def red(b,v):
 m=r=0
 while v:
  k=v.bit_length()
  if k not in b:
   w=1<<(k-1);v^=w;r^=w
  else:w,n=b[k];v^=w;m^=n
 return r,m
def span(seq):
 vals=[0]
 for v in seq:vals+=[x^v for x in vals]
 return vals
def quads(X):
 return X+[x&y for x,y in combinations(X,2)]
def direct(b,t):
 m=0
 while t:
  k=t.bit_length()
  if k not in b:return t,0
  a,r=b[k];t^=a;m^=r
 return 0,m
