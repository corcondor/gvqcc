from tracehead import *
from collections import Counter
def null(xs):
 b={};out=[]
 for i,x in enumerate(xs):
  a,c=red(b,x,1<<i)
  if a:b[a.bit_length()-1]=a,c
  else:out.append(c)
 return out
def local(k):
 A,D,S=trace(k);l,g,cut,e=run("new",k,-1);H=D[:11]+[D[j]^D[j-1] for j in [17,24,31,38,45]]+D[46:]
 B=basis(H)
 U=[red(B,x)[1] for _,_,a,b in g for x in [a,b]]
 return A,D,S,l,g,H,B,U
def quotient(b,x):
 # Canonical linear projection, including lower pivots after a free bit.
 for i in sorted(b,reverse=True):
  if x>>i&1:x^=b[i][0]
 return x
