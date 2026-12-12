from cases import *
from unique import canon
def facs(S,t,d):
 G=mat(tuple(S),d);K=basis([rem(G,x&t)for x in S])[1]
 return K[1:]
def diagnose(i):
 V=values(P[i]);U=closure(Y0,V)
 print(i)
 for j in (8,4,1):
  d=deg(U,V[j]);print(len(U),'degree',d,'K',facs(U,V[j],d),'D',cubic(U,V[j])if d==3 else None,flush=True)
  U=closure(U+[V[j]],V)
if __name__=='__main__':
 for i in (25,357,840,842,844,846):diagnose(i)
