from rowcode import *
import sys
def all_atoms(st,extra_cols=()):
 meta,R,G,U=st
 lo=meta['ordinary']
 S=basis(s for a,b,s in G)
 D=[]
 for a,b,s in G:
  D+= [tensor(parityrow(x,lo),s) for x in [b,a]]
 D.extend(extra_cols)
 B,_=maketable(D)
 def proj(x):
  for j in sorted(B,reverse=True):
   if (x>>j)&1:x^=B[j][0]
  return x
 P=[[proj(tensor(1<<j,s)) for s in S]for j in range(len(lo)-1)]
 w=[0]*len(S)
 def comb(x,v):
  t=0
  for i in bits(v):t^=x[i]
  return t
 A={}
 for i in range(1,1<<len(P)):
  j=(i&-i).bit_length()-1
  w=[x^y for x,y in zip(w,P[j])]
  l=i^(i>>1)
  q,K=maketable(w)
  for u in range(1,1<<len(K)):
   s=comb(S,comb(K,u));A.setdefault(s,[]).append(l)
 return D,A
if __name__=='__main__':
 w,T=data('cbopt')
 for k,st in enumerate(T):
  if len(st[0]['ordinary'])<2:continue
  D,A=all_atoms(st)
  print(k,len(D),len(basis(D)),len(A),Counter(len(v)for v in A.values()),len(set(A)-set(s for a,b,s in st[2])),flush=True)
