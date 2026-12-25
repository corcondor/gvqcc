from inner import *
import json
from h129_obstruction import close
def data(k,h):
 C=json.load(open(f'high/release/b{k}_h{h}.json'))
 U=[M]+addresses+[word(k)[i]^word(k)[i-1]for i in range(6,35,7)]
 P=[(int(a,16),int(b,16))for a,b in C['prepare']]
 for a,b in P:U.append(apply(U,a)&apply(U,b))
 O=[(int(a,16),int(b,16)) for a,b,c in C['outputs']]
 return U,P,O
def examine(k,h):
 U,P,O=data(k,h);d=len(U)
 F=[1<<i for i in range(17)]
 A=[x for g in O for x in g]+F
 print(k,h,len(U),rank(A),flush=True)
 for j in range(17,d):
  if any((a|b)>>j&1 for a,b in P):continue
  OL=[(a,b)for a,b in O if (a|b)>>j&1]
  R=F+[x for g in OL for x in g]
  n=rank(R)
  print(j,len(OL),n,n+29,rank(R+list(P[j-17])),(rank(R+list(P[j-17])+[1<<j])),flush=True)
if __name__=='__main__':
 for k in (5,1,7,11):
  examine(k,128)
  if k!=5:examine(k,127)
