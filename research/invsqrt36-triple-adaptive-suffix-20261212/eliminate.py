from core import *
V=[L[k]for k in E]
from itertools import combinations
def fmul(S,d):
 T=[[S[0]]]
 for i in range(1,d+1):T.append(trim([x&y for x in S for y in T[-1]]))
 return T
def chain(S,t,d,depth=0):
 # Heuristic candidates only. Dropping a sign degree with a particular
 # factor is a search preference. Failure would not prove impossibility.
 if depth>0 and count[0]>500:return
 count[0]+=1
 T=fmul(S,d-1)
 M=basis(T[-1])[0];r=rem(M,t)
 if r==0:
  if d<=3:return []
  return chain(S,t,d-1,depth)
 P=basis([rem(M,t&x)for x in S])[1]
 forms=sorted([v for v in span(P) if v],key=lambda v:(v.bit_count(),v))
 if depth<1:print(d,'forms',len(forms),flush=True)
 if d==3:
  for a in forms:
   for b in forms:
    if b<=a:continue
    D=lin(S,a)&lin(S,b)
    m=basis([rem(M,x&D)for x in S])[0];c=solve(m,r)
    if c!=None:return [(a,b,c)]
  return
 for a in forms:
  for b in forms:
   if b<=a or (a^b)<b:continue
   D=lin(S,a)&lin(S,b)
   if solve(basis([rem(M,x&D) for x in T[d-2]])[0],r)==None:continue
   w=chain(S+[D],t,d-1,depth+1)
   if w!=None:return [(a,b)]+w

if __name__=='__main__':
 for T0,v,d in [(V+[B[6]],B[1],6),(V,B[6],5)]:
  count=[0];z=chain(T0,v,d);print(d,z,count)
  assert z==([(8,16),(32,4120),(2241,12408),(1281,28856,128)] if d==6 else [(32,64),(128,1281),(513,5505,2144)])
