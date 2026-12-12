from stages import *
def planes(S,w,d):
 K=facs(S,w,d)
 Z=sorted(span(K)[1:])
 for i,a in enumerate(Z):
  for b in Z[i+1:]:
   if a^b<b:continue
   yield a,b,lin(S,a)&lin(S,b)
def contains(U,t,d):
 return rem(mat(tuple(U),d),t)==0
def ready(U,t,d,p):
 D=mat(tuple(U),d)
 h=rem(D,t)
 return not h or solve(basis([rem(D,p&v) for v,_ in mat(tuple(U),d-1).values()])[0],h)!=None
@cache
def first(S,t):
 K=basis(S)[0];G={}
 for a,b,D in planes(S,t,3):
  if ready(S,t,2,D):G.setdefault(rem(K,D),(a,b,D))
 return list(G.values())
def skim():
 for k,C,T,S in iterate():
  if C[0][0]!=1:continue
  F=first(tuple(S[0]),T[0]);n=[len(F)]
  for i,((d,_),w,V) in enumerate(zip(C[1:],T[1:],S[1:])):
   F=[(a,b,D)for a,b,D in F if ready(V,w,d+1,D)]
   n.append(len(F))
  print(k.i,n,[(a,b)for a,b,d in F][:9],flush=True)
if __name__=='__main__':skim()
