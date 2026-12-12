from overlap import *
def shared(u,t,v,w):
 # E=c*d plus a possible D term in either factor.
 assert all(solve(basis(v)[0],x)!=None for x in u)
 M=mat(tuple(u),3);N=mat(tuple(v),3)
 K=basis([rem(M,x&t)^(rem(N,x&w)<<768)for x in u])[1]
 assert K[0]==1
 V=[lin(u,h) for h in K[1:]]
 P=span(V)
 # Prune individual factors by all possible cubic cofactors, then solve other two factors
 def pre(S,t):
  m=mat(tuple(S),2)
  z=rem(m,t)
  T=[lin(S,a) for a in facs(S,t,3)]
  W=[[rem(m,x&a&b) for x in V]for a in V for b in T]
  return z,W
 W=[pre(u,t),pre(v,w)];Z=span(K[1:])
 good=[]
 for i,p in enumerate(P[1:],1):
  if all(solve(basis([lin(row,i) for row in A])[0],z)!=None for z,A in W):good.append(i)
 setg=set(good)
 for i,j in combinations(good,2):
  if i^j<j or i^j not in setg:continue
  D=P[i]&P[j]
  if ready(u,t,2,D) and ready(v,w,2,D):yield Z[i],Z[j],D
def probe(i):
 k,C,T,S=next(z for z in iterate() if z[0].i==i)
 n,m,F=simultaneous(S[1],T[1],S[2],T[2])
 print(i,n,m,len(F),coordinates(k.U,S[1]),coordinates(k.U,S[2]),flush=True)
 cnt=Counter()
 for a,b,D in F:
  U=S[1]+[D];V=S[2]+[D]
  z=next(shared(U,T[1],V,T[2]),None)
  if z:print('SUCCESS',i,a,b,z[:2],flush=True);return [a,b,*z[:2]]
  cnt['no']+=1
 print(cnt)
if __name__=='__main__':probe(844)
