from innerdual import *
import contextlib,io
banks=(2,3,4,6,8,9,10,12,13,14)
def coordinates(k):
 with contextlib.redirect_stdout(io.StringIO()):G,M,S,R,xs,exc,E,N,VC=split(k)
 A=bs(S[82:]);r=len(A)
 sB=[p[0]for p in A.values()]
 W=bs(sB)
 def xtr(u):return sum((u>>v&1)<<i for i,v in enumerate(xs[1:]))
 def tensor(q,t):return XX(t<<(r*i)for i in ids(q))
 z=[(xtr(u),xtr(v),red(W,s)[1]) for u,a,v,b,s,i in N]
 V=[tensor(j,s)for u,v,s in z for j in (u,v)]
 U=orth(V,r*12)
 B=bs(V)
 D=[0]+[[XX((v>>(r*i))&((1<<r)-1) for i in ids(j))for v in U]for j in range(1,4096)]
 new=[];old=set()
 for u,v,s in z:
  for a in set([u,v,u^v])-{0}:old.add((a,s))
 sl=defaultdict(list)
 for a in range(1,4096):
  eq=bs(D[a])
  if len(eq)==r:continue
  for s in vals(orth([x[0]for x in eq.values()],r))[1:]:
   if (a,s)not in old:new.append((a,s))
   sl[s].append(a)
 print(k,len(U),len(old),len(new),Counter(len(v)for v in sl.values()),'s_rank',rank(list(sl)),'others',[(hex(p),hex(apply(sB,s))) for p,s in new][:4])
 return G,M,S,R,xs,exc,E,N,z,U,B,sB,sl
if __name__=='__main__':
 for k in banks: coordinates(k)
