"""Check the Bank 12 partial high-space certificate. No KMB or paid claim."""
from emit import *

def check(rec):
 G,M,S,R=data(12)
 assert len(G)==97 and len(M)==202
 a,b,c=code(domain(G));assert (a,b,c)==(3,6,11)
 J=[0,*range(5,12),*range(23,67)]
 H=[rx(G[i],0)for i in J]
 W=H[:20]
 assert len(bs(H))==52
 for u,v,e in rec['initial']:
  assert (u|v).bit_length()<=len(W)
  y=apply(W,u)&apply(W,v)
  assert apply(H,e)==y
  W.append(y)
 assert rank(W)==len(W)==24
 g,h=rec['g'],rec['h'];B=bs(H);C=(1<<76)-1
 assert not red(B,g)[0] and not red(B,h)[0] and not red(B,g&h)[0]
 Q=dict(zip(rec['columns'],rec['choices']))
 assert len(Q)==30 and all(Q.values())
 assert not (g&C)&~sum(1<<j for j in Q)
 L={j:q[0]for j,q in Q.items()}
 for j,V in Q.items():
  for t in V:
   for u in W+[g,h]:assert not dot(t,express(B,u))
   assert dot(t,express(B,g&h))==((g>>j)&1)
 def trial(L):
  X=G[:]
  for i,k in enumerate(J):
   X[k]=high(H[i])^mixmask(b,sum(((r>>i)&1)<<y for y,r in L.items()))
  for j in range(50,74):
   u,v=M[j][4:]
   X[j+17]=apply(X,u)&apply(X,v)
  X[92]=X[93]=0
  residual=[v^apply(X,w&((1<<97)-1))for v,w in zip(delta(12),R)]
  for m,s in zip(M[80:-1],S[80:-1]):
   u,v=m[4:];w=apply(X,u)&apply(X,v)
   for j in ids(s):residual[j]^=w
  assert all(not(v&~mx[b])for v in residual)
  assert all(v==(residual[1]if j in(1,25)else residual[2]if j==2 else 0)for j,v in enumerate(residual))
  assert rank([rx(t,b)for t in X[:91]])>=74
  return X,[rx(residual[i],b)for i in (1,2)]
 X,q=trial(L)
 for i,V in Q.items():
  for v in V[1:]:trial({**L,i:v})
 vb=bs([rx(t,b)for t in X[:91]])
 U=[red(vb,x)for x in q]
 assert all(not e for e,_ in U)
 leftovers=[]
 for i in (74,77,78,79):
  u,v=M[i][-2:]
  assert max(u.bit_length(),v.bit_length())<=91
  assert apply(X,u)&apply(X,v)==X[17+i]
 for (e,u),r in zip(U,q):
  assert mx[b]&apply(X,u)==mixmask(b,r)
  leftovers.append(hex(u))
 assert len(bs(X))==95
 return dict(status='partial',selector_coefficients=leftovers,prefix_rank=len(W),choice_count=sum(map(len,Q.values())),static_kernel=52-rank(list(L.values())),active=sum(1 for i in L if g>>i&1),columns=len(L),b_rank=len(vb),residual_outputs=[hex(S[-1]),hex(4)],residual_masks=list(map(hex,q)),residual_outside_span=[hex(r)for r,v in U],generated=False)
if __name__=='__main__':
 path=Path('seed24_12.json')
 rec=json.loads(path.read_text())
 result=check(rec)
 print(json.dumps(result,indent=2))

