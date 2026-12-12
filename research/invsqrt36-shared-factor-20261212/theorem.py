"""Necessary factor sharing tests on the hyperplane-carry circuit.
Original InvSqrt builder Syed Asad Ali. All instruction offsets are zero-based."""
import fast
from solve import *
fast.ops=[None]+list(map(op,str(kickmix.Circuit.from_file("combined36.kmb")).splitlines()))
def quad(X):return [u&v for i,u in enumerate(X)for v in X[i:]]
def cub(X):return [u&v&w for i,u in enumerate(X)for j,v in enumerate(X[i:],i)for w in X[j:]]
def rem(B,x):
 out=0
 while x:
  j=x.bit_length()
  if j in B:x^=B[j][0]
  else:t=1<<(j-1);out|=t;x^=t
 return out
def data(q):
 r,y,p,s,a,C,D,j,G,W=(q[i] for i in (2,11,20,8,24,7,14,19,9,36))
 p^=s
 A=a&(p^s^W);c=C^A^W;d=D^A^W;e=c^d
 P=e&(A^c^s);Q=(P^y^d)&(A^e^s);U=P^c^A;V=Q^A
 F=((e^U^V^y)&(e^s^r))^(y&V)
 H=(G^W)&(p^s^a);T=(c&d&(A^p))^(A&(W^y))
 delta=V^(s&y)^(s&a)^(y&e)^e^(p&a)^a^U^T
 assert not (V^T^s^(s&y)^(s&p)^a^(a&p)^G^(G&p)^(e&(W^y^p^s^a^G^H))^(U&(p^a^G)))
 return [W,r,y,p,s,a,e,j,G,q[23],q[4]],A,U,V,F,A^c^s,T,delta
def trace():
 # All zero HMR outcomes. The target V sign would be switched on by
 # b1385 alone. H is removed, so the unchanged data suffix follows
 # exactly this zero branch. Permit all quadratic signs throughout.
 M={};start=15750;last=-1
 for i,g,w,j,cond,q,t,b,stack in replay(N,allzero=True):
  l=i-24
  if l==start:
   X,A,U,V,F,h,T,delta=data(q)
   bad=(1+np.flatnonzero(np.unpackbits(np.frombuffer(delta.to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little'))).tolist()
   print('all rows: failures of proposed shortcut',len(bad),bad,flush=True)
   assert len(bad)==24
   columns=np.array([np.unpackbits(np.frombuffer(z.to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:N] for z in q])
   key=sum(columns[k].astype(np.uint16)<<h0 for h0,k in enumerate([2,11,20,8,24,7,14,19,9]))
   u,ix,cnt=np.unique(key,return_index=True,return_counts=True)
   ids=np.unique(np.concatenate((ix,np.random.default_rng(71).integers(0,N,size=16384),np.arange(4096),np.flatnonzero(cnt[np.searchsorted(u,key)]<1000))))
   print('words, witness rows',len(u),len(ids))
   X,A,U,V,F,h,T,delta=data([col(z)for z in columns[:,ids]])
  if l==15797:assert col(np.unpackbits(np.frombuffer(q[7].to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[ids])==V
  if l<15798:continue
  # Replaying the rest on the subset saves time. At this cut there is no
  # open classical guard. All earlier classical bits are carried across.
  assert len(stack)==1
  def select(x):
   if not x:return 0
   a=np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype=np.uint8)
   return col((a[ids//8]>>(ids%8))&1)
  q=list(map(select,q));mask=q[36];bits=[bool(x) for x in b];stack=[True]
  for z in b:assert z==0 or z.bit_count()==N
  break
 assert q[15]==F and q[30]==U and not q[7]
 L=[x for k,x in enumerate(q) if k not in (7,15)]
 for x in quad(q):add(M,x,0)
 for g,w,j,c in fast.ops[15798+24:]:
  live=stack[-1] and (c is None or bits[c])
  if g=='PUSH_CONDITION':stack.append(live)
  elif g=='POP_CONDITION':stack.pop()
  elif live:
   if g=='HMR':bits[j]=False;q[w[0]]=0
   elif g=='BIT_INVERT':bits[j]=not bits[j]
   elif g.endswith('SWAP'):
    i,k=w[-2:];v=q[i]^q[k]
    if len(w)==3:v&=q[w[0]]
    q[i]^=v;q[k]^=v
    if len(w)==3:
     for x in q:add(M,x&q[i],0);add(M,x&q[k],0)
   elif g.endswith('X'):
    q[w[-1]]^=reduce(and_,[q[k]for k in w[:-1]],mask)
    if g=='CCX':
     for x in q:add(M,x&q[w[-1]],0)
   else:assert g in ['NEG','Z','CZ','CCZ','Z_POW']
 assert len(stack)==1
 print('temporal dimension',len(M),'T free',solve(M,T)!=None,'V free',solve(M,V)!=None,flush=True)
 return M,L,X,A,U,V,F,h
def kernel(L,M,A):
 return mat([rem(M,A&u)for u in L])[1]
def ranktest(L,M,A,F):
 D=mat(cub(L))[0];K=kernel(L,M,A)
 Y=[xorlist(L,vec(k))for k in K]
 T=rem(D,F);assert T
 E=[[rem(D,x&A&y)for x in L]for y in Y]
 b={}
 def compress(t):
  v=solve(b,t)
  if v!=None:return v
  y=1<<len(b);assert add(b,t,y)==None
  return y
 E=[[compress(u) for u in row]for row in E];t=compress(T)
 count=0
 for k in range(1,1<<len(K)):
  Z=[xorlist(row,vec(k))for row in zip(*E)]
  R,_=mat(Z)
  count+=solve(R,t)!=None
 print('cubic rank, kernel dim, quotient rank, target in span, rank-one hits, vectors',len(D),len(K),len(b),solve(mat(sum(E,[]))[0],t)!=None,count,2**len(K)-1,flush=True)
 return D
def reduced(X,M,A,U,F,h):
 # Quotient by equal signatures. Project the full temporal correction space
 # by intersection with functions constant on each cell, without assuming
 # that the selected wires are independent.
 masks=[X[0]]
 for v in X+[U,A]+[x&h for x in X]:
  masks=[x&~v for x in masks if x&~v]+[x&v for x in masks if x&v]
 indices=[(x&-x).bit_length()-1 for x in masks]
 def compact(v):
  z=sum(1<<i for i,x in enumerate(indices) if v>>x&1)
  assert xorlist(masks,vec(z))==v
  return z
 K=mat([rem(M,x) for x in masks])[1]
 Y=list(map(compact,X));A,U,F,h=map(compact,[A,U,F,h])
 print('cells, free subspace',len(masks),len(K),flush=True)
 with open('plane.in','w') as out:
  print(len(X),len(K),file=out)
  for x in [*Y,*K,A,U,F,h]:
   assert x.bit_length()<=320
   print(*[(x>>(64*i))%(1<<64)for i in range(5)],file=out)
if __name__=='__main__':
 M,L,X,A,U,V,F,h=trace()
 D=ranktest(L,M,A,F)
 # r,y,p,s,a,e,j,G,q23,q4,U plus constant, in this order.
 W,r,y,p,s,a,e,j,G,q23,q4=X
 D0=ranktest(X+[U],M,A,F)
 assert solve(M,A&y)!=None and solve(M,A&(r^q4))!=None
 assert solve(D0,F^(A&y&(r^p))^(A&(r^q4)&e))!=None
 print('two terms suffice modulo cubics on the witness rows')
 reduced(X,M,A,U,F,h)
