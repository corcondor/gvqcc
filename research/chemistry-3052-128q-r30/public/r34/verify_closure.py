"""Check nine private certificates and the order-independent obstruction.
Input arrays per record: bank, option, three exceptional columns, required
span basis, 37 granted functions, and the 122 specified control pairs.
Function values are packed with address 16*y+x at bit index 16*y+x.
No dependency on a KMB runtime. Run without -O.
"""
import json,sys
from itertools import combinations
from operator import xor
from functools import reduce
assert __debug__
M=(1<<1219)-1
C=(1<<76)-1
def rx(x,c):return sum(((x>>(16*i+c))&1)<<i for i in range(77))
def mx(c):return sum(1<<(16*i+c)for i in range(77))&M
def high(q):return sum(65535<<(16*i)for i in range(77)if q>>i&1)&M
def ids(x):
 while x:
  i=x&-x
  yield i.bit_length()-1
  x^=i
def apply(A,n):return reduce(xor,(A[i]for i in ids(n)),0)
def linear(B,x):
 y=0
 for i in sorted(B,reverse=True):
  if x>>i&1:
   a,b=B[i];x^=a;y^=b
 return x,y
red=linear
def add(B,x,t=0):
 a,b=linear(B,x);t^=b
 if a:B[a.bit_length()-1]=(a,t)
 return a,t
def bs(A):
 b={}
 for i,x in enumerate(A):add(b,x,1<<i)
 return b
def rank(A):return len(bs(A))
def null(A):
 b={}
 return [u for i,x in enumerate(A) for r,u in [add(b,x,1<<i)]if not r]
def seq(A):
 v=0;yield 0
 for i in range(1,1<<len(A)):
  v^=A[(i&-i).bit_length()-1];yield v
def step(k,l,ex,R,U,P):
 assert len(R)==rank(R)==95 and len(U)==rank(U)==37 and len(P)==122
 assert rank(R+U)==95 and len(set(ex))==3 and min(ex)>2 and max(ex)<16
 assert rank(R[:17]+[v for pair in P for v in pair])==95
 assert rank(R+[v for pair in P for v in pair])==95
 assert rank(R+[x&y for x,y in P])==217
 assert rank(R+[mx(i)for i in range(16)])==95
 assert rank(U+[mx(i)for i in range(16)]+R[:17])==37
 def diff(x):return sum(((rx(x,c)^rx(x,0))&C)<<(76*i)for i,c in enumerate(ex))
 D0=list(map(diff,R))
 db=bs(D0);X=bs([apply(R,t)for t in null(D0)])
 # Differences on the three exceptional columns. Full high extension is constant on other columns.
 K=[high(rx(x,0))for x,_ in X.values() if rx(x,0)]
 K=[x for x,_ in bs(K).values()]
 assert len(K)==26 and rank(R+K)==95
 tr0=[mx(c)for c in ex]+U[-2:];Z=K+tr0
 assert rank(Z)==31 and rank(U+Z)==43
 assert all(rank(Z+U+[x,y])>43 for x,y in P)
 assert all(all((rx(v,j)^rx(v,0))&C in (0,C) for j in range(1,16) if j not in ex) for v in R)
 assert rank([rx(x,0)&C for x in K+U[-2:]])==28
 # Only the very last product can appear in the quotient of the first escape.
 BB=K+[mx(i)for i in range(1,16)]+U[-2:]
 assert rank(BB)==43 and rank(BB+U)==43
 Q=bs(R+[x&y for i,x in enumerate(BB)for y in BB[:i]])
 F=[x&y for x,y in P]
 assert null([linear(Q,x)[0]for x in F])==[1<<121]
 R=R+[F[121]]
 db=bs(list(map(diff,R)))
 assert len(db)==58 and not (F[121]&~mx(ex[0]))
 rb=bs(R);zb=bs(Z)
 X=[apply(tr0,i)for i in range(32)]
 E=[[linear(db,diff(x&h))[0]for h in K]for x in X]
 def fit(A,r):
  B=bs(A);v,m=red(B,r)
  if v:return None
  return m,null(A)
 def small(x,u):
  if not red(rb,x&u)[0] and red(zb,x&u)[0]:
   raise ValueError((k,l,'new',x,u))
 s1=0;s2=0;t1=0;t2=0;bits=0;skip=0
 for i in range(1,32):
  x=X[i]
  for m in seq(null(E[i])):
   u=apply(K,m)
   if not red(zb,u&x)[0]:continue
   t1+=1
   B=[linear(rb,u&y)[0]for y in K]
   z=fit(B,linear(rb,x&u)[0])
   if z is None:continue
   p,N=z;s1+=1;small(x^apply(K,p),u)
   for w in N:small(x^apply(K,p^w),u)
 for i,j in combinations(range(1,32),2):
  if j>(i^j):continue
  x,y=X[i],X[j]
  z=fit(E[j]+E[i],linear(db,diff(x&y))[0])
  if not z:continue
  t2+=1;p,N=z;bits=max(bits,len(N))
  # project onto first-control coefficients and solve for second by linear elimination
  left=[v&((1<<26)-1)for v in N]
  ker=[apply(N,w)>>26 for w in null(left)]
  ss={}; L=[u for u,v in zip(N,left)if add(ss,v)[0]]
  assert len(L)<=16
  for q in seq(L):
   m=q^p;u=x^apply(K,m&((1<<26)-1));v=y^apply(K,m>>26)
   z=fit([linear(rb,u&apply(K,r))[0]for r in ker],linear(rb,u&v)[0])
   if z is None:continue
   h,A=z;small(u,v^apply(K,apply(ker,h)));s2+=1
   for w in A:small(u,v^apply(K,apply(ker,w^h)))
 print(k,l,t1,s1,t2,bits,s2,skip,flush=True)
if __name__=="__main__":
 records=json.load(open(sys.argv[1]))
 assert sorted((k,l)for k,l,*_ in records)==[(i,j)for i in (4,6,8)for j in range(3)]
 for record in records:step(*record)
