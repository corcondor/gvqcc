from zero import *
import random,json
def bits(v,x):return sum(((w>>x)&1)<<i for i,w in enumerate(v))
def omit(s):return sum(((s>>i)&1)<<(i-i//7)for i in range(35)if i%7!=6)
def tags(s):return sum(((((s>>(7*i+5))^(s>>(7*i+6)))&1)<<i)for i in range(5))
def dot(v,u):return (v&u).bit_count()%2
def term(f):
 return XX(v for i,(a,b,v)in enumerate(w) if f>>(2*i)&3==3)
def dterm(f,g):return term(f)^term(g)^term(f^g)
def solve(vecs,d):
 B={};N=[]
 for i,v in enumerate(vecs):
  a,r=add(B,v,1<<i)
  if not a:N.append(r)
 a,u=red(B,d);assert not a
 return u,N
D=mat(V,160);S=mat(U,160);RR=mat(R,160);In=mat(H[:9],160)
mask=sum(15<<(7*i)for i in range(35))
def eqs(s,n=4):return apply(T,((s&sum(1<<(2*i)for i in range(95)))<<1)^((s>>1)&sum(1<<(2*i)for i in range(95)))) & sum(((1<<n)-1)<<(7*i)for i in range(35))
def W(i,n=4):return (eqs(S[i],n)<<14)^(tags(D[i])<<9)^In[i]
def rel(i,j=None,n=4):
 return solve([W(k,n) for k in range(144)],W(i,n)^(0 if j is None else W(j,n)))
def checkeq(t,y):
 assert apply(In,t)==In[y]
 z=apply(S,t)
 assert eqs(z,4 if y<147 else 3)==eqs(S[y],4 if y<147 else 3)
 return D[y]^apply(RR,t)^term(z)
def solo(y):
 p,n=rel(y)
 for v in vals(n):
  if not checkeq(p^v,y):return p^v
def pair(i,j):
 pp,n=rel(i,j)
 d=pp;z=apply(S,d)
 # f = U'_i, U'_j = f xor z
 f,N=solve([eqs(1<<t)for t in range(190)],eqs(S[i]))
 u=D[i]^D[j]^apply(RR,d)^term(z)^dterm(f,z)
 assert not tags(u)
 a,B=solve([dterm(r,z)for r in N],u)
 f^=apply(N,a)
 assert not (D[i]^D[j]^apply(RR,d)^term(f)^term(f^z))
 return f,f^z,d
def many(y):
 p,n=rel(y,None,3)
 a=checkeq(p,y);b=[checkeq(p^x,y)^a for x in n]
 m=[]
 for i,x in enumerate(n):
  xx=apply(S,x)
  m.append([omit(dterm(xx,apply(S,v)))for v in n])
 print('eq',y,len(n),flush=True)
 with open(f'q{y}.in','w')as f:
  print(len(n),omit(a),*[omit(v)for v in b],file=f)
  for r in m:print(*r,file=f)
 return p,n
if __name__=='__main__':
 print('dims',len(rel(144)[1]),len(rel(150,None,3)[1]))
 for y in [144,145,146]:
  print('solo',y,solo(y))
 print('pair',pair(144,145))
 for y in [149,152,153]:many(y)
