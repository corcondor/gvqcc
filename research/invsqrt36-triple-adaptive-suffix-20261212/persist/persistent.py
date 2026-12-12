"""Check productive shared-product paths in the 768-row domain.
Original InvSqrt circuit builder: Syed Asad Ali. See NOTICE.
Run: python persistent.py /path/to/base  (containing witness.json, verify.mjs).
"""
from functools import reduce
from operator import xor,and_
from itertools import combinations
from pathlib import Path
from collections import Counter
import json,sys
root=Path(sys.argv[1])
W=json.loads((root/'witness.json').read_text())
one=(1<<len(W))-1
def pack(k):return [one]+[sum((q[k]>>j&1)<<i for i,q in enumerate(W))for j in range(11)]
X,Y=pack(1),pack(2)
B=X[:11]
eqs=json.loads((root/'verify.mjs').read_text().split('const eqs=')[1].split(';')[0])
for a,b,c in eqs:
 f=lambda ids:reduce(xor,[B[i]for i in ids],0)
 B.append(f(a)&f(b)^f(c))
assert len(W)==768 and Y[5]==0 and B[21]==Y[8] and len(B)==22
Y.remove(0)
def vec(v):
 while v:
  i=v&-v;v^=i;yield i.bit_length()-1
def P(v):return list(vec(v))
def lin(u,v):return reduce(xor,(u[j]for j in vec(v)),0)
def rem(m,v):
 r=0
 while v:
  p=v.bit_length();e=m.get(p)
  if e is None:
   x=1<<(p-1);v^=x;r^=x
  else:v^=e[0]
 return r
def solve(m,v):
 co=0
 while v:
  if (e:=m.get(v.bit_length()))==None:return None
  v^=e[0];co^=e[1]
 return co
def add(m,v,i=0):
 while v:
  p=v.bit_length();e=m.get(p)
  if e is None:m[p]=(v,i);return
  v^=e[0];i^=e[1]
 return i
def mat(u):
 m={}
 for i,v in enumerate(u):add(m,v,1<<i)
 return m
def prods(u,d=2):
 return u+[reduce(and_,v)for k in range(2,d+1)for v in combinations(u[1:],k)]
def D(u,d=2):return mat(prods(u,d))
def newcoords(u,d,init=None):
 # Find B intersect degree-d space, modulo coordinates already available.
 m=D(u,d) if init==None else init
 z={i:(r[0],0) for i,r in m.items()};s=mat(u);res=[]
 for j,f in enumerate(B):
  co=add(z,f,1<<j)
  if co!=None and add(s,lin(B,co))==None:res.append(co)
 return res
def clos(u,d=2):
 u=list(u);new=[]
 while True:
  vals=newcoords(u,d)
  if not vals:return u,new
  u.extend(lin(B,m) for m in vals);new+=vals
def factor_candidates(u,z):
 # Quotient all cubic terms by quadratic phases. A factor a has to
 # span the target with columns a*h_i*h_j. Enumerate a in Gray order.
 base=D(u)
 r=rem(base,z)
 n=len(u)-1
 ts=list(combinations(range(n),2))
 M={}
 def enc(v):
  a=rem(base,v)
  add(M,a,1<<len(M))
  return solve(M,a)
 c={frozenset(s):enc(reduce(and_,[u[1+i]for i in s]))for s in combinations(range(n),3)}
 target=solve(M,r)
 if not target:return []
 t=[[(c.get(frozenset((j,k,i)),0))for j,k in ts]for i in range(n)]
 good=[]
 x=[0]*len(ts)
 for i in range(1,1<<n):
  a=(i&-i).bit_length()-1
  x=[w^v for w,v in zip(x,t[a])]
  if solve(mat(x),target)!=None:good.append(i^(i>>1))
 return good
def distinct(u,v):
 g=factor_candidates(u,v);vals={}
 b=mat(u);q0=D(u)
 for x,y in combinations(g,2):
  if x^y<max(x,y):continue
  p=lin(u,2*x)&lin(u,2*y)
  q=q0.copy()
  for a in u:add(q,a&p)
  if solve(q,v)==None:continue
  v0=rem(b,p)
  vals[v0]=(P(2*x),P(2*y))
 return vals,len(g)
def short(q,target):
 pairs=[(i,j) for j in range(1,len(q))for i in range(1,j)]
 terms=[(i,) for i in range(len(q))]+pairs
 code=solve(mat([reduce(and_,[q[i]for i in c])for c in terms]),target)
 assert code!=None
 return [terms[i]for i in vec(code)]
def check_next(U):
 gs,n=distinct(U,B[4])
 V=U+[B[4]]
 q0=D(V,3);base=prods(V,2)
 follow=Counter()
 for p in gs:
  # D3(V,p) = D3(V) + p D2(V) since p is a single bit.
  q=q0.copy()
  for b in base:add(q,p&b)
  r=newcoords(V+[p],3,q)
  follow[len(r)]+=1
 print('B4 helper factors, classes, further cubic dimension histogram',n,len(gs),sorted(follow.items()),flush=True)
 assert len(gs) in (4099,16387) and follow=={0:len(gs)}
def main():
 S,first=clos(Y)
 a=B[8];h=B[9]^B[16]^B[18]
 print('first free closure',len(S),[P(m)for m in first])
 print('cubic added coordinates',[P(m)for m in newcoords(S,3)])
 assert len(S)==13 and len(newcoords(S,3))==2
 prod={};glist=[]
 for t in (a,h,a^h):
  r,ct=distinct(S,t);glist.append(set(r));prod.update(r)
  print('first helper factor count and distinct residues',ct,len(r))
 print('union, intersection',len(prod),len(set.intersection(*glist)))
 F=Y[9]&(Y[7]^Y[10]);assert rem(mat(S),F) in set.intersection(*glist)
 print('B8 uses S+F',short(S+[F],a))
 print('H uses S+F',short(S+[F],h))
 A=Counter();Z=Counter();late=[]
 for p,tag in prod.items():
  U,z=clos(S+[p])
  r=newcoords(U,3)
  A[len(z),len(r)]+=1
  if len(z)==2 and r:
   print('first sharing helper with further cubic expansion',tag)
   assert tag==([9],[7,10])
  if len(z)==1:
   assert z==[1<<8] and r==[(1<<9)|(1<<16)|(1<<18)]
   qs,ct=distinct(U,h)
   for q in qs:
    V,n=clos(U+[q])
    assert n==r
    W2,n2=clos(V,3)
    assert all(m==1<<4 for m in n2) and len(W2)<22
    Z[len(n),len(n2)]+=1
    if n2:late.append(V)
 print('first transition (new dimensions, further cubics)',sorted(A.items()))
 print('B8-first then H (gain, further cubic closure)',sorted(Z.items()))
 assert A=={(1,1):3,(2,0):21,(2,1):1}
 # Second pivot with F. These products allow B4 and therefore B6.
 U,z=clos(S+[F])
 print('B4 cubic in U',len(U),newcoords(U,3))
 assert newcoords(U,3)==[1<<4]
 check_next(U)
 assert len(late)==3
 for V in late:check_next(V)
 print('PASS no complete reverse path using only closure-expanding helpers')
if __name__=='__main__':main()
