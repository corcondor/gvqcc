from itertools import combinations
from collections import Counter
from functools import reduce
def bx(xs):
 return reduce(int.__xor__,xs,0)
X=[5,6,10,11,12,20,26,33]
O=(1<<256)-1
x={k:sum(((i>>j)&1)<<i for i in range(256)) for j,k in enumerate(X)}
v=lambda *qs:bx(x[q] for q in qs)
p=v(5,6)&v(10,5)
s=v(11,5)&v(10,33)
r=(p^v(33,5))&(p^v(10,6))
h=(p^r^v(12,5))&(p^r^v(33,6))
t=(s^v(10,12))&(p^s^v(11,33))
j=(O^s^t^v(10,20))&(p^r^s^t^v(10,11,12,33))
R=r^t
base=[O]+[x[k] for k in X]+[p,s]
def add(M,t,c):
 while t:
  k=t.bit_length()-1
  if k not in M:M[k]=(t,c);return True
  u,v=M[k];t^=u;c^=v
 return False
def solve(M,t,partial=False):
 out=0;rr=0
 while t:
  k=t.bit_length()-1
  if k not in M:
   if not partial:return None
   t^=1<<k;rr^=1<<k;continue
  u,v=M[k];t^=u;out^=v
 return rr if partial else out
def basis(S):
 M={}
 for k,a in enumerate(S):add(M,a,1<<k)
 return M
def cv(S,g):
 return bx(q for i,q in enumerate(S) if g>>i&1)
def prod(S):
 M=basis(S); all=[0]
 for a in S[1:]: all += [a^b for b in all]
 for i in range(1,len(all)):
  a=all[i]
  for j in range(i+1,len(all)):
   if j >= i^j:continue
   b=all[j]
   yield solve(M,a&b,True), i<<1,j<<1
def single(S,target,maxout=10):
 M=basis(S); rr=solve(M,target,True); all=[0]
 for a in S[1:]:all += [a^b for b in all]
 out=[]
 for i in range(1,len(all)):
  D={};a=all[i]
  for k,b in enumerate(S):add(D,solve(M,a&b,True),1<<k)
  f=solve(D,rr)
  if f is not None:
   off=solve(M,target^(a&cv(S,f)));out.append([i<<1,f,off])
   if len(out)>=maxout:break
 return out
if __name__=='__main__':
 from json import dumps
 print('g5',single(base+[R],h^j),flush=True)
 M=basis(base); Z={}
 for _,a,b in prod(base[:9]):
  aa=cv(base,a);bb=cv(base,b)
  Z.setdefault(solve(M,aa&bb,True),[]).append((a,b))
 wanted=solve(M,R,True);cnt=0; hits=[]
 for u,a,b in prod(base):
  for c,d in Z.get(u^wanted,[]):
   G=cv(base,a)&cv(base,b); C=cv(base,c)&cv(base,d)
   off=solve(M,R^G^C);assert off is not None
   cnt+=1
   if len(hits)<40:hits.append([a,b,c,d,off])
 print('g3g4',cnt,dumps(hits),flush=True)

