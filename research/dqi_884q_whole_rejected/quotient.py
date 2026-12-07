"""Word-level reimplementation of #655/#329/#333 packed half-degree Forney transform.
Fixed descending Euclidean profile. General inputs remain reversible but not all phases valid.
See provenance in README. Emits gate macros into the raw-S compiler, never supplies locator/quotient.
"""
from reference import *
from functools import lru_cache
@lru_cache(None)
def lagrange(n):
 pts=list(range(n));pw=[[power(p,j) for j in range(n)] for p in pts];co=[]
 for p in pts:
  den=1
  for x in pts:
   if p!=x:den=mul(den,p^x)
  co.append([mul(v,inv(den)) for v in poly([x for x in pts if x!=p])])
 return pw,co
@lru_cache(None)
def schedule(n):
 if n<=1:return 0,0
 return min((schedule(l)[0]+schedule(n-l)[0]+min(l*(n-l),n-1),l) for l in range(1,n))
@lru_cache(None)
def odd_schedule(n):
 if n<=1:return 0,0
 out=[]
 for l in range(1,n):
  y=[sum(i%2==p for i in range(l)) for p in (0,1)];x=[sum(i%2==p for i in range(l,n)) for p in (0,1)]
  cost=sum(min(y[p]*x[1-p],y[p]+x[1-p]-1) for p in (0,1) if y[p] and x[1-p]);out.append((odd_schedule(l)[0]+odd_schedule(n-l)[0]+cost,l))
 return min(out)
class Packed:
 def __init__(self):self.ops=[]
 def add(self,a,b,k=1):
  if k:self.ops.append((('A',k),(a,b)))
 def mul(self,a,b,t):assert len({a,b,t})==3;self.ops.append((('M',),(a,b,t)))
 def scale(self,a,k):
  if k!=1:self.ops.append((('L',k),(a,)))
 def batch(self,lead,targets,reverse):
  if targets:self.ops.append((('B',len(targets),reverse),(lead,*targets)))
 def reverse(self,s,e=None):
  for key,words in reversed(self.ops[s:e]):
   if key[0]=='L':key=('L',inv(key[1]))
   elif key[0]=='B':key=('B',key[1],not key[2])
   self.ops.append((key,words))
 def source(self,w,c):
  j=next(i for i,v in enumerate(c) if v);s=len(self.ops);self.scale(w[j],c[j])
  for i,v in enumerate(c):
   if i!=j:self.add(w[i],w[j],v)
  return w[j],s,len(self.ops)
 def rankterm(self,a,ac,b,bc,t,tc):
  if not any(ac) or not any(bc) or not any(tc):return
  assert len(set(a+b+t))==len(a+b+t)
  x,s1,e1=self.source(a,ac);y,s2,e2=self.source(b,bc)
  j=next(i for i,v in enumerate(tc) if v);z=t[j];s3=len(self.ops);self.scale(z,inv(tc[j]))
  for i,v in enumerate(tc):
   if i!=j:self.add(z,t[i],v)
  e3=len(self.ops);self.mul(x,y,z);self.reverse(s3,e3);self.reverse(s2,e2);self.reverse(s1,e1)
 def toeplitz(self,t,x,y,k,si,sj):
  l,h=len(y),len(x);r=l+h-1;ids=[[k+si*i+sj*j for j in range(h)] for i in range(l)];assert min(map(min,ids))>=0 and max(map(max,ids))<len(t)
  if l*h<=r:
   for i,u in enumerate(y):
    for j,v in enumerate(x):self.mul(t[ids[i][j]],v,u)
   return
  lo=min(map(min,ids));a=t[lo:lo+r];pw,co=lagrange(r)
  for p,c in zip(pw,co):self.rankterm(a,c,x,[p[j if sj==1 else h-1-j] for j in range(h)],y,[p[i if si==1 else l-1-i] for i in range(l)])
 def divide(self,a,b):
  def rec(lo,hi):
   if hi-lo<=1:return
   mid=lo+schedule(hi-lo)[1];rec(lo,mid);self.toeplitz(b,a[lo:mid],a[mid:hi],mid-lo-1,1,-1);rec(mid,hi)
  rec(0,len(a))
 def upper(self,t,row):
  def rec(lo,hi):
   if hi-lo<=1:return
   mid=lo+schedule(hi-lo)[1];rec(lo,mid);self.toeplitz(t,row[mid:hi],row[lo:mid],mid-lo-1,-1,1);rec(mid,hi)
  rec(0,len(row))
 def divide_monic(self,row,Y,top=False):
  n=len(row);k=len(Y)
  if top:
   for i in range(k):self.add(Y[i],row[n-k+i])
  for j in range(n-1,k-1,-1):
   for i,y in enumerate(Y):self.mul(row[j],y,row[j-k+i])
 def permute(self,words,source):
  assert sorted(source)==list(range(len(words)));cur=list(range(len(words)))
  for i,v in enumerate(source):
   j=cur.index(v)
   if i!=j:self.ops.append((('W',),(words[i],words[j])));cur[i],cur[j]=cur[j],cur[i]
 def solve(self,X,Y,rhs,profile):
  n=len(X);k=profile[0];Y=Y[:k+1];lead=Y[-1];lower=Y[:-1];assert 0<=k<n and all(len(row)==n for row in rhs)
  if not k:
   self.batch(lead,[w for row in rhs for w in row],True);return
  self.batch(lead,lower,True);s=len(self.ops);self.divide_monic(X,lower,True);e=len(self.ops)
  for row in rhs:self.divide_monic(row,lower)
  self.solve(lower,X[:k],[row[:k] for row in rhs],profile[1:]);neg=X[1:k][::-1];s2=len(self.ops);self.divide(neg,lower[::-1]);e2=len(self.ops);t=X[1:][::-1];d=n-k
  for row in rhs:
   if d and k:self.toeplitz(t,row[:k],row[k:],d-1,-1,1)
   self.upper(t,row[:k]);self.permute(row,list(range(k,n))+list(range(k)))
  self.reverse(s2,e2);self.reverse(s,e)
  self.batch(lead,[w for row in rhs for w in row],True);self.batch(lead,lower,False)
 def couple(self,t,g,h,c):
  w=[c]+[u for a,b in zip(g,h) for u in (a,b)]
  def rec(lo,hi):
   if hi-lo<=1:return
   mid=lo+odd_schedule(hi-lo)[1];rec(lo,mid)
   for p in (0,1):
    y=[i for i in range(lo,mid) if i%2==p];x=[i for i in range(mid,hi) if i%2!=p]
    if y and x:self.toeplitz(t,[w[j] for j in x],[w[i] for i in y],(x[0]-y[0]-1)//2,-1,1)
   rec(mid,hi)
  rec(0,len(w))

def transform(c,P,N):
 # All registers are physical word identities; permute by mapping only where safe.
 w=P+N;A=P[::2];B=P[1::2];C=N[::2][:-1];D=N[1::2];top=N[-1];m=17
 # Starting coordinates sqrt coefficients, no additional registers.
 for i in w:c.f(('F',False),i)
 t=Packed()
 for i in range(m):t.mul(B[i],top,C[i])
 s=len(t.ops)
 for i in range(m):t.mul(B[i],A[-1],A[i])
 e=len(t.ops);t.solve(B,A[:-1],[C,D],list(range(16,-1,-1)));t.reverse(s,e)
 tr=A[::-1][:m];s=len(t.ops);t.divide(tr,B[::-1]);e=len(t.ops);t.couple(tr,C,D,top);t.reverse(s,e)
 # P unchanged, V even coefficients [top]+D and odd C.
 out=[]
 for i in range(35):out.append(top if i==0 else D[i//2-1] if i%2==0 else C[i//2])
 t.permute(N,[N.index(x) for x in out])
 for key,words in t.ops:c.f(key,*words)
 for i in w:c.f(('F',True),i)
