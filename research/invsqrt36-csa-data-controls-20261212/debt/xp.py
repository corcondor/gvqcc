from functools import cache
from itertools import combinations,product
@cache
def span(U):
 L=[0]
 for x in U:L+=[v^x for v in L]
 return tuple(L)
def rem(U,x):
 for v in U:x=min(x,x^v)
 return x
def norm(A):
 U=[]
 for x in A:
  x=rem(U,x)
  if x:U=sorted([min(v,v^x)for v in U]+[x],reverse=True)
 return tuple(U)
@cache
def enlarge(U,z):return norm(U+(z,))
@cache
def drop(U):
 return [(norm([x^(m if t>>j&1 else 0) for j,x in enumerate(U)if x!=m]),m) for t in range(1,1<<len(U))for m in [U[t.bit_length()-1]]]
@cache
def ready(U):
 return sum(t<<1 for t in span(U)if t and t.bit_count()==1)|1
@cache
def flat(U):return norm(U+tuple(1<<j for j in range(7) if ready(U)>>j&1))
def show(U):return [[i for i in range(7)if x>>i&1]for x in U]
def run(n=8,m=3,test=False):
 N=(1<<(n-1))-1; scale=1<<18;INF=scale*10000
 def next(k,U,d,b):
  def g(k,U,d,b):return k,U,rem(flat(U),d),b
  for W,x in drop(U):
   yield 'drop',x,g(k,W,d,b),g(k,W,d^x,b)
  if not b:return
  r=ready(U)
  if k<n and r>>k&1 and (k==n-1 or len(U)<m):
   yield 'forward',k,g(k+1,enlarge(U,(1<<k)&N),d,b-1),None
  if len(U)<m:
   for i in range(min(k,n-1)):
    if not r>>i&1 or not rem(U,1<<i): continue
    yield 'recompute',i,g(k,enlarge(U,1<<i),d,b-1),None
  if d:
   CC=[i for i in range(1,min(k,n-1)) if r>>(i-1)&1 and not r>>i&1]
   V=flat(U)
   for i in CC:
    z=rem(V,d^(1<<i))
    if z!=d:yield 'ccz',i,g(k,U,z,b-1),None
 @cache
 def f(k,U,d,b):
  if k==n and not(U or d):return 0
  if b<n-k:return INF
  l=INF
  for t,i,a,c in next(k,U,d,b):
   x=f(*a)
   if c:
    if x>=2*l:continue
    y=f(*c);l=min(l,(x+y)//2)
   else:l=min(l,scale+x)
  return l
 def tree(args,seen):
  if args in seen:return
  seen.add(args)
  k,U,d,b=args
  best=f(*args)
  for t,i,a,c in next(k,U,d,b):
   if (scale+f(*a) if not c else (f(*a)+f(*c))//2)==best:
    print(k,show(U),show([d]),best/scale,t,i)
    tree(a,seen)
    if c:tree(c,seen)
    break
 for i in range(n+4,n+6):
  z=(0,(),0,i);score=f(*z)/scale
  print(n,m,i,score,f.cache_info(),flush=True)
  if test or score<10.25:tree(z,set());return
if __name__=='__main__':run()
