"""13 paid V products cannot provide a freely erasable replacement for the q15 role on this cube."""
from collect import *
# Coordinates for an affine 5-cube of real inputs, ordered h,u0,u1,a,b.
# V = a*K1 + b*K2.  K1 and K2 are the unique nonzero agreement
# directions for the mandatory V outputs on class pairs 01 and 02.
kernels=[]
for j in [1,2]:
 E=span([sw(w&1023)for w in T[j]])
 def zpow(q):
  for _ in range(j):q=mulz(q)
  return q
 good=[q for q in E if q and zpow(q)==q]
 assert len(good)==1
 kernels.append(good[0])
assert kernels==[0x37b,0x252]
print('agreement directions',[hex(z)for z in kernels])
xs=[];sgrid=[]
for r in range(32):
 h,i,j,a,b=[r>>k&1 for k in range(5)]
 V=(a*kernels[0])^(b*kernels[1])
 z=((1-h)<<20)|(i<<19)|(j<<17)|(1<<15)|sum(((V>>k)&1)<<(18-2*k) for k in range(10))
 assert 1<=z<=N
 s=next(c for c,w in enumerate(SS) if (w>>(z-1))&1)
 assert s==(0 if not h else 1 if (i|a) else 2 if (j|b) else 3)
 xs.append(z);sgrid.append(s)
assert len(set(xs))==32
def restrict(x):return sum((x>>(z-1)&1)<<k for k,z in enumerate(xs))
def anf(y):
 t=[y>>r&1 for r in range(32)]
 for i in range(5):
  for r in range(32):
   if r>>i&1:t[r]^=t[r^(1<<i)]
 return [r for r,q in enumerate(t) if q]
def degree(y):return max([k.bit_count()for k in anf(y)],default=-1)
assert all(degree(restrict(Q[k]))<=1 for k in u+v+[1,27,13])
def col(j):return sum(((r>>j)&1)<<r for r in range(32))
h,i,j,a,b=[col(j)for j in range(5)]
assert all(restrict(Q[k])==((a if 0x37b>>t&1 else 0)^(b if 0x252>>t&1 else 0)) for t,k in enumerate(v))
# Permit any affine V dependence in each class and arbitrary class offsets.
# A data product may be kept without increasing the 13-product budget.
# Agreement 0/1 at a and 0/2 at b imposes the two required equalities.
W=[]
for s in range(4):
 W.append(sum((k==s)<<r for r,k in enumerate(sgrid)))
for s in range(4):
 for bit in [a,b]:
  if (s==1 and bit==a) or (s==2 and bit==b):continue
  if s==0:W.append(bit)
  else:W.append(W[s]&bit)
Y={w for w in span(W)}
print('distinct possible restrictions',len(Y),'degrees',sorted(Counter(degree(z) for z in Y).items()))
assert Y==set(span([(1<<32)-1,h,a,b,restrict(f[1]),restrict(f[2]),h&b&(i|a)]))
assert all(degree(z)<=1 for z in Y if degree(z)<=2)
print('degree<=2 implies affine, count',sum(degree(z)<=2 for z in Y))
print('F1,F2,F2+F1,actual q15 degrees',[degree(restrict(t))for t in [f[1],f[2],f[2]^f[1],Q[15]]])
assert degree(restrict(f[2]))==degree(restrict(f[2]^f[1]))==5
assert degree(restrict(Q[15]))==2 and restrict(Q[15])not in Y
print('x witnesses',*xs)
