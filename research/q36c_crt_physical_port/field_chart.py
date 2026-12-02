from functools import lru_cache
class Basis:
 def __init__(self,xs=[]):
  self.rows=[];self.p={}
  for x in xs:self.add(x)
 def add(self,x):
  r=x;c=0
  while r:
   i=r.bit_length()-1
   if i not in self.p:
    self.p[i]=(r,c^(1<<len(self.rows)));self.rows.append(x);return
   y,t=self.p[i];r^=y;c^=t
 def coord(self,x):
  c=0
  while x:
   y,t=self.p[x.bit_length()-1];x^=y;c^=t
  return c
 def comb(self,m):return comb(self.rows,m)
def comb(rows,m):
 z=0
 while m:
  b=m&-m;z^=rows[b.bit_length()-1];m^=b
 return z
def apply(rows,x):return sum(((r&x).bit_count()&1)<<i for i,r in enumerate(rows))
def cols_rows(cols,w):return [sum(((c>>i)&1)<<j for j,c in enumerate(cols)) for i in range(w)]
def invcols(cols):
 b=Basis(cols);assert len(b.rows)==len(cols)
 return [b.coord(1<<i) for i in range(len(cols))]
def fmul(a,b):
 z=0
 while b:
  if b&1:z^=a
  b>>=1;a<<=1
  if a&4096:a^=0x1053
 return z
def fpow(a,n):
 z=1
 while n:
  if n&1:z=fmul(a,z)
  a=fmul(a,a);n>>=1
 return z
@lru_cache(None)
def normalized(terms):
 def raw(a,b):return comb([w if (x&a).bit_count()&1 and (y&b).bit_count()&1 else 0 for x,y,w in terms],(1<<len(terms))-1)
 ac=[raw(1<<i,1) for i in range(12)];bc=[raw(1,1<<i) for i in range(12)];ai=invcols(ac);bi=invcols(bc);unit=raw(1,1)
 def mul(x,y):return raw(comb(ai,x),comb(bi,y))
 def powr(x,n):
  z=unit
  while n:
   if n&1:z=mul(z,x)
   x=mul(x,x);n>>=1
  return z
 root=None
 for x in range(1,4096):
  if powr(x,12)^powr(x,6)^powr(x,4)^x^unit==0:root=x;break
 assert root
 iso=[powr(root,i) for i in range(12)];ii=invcols(iso)
 A=[comb(ii,v) for v in ac];B=[comb(ii,v) for v in bc]
 for i in range(12):
  for j in range(12):assert comb(iso,fmul(A[i],B[j]))==raw(1<<i,1<<j)
 return A,B,iso
def chunk(a):
 b=[Basis(r[k] for r in a) for k in range(3)];assert all(len(x.rows)==12 for x in b)
 terms=tuple(tuple(b[k].coord(r[k]) for k in range(3)) for r in a)
 A,B,O=normalized(terms)
 ar=[b[0].comb(m) for m in cols_rows(A,12)];br=[b[1].comb(m) for m in cols_rows(B,12)];oc=[b[2].comb(m) for m in O]
 ca=cb=0
 for k in range(2):
  vals={r[k]:r[k+3] for r in a}
  base=sum(vals[r]<<i for i,r in enumerate(b[k].rows));assert all(((b[k].coord(r[k])&base).bit_count()&1)==r[k+3] for r in a)
  if k==0:ca=comb(A,base)
  else:cb=comb(B,base)
 return ar,br,oc,ca,cb
