"""GF(4) CRT alternative rank-42 multiplier; independent of the GF(8) scheme."""
from field_chart import Basis, comb, fmul, fpow
from itertools import combinations
from functools import reduce
def dot(a,b): return (a&b).bit_count()&1
def gf4(a,b):
 t=0
 while b:
  if b&1:t^=a
  b>>=1;a<<=1
  if a&4:a^=7
 return t
def solve_gamma(forms):
 piv={}
 for i in range(12):
  for j in range(12):
   x=sum((((a>>i)&1)&((b>>j)&1))<<k for k,(a,b) in enumerate(forms));y=fmul(1<<i,1<<j)
   while x:
    k=x.bit_length()-1
    if k in piv:
     u,v=piv[k];x^=u;y^=v
    else:piv[k]=(x,y);break
   else:assert y==0
 assert len(piv)==42
 g=[]
 for k in range(42):
  x,y=piv[k];g.append(y^comb(g,x^(1<<k)))
 terms=[(a,b,c) for (a,b),c in zip(forms,g)];assert all(a and b and c for a,b,c in terms)
 for i in range(12):
  for j in range(12):assert reduce(int.__xor__,(c for a,b,c in terms if a>>i&1 and b>>j&1),0)==fmul(1<<i,1<<j)
 return terms
def chart():
 g=next(x for x in range(2,4096) if fmul(x,x)^x^1==0)
 emb=[1,g];cols=[fmul(emb[i],fpow(2,j)) for j in range(6) for i in range(2)]
 b=Basis(cols);assert len(b.rows)==12
 return [b.coord(1<<i) for i in range(12)]
def eval4(poly,p):
 x=0
 for a in reversed(poly):x=gf4(x,p)^a
 return x
def rem2(poly,h):
 c0,c1=h;a=b=0
 for x in reversed(poly):a,b=x^gf4(b,c0),a^gf4(b,c1)
 return a,b
def scheme(hs):
 ic=chart();forms=[]
 def poly(x):return [(x>>(2*i))&3 for i in range(6)]
 def add_eval(ev):
  ys=[ev(poly(x)) for x in ic]
  for m in [1,2,3]:
   f=sum(dot(y,m)<<i for i,y in enumerate(ys));forms.append((f,f))
 for p in range(4):add_eval(lambda P,p=p:eval4(P,p))
 add_eval(lambda P:P[-1])
 for h in hs:
  for a,b in [(1,0),(0,1),(1,1)]:add_eval(lambda P,h=h,a=a,b=b:(lambda r:(r[0] if a else 0)^(r[1] if b else 0))(rem2(P,h)))
 assert len(forms)==42
 return solve_gamma(forms)
def all_schemes():
 hs=[(a,b) for a in range(4) for b in range(4) if all(gf4(x,x)^gf4(b,x)^a for x in range(4))];assert len(hs)==6
 return [(h,scheme(h)) for h in combinations(hs,3)]
if __name__=='__main__':
 import json
 z=all_schemes();json.dump(z,open('crt_schemes.json','w'));print('verified',len(z),'rank-42 GF4-CRT decompositions,',len(z)*144,'binary basis pairs')
