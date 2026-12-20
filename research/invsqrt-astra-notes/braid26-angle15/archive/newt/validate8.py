"""Convert gate-local parity expansions into Z/8 monomial coefficients.
No phase carries between distinct HMR monomials. Packed vectors cover all inputs.
Call from directory containing the target binary and its generated *_abs.py file.
"""
from pathlib import Path
import sys,time
name=sys.argv.pop(1)
source=Path(name+'_abs.py').read_text()
exec(source[:source.index('def phase(v,m):')])
def add(a,b):
 if not a:return b
 if not b:return a
 if a is b:return {}
 c=a.copy()
 for k,v in b.items():
  w=c.get(k)
  if w is None:
   if v:c[k]=v
  elif w==v:c.pop(k)
  else:c[k]=v^w
 return c
def mul(a,b):
 if not a or not b:return {}
 if a is b:return a
 if a==I:return b
 if b==I:return a
 c={}
 # Many controlled CXs have one shared Boolean input vector over several monomials.
 # Compute a vector AND once per pair of distinct coefficients.
 W={}
 for i,x in a.items():
  for j,y in b.items():
   if x is M:z=y
   elif y is M or x is y:z=x
   else:
    if len(a)*len(b)<=3:z=x&y
    else:
     t=(id(x),id(y))
     if t not in W:W[t]=x&y
     z=W[t]
   if not z:continue
   k=i|j;v=c.get(k)
   if v is None:c[k]=z
   elif v==z:c.pop(k)
   else:c[k]=v^z
 return c
def increment(key,value,m):
 if not value or not (m&7):return
 for i in range(3):
  if (m>>i)&1:
   v=value
   for j in range(i,3):
    if not v:break
    u=L[j].get(key,0)
    if u==v:L[j].pop(key,None)
    else:L[j][key]=u^v
    v&=u
from functools import lru_cache
def keys(k):
 while k:yield (k&-k).bit_length()-1;k^=k&-k
@lru_cache(maxsize=2048)
def sparse(v):
 # Classical XOR of monomials over Z/8. Coordinates use unions of
 # controls, at most 3 selected. Higher cardinalities vanish mod 8.
 w=[{0:1},{},{},{}]
 for k in v:
  for i in (3,2,1):
   for a,c in w[i-1].items():w[i][k|a]=w[i].get(k|a,0)+c
 r={}
 for i in (1,2,3):
  for k,x in w[i].items():r[k]=(r.get(k,0)+(-2)**(i-1)*x)%8
 return tuple((k,x)for k,x in r.items()if x)
def phase(v,m):
 m &= 7
 if not m:return
 if m==4:
  for k,x in v.items():increment(k,x,4)
  return
 grp={}
 for k,x in v.items():grp.setdefault(x,[]).append(k)
 sets=[(x,sparse(tuple(keys)))for x,keys in grp.items()]
 r={}
 for n in (1,2,3):
  t=m*(-2)**(n-1)%8
  if not t:break
  for comb in combinations(sets,n):
   mask=reduce(int.__and__,(x[0]for x in comb))
   if not mask:continue
   u={0:t}
   for _,d1 in comb:
    z={}
    for j,k in d1:
     for a,b in u.items():
      v=a|j
      z[v]=(z.get(v,0)+k*b)%8
    u={a:b for a,b in z.items()if b}
   for k,h in u.items():increment(k,mask,h)
print(name,hashlib.sha256(Path(name+'.kmb').read_bytes()).hexdigest(),flush=True)
exec(source[source.index('rot=[]'):])
