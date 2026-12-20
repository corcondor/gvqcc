"""Independent local phase audit: no randomized simulations and no generator calls."""
from pathlib import Path
import kickmix as km, numpy as np, hashlib, sys
from fractions import Fraction
from itertools import product
from collections import Counter
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
root=Path('../archive/dac_final')
parent=root/'R22.kmb'
child=Path('Braid26.kmb')
assert sha(parent)=='71926f8cd741d8d6003c2d9598e6d8c1f826bc5c8ea3a2c23383f260390962d7'
print(sha(parent),sha(child))
old=['']+str(km.Circuit.from_file(str(parent))).splitlines()
new=['']+str(km.Circuit.from_file(str(child))).splitlines()
N=3133452
gv=[2201+12*i for i in range(12)]
coin=[2204,2206,2205,2203,2215]
K=[i for i,s in enumerate(old)if 20000<i<21709 and s.startswith('CCZ q35 ')]
assert len(K)==12
# Reconstruct data at the physical cut with independent symbols for each HMR.
source=Path('../archive/dac_final/R22_abs.py').read_text().replace("Path('R22.kmb')","Path('../archive/dac_final/R22.kmb')")
ns={}
exec(source[:source.index('rot=[]')],ns)
assert ns['d']==old and ns['N']==N
snap=[];bo=[];marks={}
for j,op,args,q,b,g,h in ns['trace']():
 if j in K:
  assert all(not(set(u)-{0})for u in q) and q[7]==q[9]=={}
  snap.append([u.get(0,0)for u in q]+[(1<<N)-1])
  for m in gv[:len(snap)]+coin:
   if m in gv or len(snap)>=3:
    assert len(b[m])==1 and next(iter(b[m].values()))==ns['M'] and next(iter(b[m])).bit_count()==1
    assert b[m]==marks.setdefault(m,b[m])
assert len(set(next(iter(x)) for x in marks.values()))==17
def linear(q,t):
 y=0
 while t:y^=q[(t&-t).bit_length()-1];t&=t-1
 return y
def basis(q):
 def red(y,c=0):
  while y and y.bit_length() in piv:
   f,w=piv[y.bit_length()];y^=f;c^=w
  return y,c
 piv={}
 for j,y in enumerate(q):
  y,t=red(y,1<<j)
  if y:piv[y.bit_length()]=y,t
 def invert(y):
  r,t=red(y);assert not r and linear(q,t)==y
  return t
 return invert
def triple(j):
 return [int(u[1:])for u in old[j].split()[1:]]
A,B,C=map(list,zip(*[[q[v]for v in triple(j)]for q,j in zip(snap,K)]))
assert all(B[i]^C[i]^C[i+1]==B[i+2]for i in range(10))
print('independent cut values on all',N,'inputs, 10 triple identities, all HMR variables, q7 zero: PASS')
for p,a,b,c in product(range(2),repeat=4):
 assert ((p^a)+(p^b)+(p^c)-(p^a^b)-(p^b^c)-(p^a^c)+(p^a^b^c)-p-4*a*b*c)%8==0
# Execute all 131072 control assignments in parallel. A value is a mask of
# affine variables, not a sampled wire. Compare signed parity coefficients
# mod 8, combining terms that share the identical 37-bit support.
n=1<<17
z=np.zeros(n,dtype=np.int64);one=z+1
bits={m:np.arange(n,dtype=np.int64)>>i&1 for i,m in enumerate(gv+coin)}
bits0={m:v.copy()for m,v in bits.items()}
for m in range(6135,6200):bits[m]=z.copy()
enabled=bits[gv[0]]|bits[gv[1]]|(bits[gv[2]]&bits[2204]&(1-(bits[2206]&bits[2205]&bits[2203]&bits[2215])))
def compare(items):
 # Pack signed phase into low 4 bits, sort on support, aggregate adjacent equal keys.
 for start in range(0,n,8192):
  s=slice(start,start+8192)
  v=np.sort(np.array([((f[s] if hasattr(f,'shape')else f)*16+(g[s]*m&7))for f,m,g in items]),axis=0)
  acc=z[s].copy();prev=z[s].copy()
  for t in v:
   nxt=t>>4
   if np.any((prev!=nxt)&(prev!=0)&((acc&7)!=0)):raise AssertionError(('phase',start))
   acc=(acc*(nxt==prev))+(t&7);prev=nxt
  assert not np.any((prev!=0)&((acc&7)!=0))
prev0=prev1=0;starts=[];second=z
cnt=z.copy();times=[]
for i,j in enumerate(K):
 q=snap[i];inv=basis(q);a,b,c=[1<<v for v in triple(j)]
 assert all(inv(linear(q,x))==x for x in (a,b,c))
 p=z.copy();masks=[]
 for l,r in enumerate(starts):
  t=inv(A[l]^B[l]);p^=r*t;masks.append(t)
 D=0 if not i else inv(B[i-1]^C[i-1])
 h=bits[gv[i]]
 s=starts[-1] if i else z
 R=p^(s*D);W=R^(second*b)
 # Locate every code change in the child.
 lo=old.index(f'HMR q9 b{gv[i]}')+1;hi=old.index('POP_CONDITION',j)+1
 u=new.index(f'HMR q9 b{gv[i]}')+1;v=new.index(old[hi],u)
 assert old[prev0:lo]==new[prev1:u]
 prev0,prev1=hi,v
 print('window',i,'R22',lo,hi-1,'child',u,v-1,'D',D,'stable masks',masks,flush=True)
 times.append([i,lo,hi-1,u,v-1,D,masks])
 stack=[one];w=z.copy();terms=[];diags={}
 for l in range(u,v):
  row=new[l]
  op,*r=row.split()
  if op=='POP_CONDITION':stack.pop();continue
  g=stack[-1]
  if 'if' in r:
   t=int(r[-1][1:]);assert t not in gv[i+1:] and (t not in coin or i>=2)
   g=g&bits[t];r=r[:-2]
  if op=='PUSH_CONDITION':stack.append(g)
  elif op=='BIT_INVERT':
   t=int(r[0][1:]);assert t>=6135 or t in gv[:i+1]+coin
   bits[t]=bits[t]^g
  elif op in ('CX','X'):
   assert r[-1]=='q7'
   t=int(r[0][1:]) if op=='CX'else 36
   assert t!=7;w^=g*(1<<t)
  elif op=='Z_POW':
   assert r[0]=='q7'
   m=Fraction(r[1])*4;assert m.denominator==1
   terms.append((w.copy(),int(m),g))
   if m%2:cnt+=g
  else:
   assert op in ('Z','CZ','CCZ','NEG')and 'q7'not in r
   lab=' '.join([op]+r)
   diags[lab]=diags.get(lab,z)^g
 assert len(stack)==1 and not np.any(w)
 assert all(np.array_equal(bits[t],f)for t,f in bits0.items())
 exp={}
 for line in old[lo+1:hi-1]:
  exp[line]=exp.get(line,z)^(h if line!=old[j]else h&(1-enabled))
 assert all(np.array_equal(diags.get(t,z),exp.get(t,z))for t in set(diags)|set(exp))
 # A positive term arrives on p, and another on W when the prior hit was active.
 # A fresh term on p=0 contributes identically zero.
 terms.extend([(p,-1,enabled),(W,-1,enabled&(s|second))])
 for t,m in ((a,1),(b,1),(c,1),(a^b,-1),(a^c,-1),(b^c,-1),(a^b^c,1),(0,-1)):
  terms.append((R^t,-m,enabled&h))
 start=h&(1-s);second=h&s;starts.append(start)
 if i<11:
  terms.extend([(p^(start*(a^b)),1,enabled),(p^a^c,1,enabled&start),(R^c,1,enabled&second)])
 compare(terms)
assert old[prev0:]==new[prev1:]
print('whole child diff, all histories, all signed terms mod 8, Clifford gates and q7 restoration: PASS')
print('trigger masks',n,'T added',Fraction(int(cnt.sum()),n),'T distribution',sorted(Counter(cnt).items()))
import json
Path('windows.json').write_text(json.dumps(times))
