"""Exact GF(2) audit of the supplied 52-row G6 table; no KMB equivalence claim."""
import re, json, itertools
from collections import Counter
from pathlib import Path
root=Path(__file__).resolve().parent
s=(root/'proofs_13527/spec_G6.h').read_text()
O=int(re.search(r'ONE_M = (\d+)',s)[1]); X=list(map(int,re.findall(r'(\d+)ULL',s.split('X_G[6] = {')[1].split('}')[0]))); G=int(re.search(r'G_TARGET = (\d+)',s)[1]); n=O.bit_count()
rows=[sum(((x>>r)&1)<<j for j,x in enumerate(X)) for r in range(n)]
assert len(set(rows))==n==52
M=[O]*64
for i in range(1,64):
 b=i&-i; M[i]=M[i^b]&X[b.bit_length()-1]
def elim(cols):
 piv={}; ker=[]
 for j,v in cols:
  c=1<<j
  while v:
   b=v.bit_length()-1
   if b not in piv:piv[b]=(v,c);break
   w,d=piv[b];v^=w;c^=d
  if not v:ker.append(c)
 return piv,ker
def rem(v,piv):
 c=0
 for b,(w,d) in sorted(piv.items(),reverse=True):
  if v>>b&1:v^=w;c^=d
 return v,c
def poly_table(c):
 return sum((sum((c>>m)&1 for m in range(64) if m&t==m)&1)<<t for t in range(64))
C,P,K,U,V,D=X
assert K&(O^V)&(O^C^P^U)==0
stats={}
for k in range(7):
 p,ker=elim((j,v) for j,v in enumerate(M) if j.bit_count()<=k)
 r,c=rem(G,p);stats[k]={'rank':len(p),'kernel_dimension':len(ker),'contains_target':r==0}
p,ker=elim((j,v) for j,v in enumerate(M) if j.bit_count()<=4);r,c=rem(G,p);assert not r and len(ker)==6
(root/'degree4.h').write_text('#include <cstdint>\nstatic const uint64_t BASE='+str(poly_table(c))+'ULL;\nstatic const uint64_t KER[6]={'+','.join(str(poly_table(k))+'ULL' for k in ker)+'};\n')
def dual4(c):
 a=[0]*6
 for m in range(64):
  if m.bit_count()==4 and c>>m&1:
   i,j=[i for i in range(6) if not (m>>i&1)];a[i]^=1<<j;a[j]^=1<<i
 return len(elim(enumerate(a))[0])
counts=Counter()
for bits in range(64):
 cc=c
 for i,k in enumerate(ker):
  if bits>>i&1:cc^=k
 counts[dual4(cc)]+=1
assert counts=={4:64}
a,b,c,d,e,f=P,C^K,C^V,U,V,C^D
L=(b^c)&(O^a);R=((d^f)&(e^f))^d^e^f
assert G==e^(b&(c^L)&(O^f))^((f^L)&R)
# Explicit rank-three completion, checked on the supplied rows.
row_masks=[76,76,205,76,194,76,67,67]
for i in range(n):
 x=sum(((v>>i)&1)<<j for j,v in enumerate((a,b,c,d,e,f)))
 assert ((row_masks[x&7]>>(x>>3))&1)==((G>>i)&1)
assert len(elim((i,x|256) for i,x in enumerate(row_masks))[0])==3
print(json.dumps({'rows':n,'missing':sorted(set(range(64))-set(rows)),'degree':stats,'quartic_dual_rank_histogram':dict(counts),'rank3_basis_masks':[2,5,17,8,16,33],'rank3_completion_row_masks':row_masks,'explicit_factorization_pass':True},indent=2))
