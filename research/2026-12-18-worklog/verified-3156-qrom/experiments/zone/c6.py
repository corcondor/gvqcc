"""Exact count of C6 cut profiles for a 13-product V shift without q15."""
from collect import *
from itertools import combinations_with_replacement, product
edges=[(0,1),(0,2),(1,2),(1,3),(1,4),(2,3),(2,4),(2,6),(3,4)]
d=[]
for i,j in edges:
 rows=T[i]+T[j]
 d.append(rk([w&0xfffff for w in rows])-rk([w&1023 for w in rows]))
print('edges',edges,'d',d)
C6=[enc(A[48444][j])for j in (13,17,28,29,9,25)]
assert rk(C6)==6
Z=sorted({v&0b1011111 for v in span(C6)})
assert len(Z)==16 and all((m&90).bit_count()%2==0 for m in Z)
print('masks',Z)
blocks=[]
for typ,count in [(2,5),(4,4),(6,4)]:
 vals=[m for m in Z if (m&6)==typ]
 assert len(vals)==4
 blocks.append([tuple(sum((m>>i^m>>j)&1 for m in masks) for i,j in edges)for masks in combinations_with_replacement(vals,count)])
survive=[0]*10
for a,b,c in product(*blocks):
 survive[0]+=1
 for j in range(9):
  if a[j]+b[j]+c[j]<d[j]:break
  survive[j+1]+=1
print('survivors',survive)
assert survive[0]==68600 and not survive[-1]
