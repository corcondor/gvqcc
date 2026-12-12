"""Check the winning equation and the boundary of the reversible block without calling the search."""
from place import *
from screen import mat
from hashlib import sha256
path=json.loads(Path('paths.json').read_text())[293]
U=values(path)
assert all(U[j]==L[j] for j in range(22) if j not in (14,16,18))
print('XOR differences from old hidden columns on 768 words',
      [(j,(U[j]^B[j]).bit_count())for j in (14,16,18)])
print('trace dimensions old, new, union',len(trim(B)),len(trim(U)),len(trim(B+U)))
assert len(trim(B+U))>22
m,F=next(plans(U,1925))
assert [TAGS[j]for j in inds(m)]==[10,16]
print('first erased B10, combined directions',[TAGS[j]for j in inds(m)])
print('basis after B21, in slot indices, 2 and 5 are transformed')
for i,t in enumerate(F):print(i,inds(solve(basis(U)[0],t)))
V=Y0+extra(U,1925)
assert len(V)==15 and V+[B[1]]==F[:16]
for j in range(20,15,-1):
 assert solve(basis(quad(F[:j]))[0],F[j])!=None
assert len(closure(Y0,V))==len(V)
print('five quadratic erasures then a single sign, then four quadratic erasures')
for a,b,d in [(8,16,6),(32,32792,5),(64,119388,4),(None,None,3)]:
 G=mat(tuple(V),d-1)
 assert rem(G,B[1])!=0 and rem(mat(tuple(V),d),B[1])==0
 print('dimension',len(V),'minimum degree',d,'rank at previous degree',len(G),'augmented',len(G)+1)
 if a:V.append(lin(V,a)&lin(V,b))
r=B[1]^(lin(V,8320)&lin(V,99064)&lin(V,132000))
u=solve(basis(quad(V))[0],r)
assert u!=None and lin(quad(V),u)==r
print('remaining quadratic in indexed controls', [p for i,p in enumerate((i,j)for i in range(len(V))for j in range(i,len(V)))if (u>>i)&1])
print('PASS 768 Boolean rows, exact integer arithmetic')
