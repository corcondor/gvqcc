"""Resolve the final shared factor in the quadratic output. See README."""
from solve import *
from theorem import rem,quad
def go():
 out=Path('plane.in').read_text().splitlines()
 n,k=map(int,out[0].split())
 rows=[sum(int(a)<<(64*i) for i,a in enumerate(line.split())) for line in out[1:]]
 X=rows[:n];free=rows[n:n+k];A,U,F,t=rows[n+k:]
 L=coset(0,X[1:]);solutions=[];count=0
 for line in Path('candidates.log').read_text().splitlines():
  if not line.startswith('candidate'):continue
  b,d,r=map(int,line.split()[1:]);count+=1
  u=U^(L[b]&t)^((X[6]^L[b])&L[d]);B=X+[u];ell=xorlist(B,vec(r))
  assert solve(mat(free+[u&x for x in X+[F]])[0],A&ell)!=None
  Qb=quad(B);base=mat(Qb)[0];target=rem(base,F)
  relaxed=mat(Qb+[ell&z for z in Qb])[0]
  R,K=mat([rem(relaxed,A&ell&x) for x in B])
  ms=coset(solve(R,rem(relaxed,F)),K)
  found=0
  for m in ms:
   factor=xorlist(B,vec(m))
   for delta in [0,1]:
    l=ell^(X[0] if delta else 0)
    C,_=mat([rem(base,l&factor&w)for w in B])
    z=solve(C,target^rem(base,A&ell&factor))
    if z!=None:
     assert solve(base,F^(factor&((A&ell)^(l&xorlist(B,vec(z))))))!=None
     solutions.append((b,d,r,m,delta,z));found+=1
  print(b,d,r,'remaining masks',len(ms),'exact factorizations (one representative per mask and offset)',found)
 print('candidates',count,'factorization witnesses',len(solutions))
 print('first witnesses',solutions[:8])
if __name__=='__main__':go()
