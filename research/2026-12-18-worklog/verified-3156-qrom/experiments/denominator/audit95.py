from cols import *
from pysat.solvers import Cadical195
from itertools import combinations
import time
def rem(v,b):
 for x,m in sorted(b.values(),reverse=True):
  if v>>(x.bit_length()-1)&1:v^=x
 return v
def test(B,f):
 b=reduction(B)[0]
 pairs=list(combinations(range(1,len(B)),2))
 cols=[rem(B[i]&B[j],b)for i,j in pairs]
 rhs=rem(f,b)
 # Form independent binary row equations for the decomposable alternating matrix.
 rows=[sum(((v>>k)&1)<<i for i,v in enumerate(cols+[rhs]))for k in range(383)]
 num=len(cols)
 eq=list(reduction(rows)[0].values())
 clauses=[];n=2*(len(B)-1)
 def var():
  nonlocal n
  n+=1;return n
 def And(a,b):
  c=var();clauses.extend([[-a,-b,c],[a,-c],[b,-c]]);return c
 def Xor(a,b):
  c=var();clauses.extend([[-a,-b,-c],[-a,b,c],[a,-b,c],[a,b,-c]]);return c
 p=[Xor(And(i,j+len(B)-1),And(j,i+len(B)-1)) for i,j in pairs]
 for r,m in eq:
  vs=[v for i,v in enumerate(p)if r>>i&1]
  if not vs:
   if r>>num:clauses.append([])
   continue
  t=vs[0]
  for y in vs[1:]:t=Xor(t,y)
  clauses.append([t if r>>num&1 else -t])
 # Choose the first nonzero row of (alpha,beta) to be (1,0).
 for i in range(1,len(B)):
  clauses.append([-(i+len(B)-1)]+list(range(1,i)))
 with Cadical195(bootstrap_with=clauses) as sat:
  ok=sat.solve()
  return len(eq),len(clauses),ok
for i,line in enumerate(open('near.out'),1):
 m,n,r,*h,a=map(int,line.split()[1:]);B=[lift(x)for x in h]+X[6:8]+[(lift(a)^X[6])&(lift(a)^X[7])]+[ev(j,D[3:])for j in(m,n,r)]
 assert [m,n,r]==[2,4,8]
 assert rank(B)==16 and rank(quad(B+D[:2]+[sum(((x>>i)&1)<<j for j,x in enumerate(z))for i in(13,14)]))==rank(quad(B))+70
 ext=D[:2]+[sum(((x>>i)&1)<<j for j,x in enumerate(z))for i in(13,14)]
 assert rank(quad(B+ext)+[D[3]])==rank(quad(B)+[D[3]])+70
 t=time.perf_counter();u,v,ok=test(B,D[3]);print(i,'equations',u,'clauses',v,'status',('SAT'if ok else 'UNSAT'),'sec',round(time.perf_counter()-t,3),flush=True)
