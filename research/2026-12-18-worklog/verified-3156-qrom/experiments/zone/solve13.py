"""13 gated data products on V without q15. Exact truth table on nested bases."""
from collect import *
from pysat.solvers import Cadical195
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool
from time import monotonic
from os import environ
limit=int(environ.get('BUDGET','80000'));mode=environ.get('MASKS','C8')
K=14 if environ.get('KNOWN')=='1' else 13
s=Cadical195()
pool=IDPool()
fresh=pool.id
one=fresh();s.add_clause([one])
def And(a,b):
 if a in (one,-one):return b if a==one else -one
 if b in (one,-one):return a if b==one else -one
 v=fresh()
 s.add_clause([-v,a]);s.add_clause([-v,b]);s.add_clause([v,-a,-b])
 return v
def Xor(a,b):
 if a in (one,-one):return -b if a==one else b
 if b in (one,-one):return -a if b==one else a
 v=fresh();s.add_clause([a,b,-v]);s.add_clause([-a,-b,-v]);s.add_clause([-a,b,v]);s.add_clause([a,-b,v]);return v
def parity(vals):return reduce(Xor,vals,-one)
def card(v,n,eq=False):
 c=(CardEnc.equals if eq else CardEnc.atleast)(v,bound=n,encoding=EncType.seqcounter,vpool=pool)
 s.append_formula(c.clauses)
def order_when_disjoint(A,B,g):
 less=-g
 for a,b in zip(A,B):
  s.add_clause([-less,-a,b]);less=And(less,-Xor(a,b))
flags={'C6':[enc(A[48444][k])for k in (13,17,28,29,9,25)],'C8':[enc(Q[k])for k in (13,17,8,9,25,28,30,31)],'C10':[enc(z)for z in f[:-1]]}[mode]
ort=[]
for vv in orth(flags):
 if vv not in span(ort):ort.append(vv)
C=[[-one]*K]+[[fresh()for _ in range(K)]for r in range(10)]
for j in range(K):
 if K==13:s.add_clause([C[1][j],C[2][j]])
 for u0 in ort:
  s.add_clause([-parity(C[1+l][j]for l in loc(u0))])
for a,b in combinations(range(11),2):
 t0=T[a]+T[b]
 dr=rk([w&0xfffff for w in t0])-rk([w&1023 for w in t0])
 card([Xor(A1,A2)for A1,A2 in zip(C[a],C[b])],dr,K==13 and b<=2)
coef=[[fresh()for h in range(10)]for _ in range(K)]
gamma=[[fresh()for _ in range(k)]for k in range(K)]
out=[[fresh()for _ in range(K)]for r in range(10)]
if K==14:
 def force(row,t):
  for j,z in enumerate(row):s.add_clause([z if t>>j&1 else -z])
 for r,m in zip(C,old):force(r,m)
 for r,m in zip(gamma,G):force(r,m)
 for r,m in zip(coef,S):force(r,sum(((z&m).bit_count()&1)<<h for h,z in enumerate(X)))
 for r,m in zip(out,trn(D,10)):force(r,m)
for j in range(K-1 if K==13 else 0):
 order_when_disjoint([col[j]for col in C[1:]]+coef[j],[col[j+1]for col in C[1:]]+coef[j+1],gamma[j+1][j])
for h,t in enumerate(X):
 z=sw(t)
 for r in range(1,11-h):
  z=mulz(z)
  PS=[]
  for k in range(K):
   w=parity(And(y,x)for x,y in zip(PS,gamma[k]))
   PS.append(And(C[r][k],Xor(coef[k][h],w)))
  for bit,row in enumerate(out):
   d0=parity(And(y,x)for x,y in zip(PS,row))
   s.add_clause([d0 if (z^sw(t))>>bit&1 else -d0])
print('mode',mode,'K',K,'vars',s.nof_vars(),'clauses',s.nof_clauses(),'budget',limit,flush=True)
s.conf_budget(limit)
res=s.solve_limited()
print('status',res,'stats',s.accum_stats(),flush=True)
if res:
 M0=set(s.get_model())
 def val(row):return sum(int(z in M0)<<i for i,z in enumerate(row))
 print('masks',[val(c)for c in C]);print('S',[val(c)for c in coef]);print('G',[val(c)for c in gamma]);print('D',[val(c)for c in out])
