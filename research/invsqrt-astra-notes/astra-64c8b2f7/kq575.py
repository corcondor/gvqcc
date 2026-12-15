from kq485 import *
from pysat.solvers import Solver
from itertools import count
from time import perf_counter
class Model:
 def __init__(self):
  self.S=Solver(name='cadical195')
  self.n=count(1);self.S.add_clause([self.v()]);self.tmp={}
 def v(self):return next(self.n)
 def iff(self,a,b):self.S.add_clause([-a,b]);self.S.add_clause([a,-b])
 def xor(self,a,b):
  if a==b:return -1
  if a==-b:return 1
  if abs(a)==1:return -a*b
  if abs(b)==1:return -b*a
  u,v=sorted([abs(a),abs(b)]);k=(0,u,v)
  if k not in self.tmp:
   t=self.tmp[k]=self.v()
   for l in [[u,v,-t],[-u,v,t],[u,-v,t],[-u,-v,-t]]:self.S.add_clause(l)
  return self.tmp[k]*(1 if a*b>0 else -1)
 def prod(self,a,b):
  if a==b:return a
  if a==-b or -1 in (a,b):return -1
  if a==1:return b
  if b==1:return a
  u,v=sorted([a,b]);k=(1,u,v)
  if k not in self.tmp:
   t=self.tmp[k]=self.v()
   for l in [[-u,-v,t],[u,-t],[v,-t]]:self.S.add_clause(l)
  return self.tmp[k]

def image(start,mod=844):
 D=[0]*36;events=[]
 for i,g,p,h,q,b in replay(range(1,4),0,start):
    if i==start:break
    if i<mod or not h:continue
    if g=='CCX':
       D[p[2]]^=1<<len(events);events.append(i)
    if g=='CX':D[p[1]]^=D[p[0]]
    if g=='SWAP':D[p[0]],D[p[1]]=D[p[1]],D[p[0]]
    if g=='HMR':D[p[0]]=0
 cols=[sum((x>>i&1)<<j for j,x in enumerate(D))for i in range(len(events))]
 return [v[0]for v in basis(cols).values()]
def test(start,focus,src):
 s=Model(); t0=perf_counter()
 good=[k for k in range(36) if k not in [13,17,28,14,15,18]]
 xx=[focus,4*focus,src,4*src]
 for i,g,p,h,q,b in replay(xx,0,6413):
  if i==start:
    rr=image(start);v=[s.v()for _ in rr]
    A=[reduce(s.xor,[x for x,r in zip(v,rr)if r>>j&1],-1)for j in range(36)]
    row=[a*(-1 if (x&1) else 1)for a,x in zip(A,q)]
  if i==6413:
    for j in good:s.S.add_clause([row[j] if (q[j]>>1).bit_count()&1 else -row[j]])
    break
  if i<start or not h:continue
  if g=='X':row[p[0]]*=-1
  if g=='CX':row[p[1]]=s.xor(row[p[1]],row[p[0]])
  if g=='CCX':row[p[2]]=s.xor(row[p[2]],s.prod(row[p[0]],row[p[1]]))
  if g=='HMR':row[p[0]]=-1
  if g=='SWAP':row[p[0]],row[p[1]]=row[p[1]],row[p[0]]
  if g=='CSWAP':raise ValueError()
 s.S.conf_budget(50000)
 res=s.S.solve_limited();print('t',start,'x',focus,'want',src,res,s.S.accum_stats()['conflicts'],round(perf_counter()-t0,2),end=' ')
 if res:
    m=s.S.get_model();print([j for j,x in enumerate(A)if m[abs(x)-1]==x])
 else:print()
if __name__=='__main__':
 for start in [1504,1599,1707]:
   r=image(start);print(start,len(r),[axes(q)for q in r])
   for focus,src in [(1,2),(2,1),(1,3),(2,3)]:test(start,focus,src)
