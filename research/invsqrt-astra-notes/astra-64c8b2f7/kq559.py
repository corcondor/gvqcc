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
def model(start=4554,require=True,maxvar=1,sector=None):
 s=Model();positions=[14,4,5,6,7,8,9,10,11,12,13,15]
 xx=list(positions);N=len(xx);M=(1<<N)-1
 Ts=[[-1]*36 for _ in xx]
 a=[[s.v() if j not in (13,17,28,30,23) else -1 for j in range(36)]for row in xx]
 t0=perf_counter()
 for i,g,p,h,q,b in replay(xx,0,6587):
  if i==4554:pass
  if i==start:
   for j,row in enumerate(Ts):
    for k,w in enumerate(q):row[k]=a[j][k]*(-1 if w>>j&1 else 1)
  if i==6413:
    good=[k for k in range(36)if k not in [13,17,28,14,15,18]]
    # require old parent 1..15 distinguishable, total at most 1 or 2 directions after update
    D=[[s.v()for k in good]];dd=[v if j==24 else -v for v,j in zip(D[0],good)]
    for d in D:s.S.add_clause(d)
    for j,row in enumerate(Ts):
      b1=[1]
      s.S.add_clause(b1)
      for k0,k in enumerate(good):
       x=row[k]*(-1 if ((q[k]>>j&1)^(k==24)^(j==0 and k in [22,25,29,31])) else 1)
       for bit,d in zip(b1,D):
        v=d[k0];s.S.add_clause([-bit,x,-v]);s.S.add_clause([-bit,-x,v])
    if sector:
     for r in sector:s.S.add_clause([a[r]])
  if i==6587:
   if require:
    for row in Ts:s.S.add_clause([row[14]])
   break
  if i<start or not h:continue
  for row in Ts:
   if g=='X':row[p[0]]*=-1
   if g=='CX':row[p[1]]=s.xor(row[p[1]],row[p[0]])
   if g=='CCX':row[p[2]]=s.xor(row[p[2]],s.prod(row[p[0]],row[p[1]]))
   if g=='HMR':row[p[0]]=-1
   if g=='SWAP':row[p[0]],row[p[1]]=row[p[1]],row[p[0]]
   if g=='CSWAP':raise ValueError()
 print('vars',s.S.nof_vars(),'clauses',s.S.nof_clauses(),'time',perf_counter()-t0,flush=True)
 for i in range(3):
  s.S.conf_budget(50000)
  res=s.S.solve_limited(assumptions=dd if i==0 else [])
  print('test',i,res,s.S.accum_stats()['conflicts'],'seconds',perf_counter()-t0,flush=True)
  if not res:
   if i==0:continue
   break
  m=s.S.get_model();print('sol',[j for j,x in zip(good,D[0])if m[abs(x)-1]==x],[[j for j,x in enumerate(v)if m[abs(x)-1]==x]for v in a],flush=True)
  s.S.add_clause([-m[abs(x)-1]for x in D[0] if x!=-1])
if __name__=='__main__':model(require=False);model(require=True)


