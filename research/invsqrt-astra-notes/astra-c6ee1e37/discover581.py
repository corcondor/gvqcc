"""Projection solver. Only these six inputs are used to find control toggles. KMB generation and full-domain verification are independent."""
from formal581 import read,sha
from pathlib import Path
K=['']+read('child484.kmb');assert sha('child484.kmb').startswith('450d89f3')
def replay(xx,raw,stop=18000):
    q=[sum(((x>>j)&1)<<i for i,x in enumerate(xx))for j in range(22)]+[0]*14
    b=[0]*6112;M=(1<<len(xx))-1;u=1;st=[]
    for k,s in enumerate(K[1:stop+1],1):
        w=s.split();g=w[0]
        if g in ('APPEND_TO_REGISTER','REGISTER'):continue
        h=u
        if 'if'in w:h&=b[int(w[-1][1:])];w=w[:-2]
        if g=='PUSH_CONDITION':st.append(u);u=h;continue
        if g=='POP_CONDITION':u=st.pop();continue
        if g=='Z_POW':continue
        p=[int(x[1:])for x in w[1:]]
        yield k,g,p,h,q,b
        if not h:continue
        if g=='BIT_INVERT':b[p[0]]^=1
        if g=='HMR':q[p[0]]=0;b[p[1]]=(raw>>p[1])&1
        if g=='X':q[p[0]]^=M
        if g=='CX':q[p[1]]^=q[p[0]]
        if g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
        if g=='SWAP':i,j=p;q[i],q[j]=q[j],q[i]
        if g=='CSWAP':i,j,l=p;v=q[i]&(q[j]^q[l]);q[j]^=v;q[l]^=v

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

def model(start=844,stop=1504,active=False,full=False,lim=50000,t=3):
 s=Model();xx=[1,2,3,4,8,12];N=len(xx);m0=7;good=[k for k in range(36)if k not in [13,17,28,14,15,18]]
 a={};tm=perf_counter()
 V=[s.v() if j not in (13,17,28,30) else -1 for j in range(36)]
 for i,g,p,h,q,b in replay(xx,0,7140):
  if i==start:Ts=[[1 if v>>j&1 else -1 for v in q]for j in range(t)]
  if i==stop:
     assert q[22]&63==7
     for row in Ts:
        for j,v in enumerate(V):row[j]=s.xor(row[j],v)
  if i==6413:
    out=[[z*(-1 if q[k]>>(3+j)&1 else 1) for k,z in enumerate(row)]for j,row in enumerate(Ts)]
    for k in good:
      s.iff(out[0][k],out[1][k])
      if full:s.iff(out[0][k],out[2][k])
    s.S.add_clause([out[0][i]for i in good])
  if i==6587:
     for row in Ts:s.S.add_clause([row[14]])
     break
  if i<start or not h:continue
  if i<stop and (q[22]&63)==7 and g=='CCX' and 22 not in p:a[i]=(s.v(),s.v())
  for row in Ts:
   if g=='X':row[p[0]]*=-1
   if g=='CX':row[p[1]]=s.xor(row[p[1]],row[p[0]])
   if g=='CCX':
     x,y=a.get(i,(-1,-1))
     row[p[2]]=s.xor(row[p[2]],s.prod(s.xor(row[p[0]],x),s.xor(row[p[1]],y)))
   if g=='HMR':row[p[0]]=-1
   if g=='SWAP':row[p[0]],row[p[1]]=row[p[1]],row[p[0]]
   if g=='CSWAP':raise ValueError()
 print('case',start,stop,active,full,s.S.nof_vars(),len(a),flush=True)
 s.S.conf_budget(lim)
 res=s.S.solve_limited(assumptions=[]if active else [-x for x in V])
 print('result',res,s.S.accum_stats()['conflicts'],perf_counter()-tm)
 if not res:return
 m=s.S.get_model()
 def val(v):return int(m[abs(v)-1]==v)
 print('output',[tuple(k for k in good if val(row[k]))for row in out],flush=True)
 ans=[[j for j,x in enumerate(V)if val(x)],{k:[val(y)for y in w]for k,w in a.items()if any(val(y)for y in w)}]
 print('sol',ans)
 Path('hit574_%d_%d_%d.txt'%(stop,active,full)).write_text(str(ans))

 return ans
if __name__=='__main__':
 from kq581Build import V,J
 ans=model(stop=1504,active=True,full=False,lim=120000)
 if not ans: print('Solver did not find the control toggles under the budget. Use saved V,J in kq581Build.py.')
 elif ans==[V,J]: print('PASS reproduced archived controls')
 else: print('Solver found an alternative projection; requires fresh physical synthesis, do not mix with the archived controls.')

