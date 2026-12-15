from markerReplay import *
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



def lines(stop):
 for i in range(844,stop):
    if 1240<=i<=1246 or 1345<=i<=1351:continue
    if i in (1239,1344):
        a,b,t=(8,7,35)if i==1239 else (20,7,8)
        yield i,'CCX',[a,b,t];yield i,'CX',[a,t];yield i,'CX',[b,t]
    else:
        p=K[i].split();g=p[0]
        if g in ('CX','X','CCX','HMR','SWAP'):
            assert 'if'not in p and 'q9'not in p
            yield i,g,[int(x[1:])for x in p[1:]]
def dif(x):return ((x>>1)^(3*(x&1)))&3
def sat(stop=4161,goal=None,lim=30000,tag='full',special=False,fast=0):
    s=Model();t0=perf_counter();xx=[1,2,3,4,8,12]
    good=[i for i in range(36)if i not in [13,17,28,14,15,18]]
    for i,g,p,h,q,b in replay(xx,0,844):
        if i==844:X=[v&7 for v in q]
    dx=[[1 if dif(v)>>i&1 else -1 for i in range(2)]for v in X]
    def seq(w):return w+[s.xor(*w)]
    def xxor(a,b):return [s.xor(x,y)for x,y in zip(a,b)]
    def sq(a):return [s.v() for _ in range(2)]
    act={}
    for i,g,p in lines(stop):
        if g=='HMR':dx[p[0]]=[-1,-1]
        if g=='SWAP':u,v=p;dx[u],dx[v]=dx[v],dx[u]
        if g=='CX':u,v=p;dx[v]=xxor(dx[u],dx[v])
        if g!='CCX':continue
        u,v,t=p;a,b=dx[u],dx[v]
        inc=sq(0)
        for j,k,l in zip(seq(a),seq(b),seq(inc)):
            s.S.add_clause([j,k,-l])
        dx[t]=xxor(dx[t],inc);act[i]=inc
    w=[s.v() if i not in (9,13,17,28,30) else -1 for i in range(36)]
    states=[w]+[[s.xor(x,a[h])for x,a in zip(w,dx)]for h in range(2)]
    initial=[row[:]for row in states]
    for i,g,p,h,q,b in replay(xx,0,6587):
        if i<stop or (not h and i!=6587):continue
        if i==stop:
            for z in (9,13,17,28,30):
                assert q[z]&7 in (0,7)
                for row in states:row[z]=1 if q[z]&7 else -1
            initial=[row[:]for row in states]
        if i==6413:
            D=[[z*(-1 if q[k]>>(3+j)&1 else 1) for k,z in enumerate(row)]for j,row in enumerate(states)]
            for k in good:
                s.iff(D[0][k],D[1][k])
                s.iff(D[0][k],D[2][k]*(-1 if special and k in (22,25,29,31)else 1))
            s.S.add_clause([D[0][k]for k in good])
        if i==6587:
            for row in states:s.S.add_clause([row[14]])
            break
        for row in states:
            if g=='X':row[p[0]]*=-1
            if g=='CX':row[p[1]]=s.xor(row[p[1]],row[p[0]])
            if g=='CCX':row[p[2]]=s.xor(row[p[2]],s.prod(row[p[0]],row[p[1]]))
            if g=='HMR':row[p[0]]=-1
            if g=='SWAP':row[p[0]],row[p[1]]=row[p[1]],row[p[0]]
            if g=='CSWAP':raise ValueError()
    print('setup',tag,len(act),s.S.nof_vars(),s.S.nof_clauses(),flush=True)
    if goal is not None:assumptions=[D[0][k]if k in goal else -D[0][k]for k in good]
    else:assumptions=[]
    s.S.conf_budget(lim)
    res=s.S.solve_limited(assumptions=assumptions)
    print('solution',tag,res,'conflicts',s.S.accum_stats()['conflicts'],'time',perf_counter()-t0,flush=True)
    if not res:return
    m=s.S.get_model()
    def val(x):return int(m[abs(x)-1]==x)
    ans0=[[k for k in good if val(q[k])]for q in D]
    print('direction',ans0)
    Y=[sum(val(w[j])<<i for i,w in enumerate(initial))for j in range(36)]
    J={}
    for i,g,p in lines(stop):
        if g=='HMR':X[p[0]]=0
        if g=='SWAP':u,v=p;X[u],X[v]=X[v],X[u]
        if g=='X':X[p[0]]^=7
        if g=='CX':u,v=p;X[v]^=X[u]
        if g=='CCX':
            u,v,t=p
            need=sum(val(x)<<j for j,x in enumerate(act[i]))
            for r,a in [(0,0),(1,0),(0,1),(1,1)]:
               w0=(X[u]^(7*r))&(X[v]^(7*a))
               if dif(w0)==need:break
            else:raise ValueError((i,u,v,t,X[u],X[v],need))
            if r or a:J[i]=[r,a]
            X[t]^=w0
    V=[]
    for j,(v,z)in enumerate(zip(X,Y)):
        assert v^z in (0,7),(j,v,z)
        if v!=z:V.append(j)
    print('J',len(J),'V',V)
    import json
    Path('rediscovered596_'+tag+'.json').write_text(json.dumps(dict(V=V,J=J,D=ans0,X=X,Y=Y,stop=stop)))
    return True
if __name__=='__main__':
 A={0,2,4,5,6,8,10,11,12,19,23,25,27,29,30,31,33,34}
 sat(tag='full',lim=60000)



