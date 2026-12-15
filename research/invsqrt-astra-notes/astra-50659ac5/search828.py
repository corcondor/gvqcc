"""Optional SAT recreation of the two normalized branch programs; not required for exact rebuild."""
from rebuild828 import *
from pysat.solvers import Solver
from time import perf_counter
from itertools import count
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


def circ(lo,hi):
 for i in range(lo,hi):
   w=K[i].split();g=w[0]
   if g in ('CX','CCX','X','HMR','SWAP','Z_POW','CSWAP'):
     assert 'if'not in w
     yield i,g,[int(t[1:])for t in w[1:] if t.startswith('q') or t.startswith('b')]
def step(s,g,p,row):
 if g=='X':row[p[0]]=-row[p[0]]
 if g=='CX':row[p[1]]=s.xor(row[p[0]],row[p[1]])
 if g=='HMR':row[p[0]]=-1
 if g=='CCX':
    a,b,c=p;row[c]=s.xor(row[c],s.prod(row[a],row[b]))
 if g=='SWAP':
    a,b=p;row[a],row[b]=row[b],row[a]
 if g=='CSWAP':
    a,b,c=p;d=s.prod(row[a],s.xor(row[b],row[c]));row[b]=s.xor(row[b],d);row[c]=s.xor(row[c],d)
def targetset812(x,hi=7538,allx=7,status=1,flip=0):
 lo=5193;xx=range(1,allx+1)
 p=tr(K,xx,[lo,hi])
 mdl=Model();w=1<<(x-1)
 row=[(1 if a&w else -1)if j in (9,13,17,28,30,18)else mdl.v() for j,a in enumerate(p[lo])]
 row[30]=2*status-1;row[9]=1;row[18]*=(-1)**flip
 ini=row[:]
 for i,g,p1 in circ(lo,hi):step(mdl,g,p1,row)
 for j in range(36):mdl.iff(row[j],1 if p[hi][j]&w else -1)
 out=[]
 while mdl.S.solve():
   m=mdl.S.get_model()
   out.append(sum((m[abs(u)-1]==u)<<j for j,u in enumerate(ini)))
   mdl.S.add_clause([u if m[abs(u)-1]!=u else -u for u in ini if abs(u)>1])
 mdl.S.delete();return out

def tail(start,end):
 flat=[1<<j for j in range(36)];n=36
 for i,g,p in circ(start,end):
    if g=='CX':flat[p[1]]^=flat[p[0]]
    if g=='CCX':flat[p[2]]^=1<<n;n+=1
    if g=='CSWAP':flat[p[2]]^=1<<n;flat[p[1]]^=1<<n;n+=1
    if g=='HMR':flat[p[0]]=0
    if g=='SWAP':a,b=p;flat[a],flat[b]=flat[b],flat[a]
 _,null=linear([y>>36 for y in flat],0)
 return [(b,dot(b,flat))for b in null]
def lit(x):return 2*int(x)-1
def norm(z):return z^(127 if z&1 else 0)
def ax(row,v,s):return reduce(s.xor,[row[k]for k in sl(v)],-1)
def ins(s,a,b,x,y):
 # ab XOR x a XOR y b
 if a==-1 and b==-1:return -1
 if b==-1:return s.prod(x,a)
 if a==-1:return s.prod(y,b)
 if a==b:return s.prod(a,-s.xor(x,y))
 if a==-b:return s.xor(s.prod(x,a),s.prod(y,b))
 t=s.v();z=s.xor(x,y)
 s.S.add_clause([a,b,-t])
 for j,k,w in ((a,-b,y),(-a,b,x),(-a,-b,-z)):
   s.S.add_clause([j,k,w,-t]);s.S.add_clause([j,k,-w,t])
 return t
def pre(k=K):
 # k0 marker P0=[1..7], extend to entire 15 rows by substituting q31
 t=tr(K,range(1,16),[235,4802,5186,5193])
 Tfile=Path('rows818.json')
 if not Tfile.exists():
    a=[[targetset812(x,allx=15,status=z)for x in range(1,16)]for z in [0,1]];Tfile.write_text(json.dumps(a))
 else:a=json.loads(Tfile.read_text())
 return t,a
def setup(lin,inv=0,tbl=None):
 t,a=pre()if tbl==None else tbl
 u=sum(((x&lin).bit_count()&1)<<j for j,x in enumerate(range(1,16)))^((32767)if inv else 0)
 # marked P'=I?~parity(lin), q31=P', old q31=M, old q22=P
 z=t[235][:];old=P0;new=32767^u
 for i in (20,2,3):z[i]^=old^new
 for i in (20,2,1,31):z[i]^=new^7
 assert z[31]==new
 tq=t[4802][15]^old^new
 tflags=[tq,t[5186][18] ^ ((u^0x7f80)&(t[4802][15]^0x7f80))]
 return z,u,tflags
def project(z,S):return sum(((z>>x)&1)<<j for j,x in enumerate(S))
def prefix(s,xx,Z,lo,hi,t0):
 rows=[[lit((a^(-(a&1)))>>j&1) for a in Z]for j in xx]
 u={}
 for i,g,p in circ(lo,hi):
  if g=='X':continue
  if g in ('CCX','CSWAP'):
    a,b,c=p;x,y=s.v(),s.v();u[i]=[x,y]
    for row in rows:
      aa=row[a];bb=row[b]if g=='CCX' else s.xor(row[b],row[c])
      z=ins(s,aa,bb,x,y);row[c]=s.xor(row[c],z)
      if g=='CSWAP':row[b]=s.xor(row[b],z)
  elif g=='Z_POW':
   assert i==4801
   pass
  else:
   for row in rows:step(s,g,p,row)
 return rows,u

def test(lin,bit=0,hi=904,tbl=None,cc=1,budget=5000,keep=None,tn=True):
 t,a=pre()if tbl==None else tbl;z,u,tq=setup(lin,tbl=(t,a))
 S=[x for x in range(15)if (u>>x&1)==bit]
 Z=[project(v,S)for v in z]
 T=[a[cc][x]for x in S]
 if not all(T):return False
 s=Model()
 rows,u0=prefix(s,list(range(1,len(S))),Z,235,hi,project(tq[0],S));req=tail(hi,5173)
 # constraints
 e=[]
 for b,c in req:
    bitsets=[set((v&b).bit_count()&1 for v in w)for w in T]
    if all(len(gs)==1 for gs in bitsets):
      for row,gs in zip(rows,bitsets[1:]):s.iff(ax(row,c,s),lit(next(iter(gs))^next(iter(bitsets[0]))))
    else:e.append((b,c))
 if e:
  sel=[]
  for j,w in enumerate(T):
    zids=[s.v()for _ in w];s.S.add_clause(zids);sel.append(zids)
  for b,c in e:
    m=s.v()
    for row,ids,w in zip([[-1]*36]+rows,sel,T):
       v=s.xor(ax(row,c,s),m)
       for idx,rv in zip(ids,w):s.S.add_clause([-idx,v*lit((rv&b).bit_count()&1)])
 s.S.conf_budget(budget);ok=s.S.solve_limited()
 if ok and keep:
    m=s.S.get_model();value=lambda v:int(m[abs(v)-1]==v)
    obj=dict(lo=235,hi=hi,lin=lin,bit=bit,S=S,cc=cc,keys={i:list(map(value,h))for i,h in u0.items()},out=[sum(value(s0)<<k for k,s0 in enumerate([1]*36))])
    if e:obj['out']=[next(v for idx,v in zip(z,w)if value(idx))for z,w in zip(sel,T)]
    Path(keep).write_text(json.dumps(obj))
 s.S.delete();return ok

if __name__=='__main__':
 T=pre()
 for b in [0,1]:
    ok=test(12,b,5173,T,1,50000,keep='search_%d.json'%b)
    print('branch',b,'SAT',ok)
    if ok:
       z=json.loads(Path('search_%d.json'%b).read_text())
       print('same assignment as the released solver?',z==json.loads(Path('res821_%d.json'%b).read_text()))
 if all(Path('search_%d.json'%b).is_file()for b in [0,1]):
    h,loc=mkdata('search')
    print('prefix maps all 15 rows into the original intermediate state; time-dependent T/S and HMR verification still required for any different SAT solution')

