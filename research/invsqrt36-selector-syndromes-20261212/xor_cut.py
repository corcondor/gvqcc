"""20-wire embeddings for the 48+4 XOR variants. Original designer Syed Asad Ali.
These are partial gates. Ten extra independent directions remain after the outputs.
"""
from core import *
from place import TAGS,Y0,change,lt
from screen import mat,project
import lift,contextlib,io,sym,hashlib
def dataops():
 e=json.loads(Path('xor_second.json').read_text())
 with contextlib.redirect_stdout(io.StringIO()):
  for t,(x,(a,b),(z,k,r),i,p,j,q)in lift.test(B[:18]).items():
   e.append(EQS[:7]+[[inds(a),inds(b),[]],[inds(z),[18]+inds(k),inds(r)],[inds(h) for h in p],[inds(h) for h in q]])
 return e
paths=dataops()
def forward(p):
 U=B[:11]
 for a,b,c in p:U.append((combine(U,a)&combine(U,b))^combine(U,c))
 return U
def trans(p):
 U=forward(p)
 assert len(trim(U))==22
 assert len(trim(Y0+U))==22
 Z=[U[i] for i in TAGS]
 V=trim(Y0+Z)
 assert len(V)==22
 F=basis(V)[0]
 U1=basis(U[:21])[0]
 A=[combine(U,t) for t in p[-1]]
 assert all(solve(U1,x)!=None for x in A)
 assert solve(basis(U[:21]+Y0)[0],U[21])!=None
 Y0pre=[y for y in U[11:21] if solve(basis(Y0)[0],y)!=None]+[one,Y[1],Y[2]]
 assert len(Y0pre)==10
 masks=[solve(F,x)>>11 for x in A]
 return U,Z,Y0pre,masks
def plans(p):
 U,Z,Y0pre,ms=trans(p)
 P=Counter();H=[]
 for m in range(1,2048):
  if any((m&k).bit_count()&1 for k in ms[:2]):continue
  P['possible']+=1
  if (ms[-1]&m).bit_count()&1:P['overwrite']+=1;H.append(m);continue
  i=inds(m)[0];t=Z[i]
  W=[z^(t if m>>j&1 else 0)for j,z in enumerate(Z) if j!=i]
  G=basis(quad(Y0pre+W))[0]
  if solve(G,t)==None:continue
  P['hmr']+=1;H.append(m)
 return P,H
class Joint:
 def __init__(self,p):
  U,self.Z,self.prev,self.fac=trans(p);self.L=span(self.Z)
  self.log={}
 @staticmethod
 def canon(A):
  D=basis(A)[0]
  return tuple(rem({j:v for j,v in D.items() if j<i},D[i][0])for i in sorted(D))
 def ext(self,A,d=2):
  if (A,d) not in self.log:
   C=tuple(Y0+[self.L[u]for u in A])
   R=basis([project(C,d,x)for x in self.Z])[1]
   self.log[A,d]=self.canon(R)
  return self.log[A,d]
 def cut(self,A,m):
  j=next((u for u in A if (m&u).bit_count()&1),None)
  if not j:return A
  return self.canon([u^j if (u&m).bit_count()&1 else u for u in A if u!=j])
 def closure(self,A,d,m):
  while len(A)<10:
   B=self.cut(self.ext(A,d),m)
   if len(B)==len(A):break
   A=B
  return A
 def basic(self,p,H):

  report=Counter();b=[]
  for m in H:
   C2=self.closure((),2,m);C3=self.closure(C2,3,m);C4=self.closure(C3,4,m)
   if len(C4)==10:
    report['basic']+=1;b.append(m);continue
   C5=self.cut(self.ext(C3,5),m)
   ok=False
   for v in span(C5):
    if solve(basis(C4)[0],v)!=None:continue
    s=self.canon([*C3,v])
    if len(self.closure(s,4,m))==10:ok=True;break
   if ok:report['jump']+=1;b.append(m)
   else:report['reject']+=1
  return report,b,len(self.log)
old=json.loads(Path('xor_bounds.json').read_text())
special=[2,4,8,12,18,21,26,29,48,49,50,51]
def make(p,m):
 U,Z,Y0pre,ms=trans(p)
 j=inds(m)[0]
 lost=Z[j]
 W=[x^(lost if m>>i&1 else 0)for i,x in enumerate(Z) if i!=j]
 F=[one]+[x for x in Y0pre if x!=one]+W
 q=[36]+lt.NOMINAL[1:21]
 ops=['CX q31 q18','X q18']
 for h,(a,b,c) in enumerate(p[:10],11):
  tr=lambda ids:[q[k]for k in ids]
  ops+=lt.product(tr(a),tr(b),q[h])+lt.pulse(tr(c),q[h])
 a,b,c=[combine(U,t)for t in p[-1]]
 over=(ms[2]&m).bit_count()%2
 ops+=change(U[:21],F+[c if over else lost],q)
 transmask=lambda x:[q[k] for k in inds(solve(basis(F)[0],x))]
 if not over:
  ops+=[f'HMR q{q[-1]} b2099']+lt.guard(2099,lt.correct(dict(zip(q[1:-1],F[1:])),lost))
  ops+=lt.pulse(transmask(c),q[-1])
 ops+=lt.product(transmask(a),transmask(b),q[-1])
 expected=Y0+W
 ops+=change(F+[U[21]],expected,q)
 return ops,q,expected,over
def verify(ops,q,v):
 st=sym.State();st.q=[{}for j in range(36)]
 for j,t in enumerate(lt.INPUT[1:],1):st.q[t]=sym.scalar(X[j])
 st.apply(ops,True)
 assert not st.sign and not st.rot and len(st.hmr)<=1
 assert all(st.q[q[j]]==sym.scalar(v[j])for j in range(1,len(q)))
 assert all(not st.q[k]for k in range(36)if k not in q)
 assert sum(g.startswith(('CCX','CCZ','CSWAP'))for g in ops)==11 and len(q)==21
def test(i):
 sym.N=len(data);sym.ALL=one;sym.ONE=sym.scalar(one)
 p=paths[i];z=Joint(p);ct,H=plans(p)
 if i in special:r,b,_=z.basic(p,H)
 else:r,b={'old minimum at least 2.125':len(H)},[]
 prefer=[3,12,32,4,769,128,1] if i<29 else ([3,12,32,1216,196,1] if i==29 else [3,12,1056,1])
 m=min(b or H,key=lambda m:(sum((m&k).bit_count()%2 for k in prefer),m.bit_count(),m))
 ops,q,v,over=make(p,m)
 verify(ops,q,v)
 payload='\n'.join(ops)+'\n'
 return dict(i=i,planes=dict(ct),valid=len(H),bounds=dict(r),selected=m,over=over,prefix_gates=len(ops),sha256=hashlib.sha256(payload.encode()).hexdigest())
if __name__=='__main__':
 import multiprocessing,os
 with multiprocessing.Pool(int(os.getenv('NUM_WORKERS','3'))) as pool:
  R=list(pool.imap(test,range(len(paths))))
 for s in R:
  if s['i']in special:print(s)
 for rg in (range(48),range(48,52)):
  for key in ['planes','bounds']:
   print(key,sum((Counter(R[i][key])for i in rg),Counter()))
 print('PASS 52 prefixes including all 768 words, 20 wires, all HMR histories. 10 directions remain.')
 Path('xor_cut.json').write_text(json.dumps(R,indent=2)+'\n')
