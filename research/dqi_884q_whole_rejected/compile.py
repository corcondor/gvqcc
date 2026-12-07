"""Independent full-chart gate compiler. Actual Clifford/CCX/HMR/CZ/CCZ gates.
GF tower products follow the published quadratic-norm identity; see README.
No KickMix runtime required to serialize; independent readback in expand.cpp.
"""
from reference import *
from collections import Counter
from pathlib import Path
import struct, functools, random, time
DIR=Path(__file__).parent

def bits(m):
 while m:
  p=m&-m;yield p.bit_length()-1;m^=p

def xor(a):
 z=0
 for v in a:z^=v
 return z

def span(b):return [xor(b[i] for i in bits(j)) for j in range(1<<len(b))]
def coord(b):return {v:i for i,v in enumerate(span(b))}
def compose(a,m):return xor(a[i] for i in bits(m))
def rows(basis,fn,n):return [sum(((fn(v)>>j)&1)<<i for i,v in enumerate(basis)) for j in range(n)]
K4=[i for i in range(F) if power(i,4)==i];K8=[i for i in range(F) if power(i,8)==i];K64=[i for i in range(F) if power(i,64)==i]
w=next(i for i in K4 if i not in (0,1));alpha=next(i for i in K8 if i not in (0,1));B8=[1,alpha,mul(alpha,alpha)];C8=coord(B8)
eta=next(i for i in K64 if i not in K4);B4c=[mul(b,power(eta,i)) for i in range(3) for b in (1,w)];C4c=coord(B4c)
theta=next(i for i in K64 if power(i,8)^i==1);B64=B8+[mul(theta,b) for b in B8];C64=coord(B64)
tau=next(i for i in range(F) if power(i,64)^i==1);B12=B64+[mul(tau,b) for b in B64];C12=coord(B12)
EPS=mul(theta,theta)^theta;DEL=mul(tau,tau)^tau
T8=[(1<<i,1<<i,C8[mul(B8[i],B8[i])^xor(mul(B8[i],B8[j]) for j in range(3) if i!=j)]) for i in range(3)]
T8 += [((1<<i)|(1<<j),(1<<i)|(1<<j),C8[mul(B8[i],B8[j])]) for i in range(3) for j in range(i+1,3)]
T64=[]; weights={}
for a in K4:
 num=den=1
 for b in K4:
  if b!=a:num=mul(num,eta^b);den=mul(den,a^b)
 weights[a]=mul(num,inv(den))
weights[None]=power(eta,4)^xor(mul(power(a,4),weights[a]) for a in K4)
F4=span([1,w]);C4=coord([1,w])
for a,wt in weights.items():
 vals=[]
 for z in B64:
  c=C4c[z];cs=[F4[(c>>(2*j))&3] for j in range(3)]
  vals.append(C4[cs[2] if a is None else ev(cs,a)])
 l,r=[sum(((v>>j)&1)<<i for i,v in enumerate(vals)) for j in range(2)]
 for u,v in [(l,1^w),(r,mul(w,w)^w),(l^r,w)]:T64.append((u,u,C64[mul(wt,v)]))
for basis,ts in [(B8,T8),(B64,T64)]:
 vals=span(basis)
 for i,a in enumerate(basis):
  for j,b in enumerate(basis):assert vals[xor(v for l,r,v in ts if l>>i&1 and r>>j&1)]==mul(a,b)
D12=rows([1<<i for i in range(12)],C12.__getitem__,12)
T45=[]
for l,r,v in T64:
 z=span(B64)[v]
 for L,R,Z in [(l,r,z^mul(tau,z)),(l<<6,r<<6,mul(DEL,z)),(l|(l<<6),r|(r<<6),mul(tau,z))]:T45.append((compose(D12,L),compose(D12,R),Z))
for i in range(12):
 for j in range(12):assert xor(v for l,r,v in T45 if l>>i&1 and r>>j&1)==mul(1<<i,1<<j)

class Tape:
 def __init__(self,public=0):self.g=[];self.coin=public;self.public=public;self.tmp=[]
 def gop(self,t,a=0,b=0,c=0,m=0,k=0):self.g.append((t,a,b,c,m,k))
 def x(self,a):self.gop(17,a)
 def cx(self,a,b,k=None):assert a!=b;self.gop(33 if k is None else 161,a,b,k=0 if k is None else k)
 def sw(self,a,b):assert a!=b;self.gop(34,a,b)
 def cc(self,a,b,c):assert len({a,b,c})==3;self.gop(49,a,b,c)
 def ccz(self,a,b,c):assert len({a,b,c})==3;self.gop(48,a,b,c)
 def cz(self,a,b,k):assert a!=b;self.gop(160,a,b,k=k)
 def hmr(self,a):k=self.coin;self.coin+=1;self.gop(80,a,m=k);return k
 def form(self,L,t):
  for i in bits(L):self.cx(i,t)
 def product(self,A,B,terms,out,linear=None):
  a,b,p=self.tmp
  ts=[(compose(A,l),compose(B,r),v) for l,r,v in terms if v]
  if linear:
   for t,L in zip(out,linear):self.form(L,t)
  for L,R,v in ts:
   self.form(L,a);self.form(R,b);self.cc(a,b,p)
   for j in bits(v):self.cx(p,out[j])
   self.cz(a,b,self.hmr(p));self.form(R,b);self.form(L,a)
  def clean():
   if linear:
    for t,L in zip(out,linear):self.form(L,t)
   m=[self.hmr(t) for t in out]
   for L,R,v in ts:
    self.form(L,a);self.form(R,b)
    for j in bits(v):self.cz(a,b,m[j])
    self.form(R,b);self.form(L,a)
  return clean
 def product_debt(self,A,B,terms,coins):
  a,b,p=self.tmp
  for l,r,v in terms:
   if not v:continue
   L=compose(A,l);R=compose(B,r);self.form(L,a);self.form(R,b)
   for j in bits(v):self.cz(a,b,coins[j])
   self.form(R,b);self.form(L,a)
 def root(self,w,work):
  assert len(w)==12 and len(work)==11
  for q in w:self.x(q)
  self.cc(w[0],w[1],work[0])
  for j in range(2,12):self.cc(work[j-2],w[j],work[j-1])
  def clean():
   for j in range(11,1,-1):self.cz(work[j-2],w[j],self.hmr(work[j-1]))
   self.cz(w[0],w[1],self.hmr(work[0]))
   for q in w:self.x(q)
  return work[-1],clean
 def inverse_core(self,w,work,consume,gate=None):
  # inv(a+b*tau)=(a+b,b)/Norm(a+b*tau), recursively through GF64/GF8.
  self.tmp=work[:3];n64=work[3:9];n8=work[9:12];i8=work[12:15];i64=work[15:21]
  D=[compose([1<<q for q in w],r) for r in D12];A,B=D[:6],D[6:]
  L=rows(B64,lambda x:C64[mul(x,x)],6);R=rows(B64,lambda x:C64[mul(DEL,mul(x,x))],6)
  c64=self.product(A,B,T64,n64,[compose(A,l)^compose(B,r) for l,r in zip(L,R)])
  U,V=[1<<q for q in n64[:3]],[1<<q for q in n64[3:]]
  L=rows(B8,lambda x:C8[mul(x,x)],3);R=rows(B8,lambda x:C8[mul(EPS,mul(x,x))],3)
  c8=self.product(U,V,T8,n8,[compose(U,l)^compose(V,r) for l,r in zip(L,R)])
  src=n8;gwork=work[21:24]
  if gate is not None:
   for q,t in zip(src,gwork):self.cc(gate,q,t)
   src=gwork
  Z=[1<<q for q in src];L=rows(B8,lambda x:C8[power(x,6)],3)
  terms=[(1<<i,1<<j,C8[power(B8[i]^B8[j],6)^power(B8[i],6)^power(B8[j],6)]) for i in range(3) for j in range(i+1,3)]
  ci=self.product(Z,Z,terms,i8,[compose(Z,l) for l in L]);I=[1<<q for q in i8]
  cl=self.product([u^v for u,v in zip(U,V)],I,T8,i64[:3]);ch=self.product(V,I,T8,i64[3:]);J=[1<<q for q in i64]
  for X,k in (([u^v for u,v in zip(A,B)],0),(B,6)):
   terms=[(l,r,xor(B12[k+i] for i in bits(v))) for l,r,v in T64]
   consume(X,J,terms)
  ch();cl();ci()
  if gate is not None:
   for q,t in reversed(list(zip(n8,gwork))):self.cz(gate,q,self.hmr(t))
  c8();c64()
 def invadd(self,a,z,work):self.inverse_core(a,work,lambda A,B,T:self.product(A,B,T,z))
 def inverase(self,a,z,work):
  coins=[self.hmr(q) for q in z];self.inverse_core(a,work,lambda A,B,T:self.product_debt(A,B,T,coins))
 def inv_inplace(self,a,work):
  t=work[:12];s=work[12:33];self.invadd(a,t,s)
  for q,r in zip(a,t):self.sw(q,r)
  self.inverase(a,t,s)
 def madd(self,a,b,z,work):
  self.tmp=work[:3];self.product([1<<q for q in a],[1<<q for q in b],T45,z)
 def scale_batch(self,words,d,work,reverse=False):
  # Share one reciprocal across all payload words.
  t=work[:12];di=work[12:24];s=work[24:45];rwork=work[45:56]
  root,cl=self.root(d,rwork)
  for q in d:self.x(q)
  self.cx(root,d[0]);self.invadd(d,di,s)
  src,other=(di,d) if reverse else (d,di)
  for a in words:
   self.madd(a,src,t,s)
   for q,r in zip(a,t):self.sw(q,r)
   coins=[self.hmr(q) for q in t];self.tmp=s[:3];self.product_debt([1<<q for q in a],[1<<q for q in other],T45,coins)
  self.inverase(d,di,s);self.cx(root,d[0])
  for q in d:self.x(q)
  cl()
 def scalevar(self,a,d,work,reverse=False):self.scale_batch([a],d,work,reverse)
 def phase_linear(self,p,n,work):
  root,clean=self.root(p,work[:11]);
  for i,q in enumerate(n):self.cz(root,q,i)
  clean()
 def phase(self,p,d,n,work):
  root,clean=self.root(p,work[:11]);s=work[11:35]
  def consume(A,B,T):
   a,b,z=self.tmp
   for l,r,v in T:
    if not v:continue
    L=compose(A,l);R=compose(B,r);self.form(L,a);self.form(R,b)
    pairs=[(q,j) for i,q in enumerate(n) for j in bits(mul(1<<i,v))]
    for q,j in pairs:self.cx(q,z,j)
    self.ccz(a,b,z)
    for q,j in reversed(pairs):self.cx(q,z,j)
    self.form(R,b);self.form(L,a)
  self.inverse_core(d,s,consume,gate=root);clean()
 def finish(self):
  for j in range(self.public,self.coin):self.gop(64,m=j)
  return self

def W(i):return list(range(i*12,(i+1)*12))

def linear_map(t,fn):
 # Matrix rows; reduce to identity and reverse row operations.
 R=rows([1<<i for i in range(12)],fn,12);op=[]
 for i in range(12):
  j=next(j for j in range(i,12) if R[j]>>i&1)
  if j!=i:R[i],R[j]=R[j],R[i];op.append((34,i,j))
  for j in range(12):
   if j!=i and R[j]>>i&1:R[j]^=R[i];op.append((33,i,j))
 for code,a,b in reversed(op):t.gop(code,a,b)

def linear_scale(t,z):
 if z!=1:linear_map(t,lambda x:mul(x,z))

class Compile:
 def __init__(self):self.templates=[];self.ids={};self.p=[];self.front=[]
 def template(self,key):
  if key in self.ids:return self.ids[key]
  t=Tape(12 if key[0] in ('P','PL') else 0);k=key[0]
  if k=='A':
   for i in range(12):
    for j in bits(mul(1<<i,key[1])):t.cx(i,12+j)
  elif k=='L':linear_scale(t,key[1])
  elif k=='F':linear_map(t,lambda x:power(x,2 if key[1] else 2048))
  elif k=='C':
   for j in bits(key[1]):t.x(j)
  elif k=='W':
   for i in range(12):t.sw(i,i+12)
  elif k=='I':t.inv_inplace(W(0),list(range(12,72)))
  elif k=='M':t.madd(W(0),W(1),W(2),list(range(36,96)))
  elif k=='S':t.scalevar(W(0),W(1),list(range(24,84)),key[1])
  elif k=='P':t.phase(W(0),W(1),W(2),list(range(36,96)))
  elif k=='PL':t.phase_linear(W(0),W(1),list(range(24,84)))
  elif k=='B':
   n=key[1];t.scale_batch([W(i) for i in range(1,n+1)],W(0),list(range(12*(n+1),12*(n+1)+60)),key[2])
  else:raise ValueError(key)
  t.finish();idx=len(self.templates);self.ids[key]=idx;self.templates.append(t);return idx
 def emit(self,key,*words,mask=-1,store=False):
  if key[0]=='L' and key[1]==1 or key[0] in ('A','C') and key[1]==0:return
  if key[0]=='W' and words[0]==words[1]:return
  tid=self.template(key);r=(tid,mask,tuple(words));self.p.append(r)
  if store:self.front.append((key,words))
 def f(self,key,*words):self.emit(key,*words,store=True)
 def inv_front(self):
  for key,words in reversed(self.front):
   k=key[0]
   if k=='L':key=('L',inv(key[1]))
   if k=='S':key=('S',not key[1])
   if k=='B':key=('B',key[1],not key[2])
   if k=='F':key=('F',not key[1])
   self.emit(key,*words)
 def synth(self,A,t,monic,rev=False):
  if not A:return
  ops=[]
  if monic:ops.append((('C',t),A[-1:]))
  for j in range(len(A)-2,-1,-1):ops.append((('A',t),[A[j+1],A[j]]))
  for k,w in reversed(ops) if rev else ops:self.f(k,*w)
 def build(self,nodes,quotient=False):
  mat=input_matrix(nodes)
  for op in reversed(gauss(mat)):
   k,*v=op
   if k=='A':self.f(('A',v[2]),v[0],v[1])
   elif k=='W':self.f(('W',),*v)
   elif k=='L':self.f(('L',inv(v[1])),v[0])
  for i in range(70):self.f(('I',),i)
  for i in range(69):
   for j in range(i+1,70):self.f(('A',1),i,j);self.f(('I',),j);self.f(('L',nodes[i]^nodes[j]),j)
  n_thiele=len(self.p);A=[69];B=[];monic=False
  for i in range(68,-1,-1):
   t=nodes[i];self.synth(A,t,monic)
   for j in range(1,len(A)):self.f(('M',),i,A[j],B[j-1])
   if monic:self.f(('A',1),i,B[-1])
   self.f(('S',False),i,A[0]);self.synth(A,t,monic,True)
   N=[i]+B;self.synth(N,t,not monic,True);A,B=N,A;monic=not monic
  assert monic and len(A)==len(B)==35 and sorted(A+B)==list(range(70));n_front=len(self.p)
  if quotient:
   from quotient import transform
   transform(self,A,B)
  n_quot=len(self.p)
  G=poly(nodes)
  for k,x in enumerate(EX[:M]):
   g=ev(G,x)
   if g:
    ops=[]
    if quotient:
     ops.append((('C',power(x,35)),(A[0],)))
     for j in range(1,35):ops.append((('A',1),(A[j],A[0])))
    else:
     for j in range(3,35,2):ops.append((('A',1),(A[j],A[1])))
     ops.append((('C',power(x,35)),(A[1],)))
     ops.append((('A',1),(A[1],A[0])))
     for j in range(2,35,2):ops.append((('A',1),(A[j],A[0])))
    for j in range(1,35):ops.append((('A',1),(B[j],B[0])))
    ops.append((('L',inv(mul(g,x) if quotient else g)),(B[0],)))
    for key,w in ops:self.emit(key,*w)
    if quotient:self.emit(('PL',),A[0],B[0],mask=k)
    else:self.emit(('P',),A[0],A[1],B[0],mask=k)
    for key,w in reversed(ops):self.emit(('L',inv(key[1])) if key[0]=='L' else key,*w)
   for j in range(1,35):self.emit(('L',EX[j]),A[j]);self.emit(('L',EX[j]),B[j])
  n_scan=len(self.p);self.inv_front();self.bounds=[n_thiele,n_quot,n_scan,len(self.p)];self.n_front=n_front;self.n_quot=n_quot
  self.layout=[A,B];return self
 def write(self,path):
  # Template local qubits: actual word positions followed by clean work 840..899.
  p=lambda *x:struct.pack('<'+'i'*len(x),*x)
  with open(path,'wb') as f:
   f.write(p(len(self.templates),len(self.p),max(t.coin-t.public for t in self.templates),*self.bounds))
   for t in self.templates:
    f.write(p(t.public,t.coin,len(t.g)))
    for g in t.g:f.write(p(*g))
   for tid,mask,words in self.p:f.write(p(tid,mask,len(words),*words))
  stats=[];prev=0
  tcounts=[Counter(g[0] for g in t.g) for t in self.templates]
  for end in self.bounds:
   c=Counter();mult=Counter(x[0] for x in self.p[prev:end])
   for tid,n in mult.items():
    for g,count in tcounts[tid].items():c[g]+=count*n
   stats.append({'macros':end-prev,'gates':sum(c.values()),'CCX':c[49],'CCZ':c[48],'HMR':c[80],'paid':c[49]+c[48]});prev=end
  return stats

def fixtures(nodes,private):
 rng=random.Random(87620261207);G=poly(nodes);mat=input_matrix(nodes);records=[];panels=[]
 for panel in range(2):
  q=[0]*900;b=[0]*(49140+private);ph=0;valid=0;tries=0;support=0
  for lane in range(64):
   while True:
    w=35 if panel==0 else lane%36;roots=rng.sample(EX[:M],w);amps=[rng.randrange(1,F) for _ in roots];S=synd(roots,amps);tries+=1
    A,B,_,bad,recon=decode(S,nodes);ok=(w==35 and not bad and not recon and not set(roots)&set(nodes))
    if panel==1 or ok:break
   if ok:
    ep,en=expected_polys(roots,amps,G);assert A==ep and B==en;valid|=1<<lane;support+=1
   masks=[rng.randrange(F) for _ in range(M)];v=xor((a&masks[LG[x]]).bit_count()&1 for a,x in zip(amps,roots));ph|=v<<lane
   # Check entire word-level interpolation + inverse-free public phase formula.
   if ok:assert phase(A,B,G,masks)[0]==v
   for i,z in enumerate(S):
    for j in bits(z):q[12*i+j]|=1<<lane
   for i,z in enumerate(masks):
    for j in bits(z):b[12*i+j]|=1<<lane
  panels.append(q+b+[ph,valid]);records.append({'panel':panel,'shots':64,'regular_chart':support,'sampled':tries})
 with open(DIR/'fixtures.bin','wb') as f:
  for a in panels:f.write(struct.pack('<'+'Q'*len(a),*a))
 return records
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--quotient',action='store_true');a=ap.parse_args();nodes=list(range(70));c=Compile().build(nodes,quotient=a.quotient);s=c.write(DIR/'program.bin');private=max(t.coin-t.public for t in c.templates);r=fixtures(nodes,private)
 counts=[dict(k=str(key),gates=len(c.templates[idx].g),paid=sum(g[0] in (48,49) for g in c.templates[idx].g)) for key,idx in c.ids.items() if key[0] in ('I','M','S','P')]
 rec={'Q':900,'quotient':a.quotient,'quotient_forward_macros':c.n_quot-c.n_front,'private_bits':private,'word_layout':c.layout,'templates':len(c.templates),'macro_stats':s,'fixtures':r,'nonlinear_templates':counts,'total_paid':sum(x['paid'] for x in s)}
 (DIR/'compile_receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
