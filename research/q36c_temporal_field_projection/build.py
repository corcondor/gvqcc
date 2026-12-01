# SPDX-License-Identifier: Apache-2.0
# Original DQI: Syed Asad Ali et al., Konrad selector; retain upstream NOTICE.
"""Regenerate the 900Q research candidate from the exact public q36c tape.
Only three residual phase windows, two rank-99 tensors, and dead HMR copies change.
Randomized zero test, NOT deterministic full-decoder equivalence."""
import hashlib,mmap,struct,sys
from fractions import Fraction
from collections import Counter
import numpy as np
SEED=691866
SCRATCH=SEED+24
MASK=SCRATCH+8
SITES=[82264996,82265067,82265110,82265167,82265238,82265276,82265306,82265326,82265362,82265398,82265433,82265519,82265594,82265680,82265768,82265852,82266375,82266518,82266598,82266696,82266790,82266878,82266982,82267149]
PARENT='3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
CHILD='4331a86c1352941cdead46269ac7a7cf8a10797f691daaa66aa2cd4cbb31952d'
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def inds(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
def xor(xs):
 a=0
 for x in xs:a^=x
 return a
def basis(xs):
 d={}
 for i,x in enumerate(xs):
  c=1<<i
  while x:
   p=x.bit_length()-1
   if p in d:x^=d[p][0];c^=d[p][1]
   else:d[p]=(x,c);break
 return d
def express(x,b):
 c=0
 while x:
  p=x.bit_length()-1
  if p not in b:return None
  x^=b[p][0];c^=b[p][1]
 return c
def independent(xs):
 r=[];d={}
 for x in xs:
  if express(x,d) is None:r.append(x);d=basis(r)
 return r
def mv(A,x):return xor(A[i] for i in inds(x))
def inv(A):
 b=basis(A);assert len(A)==len(b)
 return [express(1<<i,b) for i in range(len(A))]
def trans(A,n):return [sum(((a>>i)&1)<<j for j,a in enumerate(A)) for i in range(n)]
def cx(a,b,c=None):
 assert a!=b
 return (33 if c is None else 161,a,b,0,0,c or 0)
def bi(a,b):return (194,0,0,0,a,b)
def push(c):return (129,0,0,0,0,c)
POP=(1,0,0,0,0,0)
def linear(cols,w,c=None):
 n=len(w);r=trans(cols,n);ops=[]
 for j in range(n):
  i=next(i for i in range(j,n) if r[i]>>j&1)
  if i!=j:
   for a,b in [(i,j),(j,i),(i,j)]:ops.append((a,b));r[b]^=r[a]
  for i in range(n):
   if i!=j and r[i]>>j&1:ops.append((j,i));r[i]^=r[j]
 assert r==[1<<j for j in range(n)]
 return [cx(w[a],w[b],c) for a,b in ops[::-1]]
def par(terms,w):
 a=[w[i] for i in inds(terms)];return a[0],[cx(x,a[0]) for x in a[1:]]
PLAN22=(2,3,4,5,-4,-3,-2,6,7,8,9,10,-9,-8,-7,-6,11,12,13,14,-13,-12,-11,15,16,17,-16,-15,18,19,-18,20,0,-20,-19,-17,-14,-10,-5)
def phase22(W,C):
 rows=[]
 def emit(op,a=0,b=0,t=0,bit=0,c=0):rows.append((op,a,b,t,bit,c))
 def rec(terms,free,plan,depth):
  n=len(terms)
  if n==2:emit(32,*terms);return
  if n==3:emit(48,*terms);return
  if plan is None:plan=list(range(2,n-1))+[0]+list(range(-(n-2),-1))
  live={1:terms[0]};free=sorted(free)
  for a in plan:
   if a>0:
    t=free.pop(0);emit(49,live[a-1],terms[a-1],t);live[a]=t
   elif a<0:
    j=-a;w=live.pop(j);i=max(x for x in live if x<j);coin=SCRATCH+depth
    emit(80,w,bit=coin);free.append(w);free.sort();emit(129,c=coin)
    rec([live[i]]+terms[i:j],free.copy(),None,depth+1);emit(1)
   elif n-1 in live:emit(32,live[n-1],terms[-1])
   else:emit(48,live[n-2],*terms[-2:])
  assert list(live)==[1]
 for w in W:emit(17,w)
 rec(W,C,PLAN22,0)
 for w in W[::-1]:emit(17,w)
 assert len(rows)==180
 return rows
def verify_phase(rows,W,C):
 def prod(*terms):
  if any(t is None for t in terms):return None
  a=frozenset.union(frozenset(),*terms)
  return None if any(-x in a for x in a) else a
 q={i:None if i in C else frozenset({i+1}) for i in range(900)}
 init=q.copy();scope=[];pol=set();coin={};n=1001;paid=Fraction(0);hmr=0
 def guard(c):return frozenset({coin[c]})
 def add(v,c=None):
  a=prod(v,*[g for g,_ in scope],*([guard(c)] if c is not None else []))
  if a is not None:pol.symmetric_difference_update({a})
 for o,a,b,t,bit,c in rows:
  op=o&127;g=c if o&128 else None
  if op==1:
   if g is not None:scope.append((guard(g),q.copy()))
   else:_,entry=scope.pop();assert q==entry
   continue
  if op in (48,49):paid+=Fraction(1,2**(len(scope)+(g is not None)))
  if op==17:
   assert g is None and q[a] is not None and len(q[a])==1
   q[a]=frozenset({-next(iter(q[a]))})
  elif op==49:
   assert g is None and q[t] is None;q[t]=prod(q[a],q[b])
  elif op==48:add(prod(q[a],q[b],q[t]),g)
  elif op==32:add(prod(q[a],q[b]),g)
  elif op==16:add(q[a],g)
  elif op==80:
   assert g is None and a in C;coin[bit]=n;n+=1;hmr+=1;add(q[a],bit);q[a]=None
  elif op==18:assert q[a] is None and g is None
  else:raise ValueError(op)
 assert not scope and q==init and pol=={frozenset(-w-1 for w in W)}
 return paid,hmr
class Tape:
 def __init__(self,p):
  self.f=open(p,'rb');self.mm=mmap.mmap(self.f.fileno(),0,access=mmap.ACCESS_READ)
  version,Q,B,self.nreg=struct.unpack_from('<4I',self.mm,16);assert (version,Q,B)==(2,900,691866)
  self.counts=list(struct.unpack_from('<9Q',self.mm,32));self.pack=[];p=104
  while p<len(self.mm):
   t,n=struct.unpack_from('<QQ',self.mm,p);p+=16;self.pack.append((t,p,n));p+=n
  self.loc={t:(p,n) for t,p,n in self.pack if t}
  self.ops=np.frombuffer(self.mm,dtype=np.uint8,count=self.counts[0],offset=self.loc[1][0])
  self.memo={0:[0]*10}
 def ix(self,k):
  if k in self.memo:return self.memo[k].copy()
  j=max(x for x in self.memo if x<k);s=self.ops[j:k];typ=(s&48)>>4
  d=[0,k-j,*[int(np.count_nonzero(typ==3))]*3,*[int(np.count_nonzero(typ==2))]*2,int(np.count_nonzero(typ==1)),int(np.count_nonzero(((s&64)!=0)&((s&127)!=6)&((s&127)!=7))),int(np.count_nonzero(s&128))]
  self.memo[k]=[a+b for a,b in zip(self.memo[j],d)];return self.memo[k].copy()
 def read(self,lo,hi):
  ix=self.ix(lo);rr=[]
  def get(j):
   a=struct.unpack_from('<I',self.mm,self.loc[j][0]+4*ix[j])[0];ix[j]+=1;return a
  for o in self.ops[lo:hi]:
   o=int(o);n=(o&48)>>4;a=b=t=bit=c=0
   if n==3:a,b,t=get(2),get(3),get(4)
   elif n==2:a,b=get(5),get(6)
   elif n==1:a=get(7)
   if o&64 and (o&127) not in (6,7):bit=get(8)
   if o&128:c=get(9)
   rr.append((o,a,b,t,bit,c))
  return rr
 def write(self,dst,patches):
  mm=self.mm;encoded=[]
  for a,b,rr in sorted(patches):
   ins=[bytearray() for _ in range(10)]
   def put(j,x):ins[j]+=struct.pack('<I',x)
   for o,u,v,w,bit,c in rr:
    ins[1].append(o);n=(o&48)>>4
    if n==3:put(2,u);put(3,v);put(4,w)
    elif n==2:put(5,u);put(6,v)
    elif n==1:put(7,u)
    if o&64 and (o&127) not in (6,7):put(8,bit)
    if o&128:put(9,c)
   encoded.append((self.ix(a),self.ix(b),ins))
  lens={j:self.loc[j][1]+sum(len(s[j])-(b[j]-a[j])*(1 if j==1 else 4) for a,b,s in encoded) for j in range(1,10)}
  counts=self.counts.copy();counts[:6]=[lens[1],lens[2]//4,lens[5]//4,lens[7]//4,lens[8]//4,lens[9]//4]
  with open(dst,'wb') as out:
   out.write(mm[:16]);out.write(struct.pack('<4I',2,900,691922,self.nreg));out.write(struct.pack('<9Q',*counts))
   def wr(p,n):
    for j in range(p,p+n,4*1024*1024):out.write(mm[j:min(p+n,j+4*1024*1024)])
   for t,p,n in self.pack:
    out.write(struct.pack('<QQ',t,lens[t] if 1<=t<=9 else n))
    if 1<=t<=9:
     s=1 if t==1 else 4;cur=0
     for a,b,ins in encoded:
      assert a[t]*s>=cur
      wr(p+cur,a[t]*s-cur);out.write(ins[t]);cur=b[t]*s
     wr(p+cur,n-cur)
    else:wr(p,n)
def generate(tape,start,cut,W,C,K,g):
 end=cut+250;rows=tape.read(start,cut)
 assert verify_phase(tape.read(cut,end),W,C)==(Fraction(59,2),31)
 q=[1<<(w+1) for w in range(900)];prods=[]
 for op,a,b,t,bit,c in rows:
  assert op in (17,33,34,49)
  if op==17:q[a]^=1
  elif op==33:q[b]^=q[a]
  elif op==34:q[a],q[b]=q[b],q[a]
  else:
   assert q[a].bit_length()<=901 and q[b].bit_length()<=901
   prods.append((q[a],q[b]));q[t]^=1<<(901+len(prods)-1)
 assert len(prods)==99
 A=[x&((1<<901)-1) for x in q];bb=basis(A+[1]);assert len(bb)==901
 aa=[express(a,bb) for a,b in prods];ab=[express(b,bb) for a,b in prods]
 D=[sum(((q[w]>>(901+j))&1)<<i for i,w in enumerate(W)) for j in range(99)]
 assert all(q[w]>>901==0 for w in range(900) if w not in W)
 assert all(x>>900==0 and not any(x>>w&1 for w in W) for x in aa+ab)
 LF=independent(aa);RF=independent(ab);assert len(LF)==len(RF)==24
 a=[express(x,basis(LF)) for x in aa];b=[express(x,basis(RF)) for x in ab]
 T=[[xor(z for x,y,z in zip(a,b,D) if x>>i&1 and y>>j&1) for j in range(24)] for i in range(24)]
 def mul(x,y):return xor(T[i][j] for i in inds(x) for j in inds(y))
 AA=[T[i][0] for i in range(24)];BB=T[0];ia=inv(AA);ib=inv(BB)
 U=[[mul(ia[i],ib[j]) for j in range(24)] for i in range(24)]
 def m(x,y):return xor(U[i][j] for i in inds(x) for j in inds(y))
 e=T[0][0];N=2**24-1
 assert all(m(e,1<<i)==1<<i==m(1<<i,e) for i in range(24))
 assert all(U[i][j]==U[j][i] for i in range(24) for j in range(24))
 assert all(m(U[i][j],1<<k)==m(1<<i,U[j][k]) for i in range(24) for j in range(24) for k in range(24))
 def pow_(x,n):
  z=e
  while n:
   if n&1:z=m(z,x)
   x=m(x,x);n//=2
  return z
 assert pow_(g,N)==e and all(pow_(g,N//p)!=e for p in [3,5,7,13,17,241])
 bk=basis(K)
 def quot(x):
  for p,(v,c) in sorted(bk.items(),reverse=True):
   if x>>p&1:x^=v
  return x
 H=inv(independent(K+[1<<i for i in range(24)])[2:]+K)
 groups={}
 for x,y,z in zip(a,b,D):
  z=quot(z)
  if z:
   r=groups.setdefault(z,[0]*24)
   for i in inds(x):r[i]^=y
 Q=[]
 for z,r in groups.items():
  B=independent(r);bb=basis(B);cs=[express(v,bb) for v in r]
  Q += [(x,y,mv(H,z)&((1<<22)-1)) for x,y in zip(trans(cs,len(B)),B) if x and y]
 assert len(Q)==96
 for i in range(24):
  for j in range(24):assert xor(z for x,y,z in Q if x>>i&1 and y>>j&1)==mv(H,T[i][j])&((1<<22)-1)
 forms=[x&~xor(1<<w for w in C) for x in LF+RF];cols=trans(forms,900);A=[];pv=[];bb={}
 for w,c in enumerate(cols):
  if w in W or w in C:continue
  if express(c,bb) is None:pv.append(w);A.append(c);bb=basis(A)
  if len(A)==48:break
 assert len(pv)==48
 chart=linear(A,pv)
 for w,c in enumerate(cols):
  if w not in pv:
   for i in inds(c):chart.append(cx(w,pv[i]))
 L,R=pv[:24],pv[24:];left=[];output=[];x=g
 for i in range(24):
  M=[m(x,1<<j) for j in range(24)]
  left+=linear([mv(ia,mv(M,AA[j])) for j in range(24)],L,SEED+i)
  output+=linear(M,W,SEED+i);x=m(x,x)
 output+=linear(H,W)
 products=[]
 for a,b,z in Q:
  u,v1=par(a,L);v,v2=par(b,R);o=[W[i] for i in inds(z)];t=o[0];fan=[cx(t,w) for w in o[1:]]
  products+=v1+v2+fan+[(49,u,v,t,0,0)]+fan[::-1]+v2[::-1]+v1[::-1]
 phase=phase22(W[:22],C);assert verify_phase(phase,W[:22],C)==(Fraction(53,2),27)
 region=[r for r in rows if r[0]!=49]+chart+left+output+products+phase+output[::-1]
 ids={}
 for op,a,b,t,bit,c in tape.read(end,end+24):
  assert op==80;ids[a]=bit
 assert set(ids)==set(W)
 corr=[]
 for i,w in enumerate(W):corr += [(64,0,0,0,MASK+i,0),bi(MASK+i,ids[w])]
 ix={w:i for i,w in enumerate(W)}
 for op,a,b,t,bit,c in output:
  if op==161:corr.append(push(c))
  corr.append(bi(MASK+ix[a],MASK+ix[b]))
  if op==161:corr.append(POP)
 for k in [22,23]:
  for i in range(24):
   for j in range(24):
    if mv(H,T[i][j])>>k&1:corr.append((160,L[i],R[j],0,0,MASK+k))
 corr+=left[::-1]+chart[::-1]
 print('tensor',start,'99 ->',len(Q),'576 projected basis pairs exact; 13824 associativity checks')
 return [(start,end,region),(end+24,end+24,corr)]
def main():
 src,dst=sys.argv[1:3];assert sha(src)==PARENT;t=Tape(src);p=[]
 for i,site in enumerate(SITES):
  op,a,b,z,bit,c=t.read(site,site+1)[0];assert op==80 and bit==49140
  p.append((site+1,site+1,[(64,0,0,0,SEED+i,0),bi(SEED+i,bit)]))
 W=[2,5,7,44,54,69,72,81,83,97,112,115,121,156,179,189,215,232,243,276,277,280,359];C=[103,131,210,217,328,347]
 assert verify_phase(t.read(115938925,115939175),W,C)==(Fraction(57,2),31)
 sh=[cx(W[22],W[i],SEED+i) for i in range(22)];ph=phase22(W[:22],C)
 assert verify_phase(ph,W[:22],C)==(Fraction(53,2),27)
 p.append((115938925,115939175,sh+ph+sh[::-1]))
 p+=generate(t,117278019,117282297,[5,15,30,44,48,67,98,103,121,123,131,146,156,162,163,190,210,255,261,276,307,328,379,837],[63,112,115,179,189,243],[8097171,11561729],3)
 p+=generate(t,123187327,123191580,[1,9,26,30,54,72,81,85,97,146,151,162,179,188,189,219,232,243,277,280,287,347,359,379],[44,78,131,163,168,328],[8049089,8921328],2)
 t.write(dst,p)
 h=sha(dst);print('candidate SHA',h);assert h==CHILD
if __name__=='__main__':main()
