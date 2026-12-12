"""10-AND exclusion for the 768-word InvSqrt triple. Original circuit builder Syed Asad Ali.
Use with core.py, serial.py, pivot.py, xor_second.py from commit 25da444.
Build g++ -std=c++17 -O3 quart.cpp -o quart before running.
"""
from xor_second import *
from pivot import *
import subprocess, multiprocessing
U=B[:14];R=[B[i]for i in (15,17,19,20,21)]
def upto(V,Y,d):
 M=basis(prod(V,d))[0];return basis([rem(M,u) for u in Y])[1]
def run():
 assert len(trim(U+R))==19 and len(trim(X))==11 and len(trim(Y+X))==19
 for i in range(11,14):assert single(B[:i],B[i]) is not None
 assert upto(U,R,3)==[1] and upto(U,R,4)==[1,2]
 print('D3 target masks',upto(U,R,3),'D4',upto(U,R,4))
 M=basis(quad(U))[0]
 assert basis([rem(M,x&R[0]) for x in U])[1]==[1]
 assert single(U,R[0])==None
 assert list(serial_lifts(U,R[0],basis(quad(U))[0]))==[]
 C=Counter();N=Counter();T=Counter();G=Counter()
 for t,eq in pairs(U,R[0],C):
  V=U+[t,R[0]]
  H=span(upto(V,R[1:],3))[1:]
  G[tuple(H)]+=1
  for q in H:
   w=lin(R[1:],q)
   assert single(V,w) is None
   M=basis(quad(V))[0]
   seen=set();B0=basis(V+[w])[0]
   for label,gen in [('parallel',pairs(V,w,T)),('serial',serial_lifts(V,w,M))]:
    for g,_ in gen:
     k=rem(B0,g)
     if k in seen:continue
     seen.add(k);N[q,label,'tested']+=1
     Z=V+[g,w]; assert len(trim(Z))==18
     remain=trim(Z+R)[18:]
     assert len(remain)==3
     for t2 in span(remain)[1:]:
      if single(Z,t2) is not None:
       raise AssertionError('independent output direction found')
 print('first',C,'D3 after first',G)
 print('second',N)
def get():
 M=basis(prod(U,4))[0]
 f=R[1]
 A=basis([rem(M,t&f)for t in U])[1]
 assert A[0]==1
 W=[lin(U,a) for a in A[1:]]
 M=basis(prod(U,3))[0]
 q=[rem(M,x&y&z&t)for x,y,z,t in combinations(W,4)]
 Q=basis(trim(q))[0];h=solve(Q,rem(M,f));assert len(Q)<=30
 cs=[solve(Q,x) for x in q]
 def packet(t):return ' '.join(str((t>>(64*j))&((1<<64)-1))for j in range(12))
 Q2=trim(quad(U))
 s=str(len(W))+' '+str(len(U))+' '+str(h)+' '+' '.join(map(str,cs))+' '+' '.join(map(packet,[f]+W+U))+' '+str(len(Q2))+' '+' '.join(map(packet,Q2))
 result=subprocess.run(['./quart'],input=s,text=True,capture_output=True,check=True)
 print(result.stderr.strip(),'dim',len(Q),flush=True)
 count=Counter()
 for row in result.stdout.splitlines():
  Z=[lin(W,int(c))for c in row.split()]
  count['tested']+=1
  F=reduce(int.__and__,Z)
  G=quad(U)+[a&b&x for a,b in combinations(Z,2)for x in U]
  if solve(basis(G)[0],F^f)==None:continue
  count['cubic']+=1
  yield Z
 print('filter',count)
def test():
 n=len(U)
 counts=Counter()
 H=basis(quad(U))[0]
 V=basis(U+[R[0]])[0]
 for Z in get():
  P=span(Z)
  planes=[]
  for a,b in combinations(range(1,16),2):
   if b<a^b:planes.append((a,b))
  for (a,b),(c,d) in combinations(planes,2):
   if len(trim([a,b,c,d]))<4:continue
   counts['splits']+=1
   A=P[a]&P[b];C=P[c]&P[d]
   y=R[1]^A&C
   G,K=basis([rem(H,A&u)for u in U]+[rem(H,C&u)for u in U])
   z=solve(G,rem(H,y))
   if z==None:continue
   counts['cubic_pass']+=1
   for ua,ub,h in [(c,d,A),(a,b,C)]:
    for h1,h2 in product((ua,ub,ua^ub),repeat=2):
     if h1==h2:continue
     for s1,s2 in product([0,one],repeat=2):
      u1=P[h1]^s1;u2=P[h2]^s2;m=u1&u2
      Q=basis(U+[R[0],h]+[m&x for x in U]+[u2&x for x in U])[0]
      counts['serial_test']+=1
      if solve(Q,R[1]^(m&h))!=None:counts['serial']+=1
   for k in span(K):
    i=z^k
    s=lin(U,i&((1<<n)-1));r=lin(U,i>>n)
    if solve(V,y^(A&s)^(C&r)^(s&r))!=None:
     counts['parallel']+=1
 print(counts)
 assert not counts['parallel'] and not counts['serial']
def spaces():
 M,K=setup(U,R[0])
 C=Counter()
 for x in span([join(k)for k in K]):
  F=split(join(M)^x,len(U))
  A=trim(F);r=len(A)
  C[r]+=1
  if r>6:continue
  if r==6:
   yield F,A
   continue
  assert r==4
  Q=basis(A)[0]
  T=trim([rem(Q,1<<i)for i in range(1,len(U))])
  for j in span(T)[1:]:
   yield F,A+[j]
 print('formal matrices',C)
def other():
 c=Counter();d=Counter()
 for F,A in spaces():
  V=[lin(U,p)for p in A]
  W=trim(U+R[:2]+quad(V))
  k=upto(W,R[2:],2)
  c[len(A),tuple(k)]+=1
  if k:
   T=W[:]
   while k:
    Z=trim(T+[lin(R[2:],p) for p in k])
    if len(Z)==len(T):break
    T=Z;k=upto(T,R[2:],2)
   d[len(A),tuple(k)]+=1
   if len(k)==3:yield F,A
 print(c,d)
def As():
 f=R[0]^U[9];V=U[:9]+U[11:]
 H=trim(quad(V)+U);M=basis(prod(U,3))[0]
 for Z in [H,trim(quad(U))]:
  Q=basis([rem(M,f&u)for u in Z])[1];print('kernel',len(Z),len(Q));assert len(Q)==31
 C=Counter()
 M2=basis(quad(U))[0]
 T=basis(quad(U)+[x&f for x in V])[0]
 W=[rem(T,f&x)for x in V]
 Y=basis(U)[0];r={}
 for i in range(1,1<<(len(V)-1)):
  x=lin(V,i<<1)
  K=basis([rem(M,f&x&a)for a in V])[1]
  for j in span(K):
   if not i<<1<j<(i<<1)^j:continue
   C['raw']+=1
   A=x&lin(V,j);z=rem(Y,A)
   if not z or z in r:continue
   r[z]=A
   C['unique']+=1
   if solve(basis([rem(T,A&a)for a in V])[0],rem(T,A&f))==None:continue
   C['possible']+=1
   yield A
 print(C)
def potential():
 V=U[:9]+U[11:];f=R[0]^U[9];T=basis(quad(V))[0];c=Counter()
 for A in As():
  M,K=basis([rem(T,x&A)for x in V]+[rem(T,x&f)for x in V])
  j=solve(M,rem(T,f&A));assert j!=None
  c[len(K)]+=1
  for u in span(K):
   k=j^u;e=lin(V,k&4095);r=lin(V,k>>12)
   if ((A^r)^(one))&(f^e):continue
   c['yes']+=1
   yield A,r,e
 print(c)
def restricted(W,t):
 D,H=basis(W)
 idx=sorted(q.bit_length()-1 for _,q in D.values())
 V=[W[i] for i in idx]
 z=setup(V,t)
 if z==None:return
 for F in low(*z,1):
  if not any(F):print('affine!!');raise AssertionError
  a,b=trim(F)
  a=sum(1<<idx[j] for j in inds(a));b=sum(1<<idx[j]for j in inds(b))
  for da,db in product(span(H),repeat=2):yield a^da,b^db
def pp():
 V=U[:9]+U[11:];f=R[0]^U[9];G=basis(U+[f])[0];c=Counter();seen=set()
 for A,r,e in potential():
  P=A^r
  W=[u&P for u in V]
  for a,b in restricted(W,f^e):
   c['got']+=1
   C=lin(V,a)&lin(V,b)
   for z in (a,b,a^b):
    D=C^(P&lin(V,z))
    key=(rem(G,A),rem(G,D))
    if key in seen:continue
    seen.add(key);c['new']+=1
    yield A,D
 print(c)
def masks():
 c=Counter()
 for i,z in enumerate(span(U)[2:],2):
  V=[z&x for x in U];W=trim(V)
  f=z&R[0];M=basis(quad(W))[0]
  K=basis([rem(M,x&f) for x in W])[1]
  if len(K)<3:continue
  c['k']+=1
  if single(W,f)==None:continue
  c['yes']+=1
  assert not i&1536
  yield i
 print(c)
def getA():
 n=Counter()
 for m in masks():
  z=lin(U,m);d=z^one
  W=[z&x for x in U]
  for a,b in restricted(W,z&R[0]):
   n['count']+=1
   assert not (a|b)&1536
   A=lin(U,a)&lin(U,b)
   yield A,d
 print(n)
def prep():
 N=basis(U+[R[0]])[0]
 def good():
  for t,_ in pairs(U,R[0],Counter()):yield rem(N,t)
 G=set(good())
 cnt=Counter();seen=set()
 for A,d in getA():
  k=(rem(N,A),d)
  if k in seen:continue
  seen.add(k)
  cnt['tried']+=1
  if k[0]in G:cnt['early']+=1;continue
  W=[d&u for u in U]
  f=d&(R[0]^A);assert solve(basis(W)[0],f)==None
  Q=basis(quad(W))[0];K=basis([rem(Q,A&w) for w in W])[1]
  cnt['dim',len(K)]+=1
  yield A,d,W,f,K
 print('prep',cnt)
def finish():
 cnt=Counter();seen=set()
 V=trim(quad(U[:9]+U[11:])+U)
 HG=basis(V)[0]
 for A,d,W,f,K in prep():
  N=basis(U+[R[0],A])[0]
  for a,b in restricted(W,f):
   cnt['parallel']+=1
   C=lin(U,a)&lin(U,b)
   if rem(HG,C):cnt['phigh']+=1;yield A,C
  for c in span(K):
   z=lin(U,c)
   M,H=basis(W+[z&w for w in W])
   i=solve(M,f^(A&z&d))
   if i==None:continue
   H=trim([m>>14 for m in H])
   for j in span(H):
    r=lin(U,(i>>14)^j)
    D=(A^r)&z
    assert solve(basis(W)[0],f^(d&D))!=None
    cnt['serial']+=1
    if not rem(HG,D):continue
    k=rem(basis(U+[R[0]])[0],A),rem(N,D)
    if k in seen:continue
    seen.add(k)
    cnt['shigh']+=1
    yield A,D
 print(cnt)
def reach(vs):
 N=Counter()
 for A,D in vs:
  W=U+[A,D,R[0]]
  for w in range(4):
   V=trim(W+R)[len(W):]
   if not V:break
   ks=upto(W,V,2)
   if not ks:break
   W=trim(W+[lin(V,m)for m in ks])
  N[len(W)]+=1
  if len(W)==21:yield A,D
 print('reach',N)
V=U[:9]+U[11:];Q=trim(quad(V));T=trim(U+R[:2]+Q)
lowspace=trim(prod(V,6));assert len(lowspace)==256
M=basis(lowspace+quad(T))[0]
R3={rem(M,t) for t in span(R[2:])[1:]};assert 0 not in R3
def ds(P):
 masks=set()
 for F in lowrank(*setup(U,P),1):
  a,b=trim(F);assert not ((a|b)&1536)
  masks.update([a,b,a^b])
 return [lin(U,t)for t in sorted(masks)]
from pivot import low as lowrank
def find():
 T=basis(U+[R[0]])[0];J=basis(U)[0]
 G=set(rem(T,t) for t,_ in pairs(U,R[0],Counter()))
 cnt=Counter();seen=set();alive=[];store={};Aset=set()
 for P,h in getA():
  k=rem(J,P),h
  if k in seen:continue
  seen.add(k)
  if k[0] not in store:store[k[0]]=ds(P)
  D=store[k[0]]
  W=[h&u for u in U]
  f=(R[0]^P)&h
  if solve(basis(W)[0],f)!=None:
   cnt['affine']+=1
   for d in D:alive.append([P,h,d])
   continue
  for a,b in restricted(W,f):
   A=lin(U,a)&lin(U,b)
   cnt['tested']+=1
   if rem(T,A) in G:cnt['early']+=1;continue
   assert not (a|b)&1536
   for d in D:
    Aset.add((A,d))
 print(cnt,'Aset',len(Aset),'alive',len(alive),flush=True)

 bins=[]
 S=trim(prod(V,3))
 MT=basis(Q)[0]
 D=basis([rem(MT,t)for t in S])[0]
 Z=[U[9],U[10],R[1]]
 G=[[rem(M,x&z)for x in S]for z in Z]
 kept=[]
 for A,d in Aset:
  j=solve(D,rem(MT,A&d))
  if R3.intersection(span([lin(row,j)for row in G])):kept.append([A,d])
 print('non-affine through filter',len(kept));assert not kept;return alive
def maybe(T):
 M=upto(T,R[2:],2)
 while M and len(M)<3:
  Z=trim(T+[lin(R[2:],p)for p in M])
  if len(Z)==len(T):break
  T=Z;M=upto(T,R[2:],2)
 return len(M)==3
def worker(x):
 P,h,d=x
 W=[h&u for u in U];D,K=basis(W)
 Z0,K0=basis([(one^h)&u for u in U]);e=lin(U,solve(Z0,(one^h)&(R[0]^P)))
 r=solve(D,h&(R[0]^P^e))
 t=P^R[0]^(d&lin(U,r))
 W=[(one^h)&u for u in U];Z=U+R[:2]+[d&lin(U,g)for g in K+K0]
 def rec(X,a,b):
  T=trim(Z+[a,b]+X+[d&u for u in X])
  if not maybe(T):return 0
  if not X:return 1
  x=X[-1]
  return rec(X[:-1],a,b)+rec(X[:-1],a^x,b^(d&x))
 return rec(W,0,t)

if __name__=='__main__':
 assert len(trim(T))==59 and upto(T,R,2)==[1,2]
 assert upto(trim(U+R[:1]+prod(V,3)),R,2)==[1,2]
 assert all({(t[1]&255) for t in data if not t[1]&768}==set(range(256)) for _ in [1])
 assert len(trim(quad(U)))==len(Q)+2*len(V)+1
 assert len(trim(lowspace+quad(U)))==len(lowspace)+2*len(V)+1
 assert len(trim(lowspace+[R[0]^U[9]]))==256
 print('separated helpers');run()
 print('first quartic');test()
 print('three parallel products');assert not list(other())
 print('two helper factors');assert not list(pp())
 print('one affine factor');assert not list(reach(finish()))
 print('reordered serial');F=find()
 with multiprocessing.Pool(4)as pool:print('affine branches',counts:=Counter(pool.map(worker,F,chunksize=5)))
 assert sum(k*v for k,v in counts.items())==0
 print('PASS. 10 AND excluded for local XAG, 11 AND attained by flex36.')
