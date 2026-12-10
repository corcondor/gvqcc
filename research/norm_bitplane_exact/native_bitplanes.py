from array import array
from functools import lru_cache
import itertools, math, random, struct, hashlib, json
N=4095;Q=889;C=N*12
E=[1]*(2*N);L=[-1]*4096
for i in range(N):
 a=E[i];L[a]=i;E[i+N]=a
 if i+1<N:E[i+1]=(a<<1)^(0x1053 if a&2048 else 0)
assert len(set(E[:N]))==N
def m(a,b):return E[L[a]+L[b]] if a and b else 0
def pw(a,k):return 1 if not k else E[L[a]*k%N] if a else 0
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
U=[E[65*j] for j in range(63)]
SUB=[a for a in range(4096) if pw(a,64)==a]
P=next(c for c in itertools.combinations(range(12),6) if len({sum(((a>>i)&1)<<j for j,i in enumerate(c)) for a in SUB})==64)
@lru_cache(None)
def cols(a):return tuple(m(a,1<<i) for i in range(12))
DS=[35,17,8,4,2,1]
def enc(a):return sum(((a>>i)&1)<<j for j,i in enumerate(P))
DEC={enc(a):a for a in SUB};assert len(DEC)==64
BASE=[];z=0
for d in DS:BASE.append(z);z+=d*6
assert z==402
OUT=402;SCR=list(range(840,845))
def trim(a):
 while a and not a[-1]:a.pop()
 return a
def divmodp(a,b):
 a=a[:];assert b;q=[0]*max(0,len(a)-len(b)+1);bi=pw(b[-1],-1)
 while len(a)>=len(b):
  k=len(a)-len(b);v=m(a[-1],bi);q[k]=v
  for j,x in enumerate(b):a[k+j]^=m(v,x)
  trim(a)
 return trim(q),a
def gcd(a,b):
 while b:a,b=b,divmodp(a,b)[1]
 return [m(x,pw(a[-1],-1)) for x in a] if a else []
def divexact(a,b):
 q,r=divmodp(a,b);assert not r;return q
def planes(G):
 out=[]
 for d in DS:
  der=trim([G[i+1] if i%2==0 else 0 for i in range(len(G)-1)])
  b=divexact(G,gcd(G,der));assert len(b)-1<=d and b[-1]==1
  h=divexact(G,b);assert all(h[i]==0 for i in range(1,len(h),2))
  G=[pw(h[i],2048) for i in range(0,len(h),2)]
  out.append([0]*(d-(len(b)-1))+b)
 assert G==[1];return out
ops=[]
def g(k,*w,me=None,c=None):ops.append((k|(128 if c is not None else 0),w,me,c))
@lru_cache(None)
def mat(c):return [enc(m(c,DEC[1<<j])) for j in range(6)]
def lin(a,b,c):
 for i,v in enumerate(mat(c)):
  for j in range(6):
   if (v>>j)&1:g(33,a+i,b+j)
def shift(base,d,u):
 if not u:return
 for i in range(d):
  for j in range(i+1,d):
   if i&j==i:lin(base+6*j,base+6*i,pw(u,j-i))
  if i&d==i:
   v=enc(pw(u,d-i))
   for j in range(6):
    if v>>j&1:g(17,base+6*i+j)
def zero(base,dst):
 w=list(range(base,base+6))
 for v in w:g(17,v)
 g(49,w[0],w[1],SCR[0])
 for j in range(2,6):g(49,SCR[j-2],w[j],SCR[j-1])
 g(33,SCR[-1],dst)
 for j in range(5,1,-1):
  g(80,SCR[j-1],me=C);g(32,SCR[j-2],w[j],c=C)
 g(80,SCR[0],me=C);g(32,w[0],w[1],c=C)
 for v in w:g(17,v)
 g(64,me=C)
for b,(base,d) in enumerate(zip(BASE,DS)):
 prev=0
 for j,u in enumerate(U):
  shift(base,d,u^prev);zero(base,OUT+j*6+b);prev=u
 shift(base,d,prev)
g(17,888);g(17,888)
codes=bytearray();a={i:array('I') for i in range(2,10)}
for k,ws,me,co in ops:
 codes.append(k)
 for j,v in zip({0:(),1:(7,),2:(5,6),3:(2,3,4)}[(k&48)>>4],ws):a[j].append(v)
 if k&64:a[8].append(me)
 if k&128:a[9].append(co)
path='exact_norm_bitplanes.kmb'
with open(path,'wb') as f:
 f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'))
 f.write(struct.pack('<4I9Q',2,Q,C+1,4165,len(codes),len(a[2]),len(a[5]),len(a[7]),len(a[8]),len(a[9]),0,0,0))
 for i in range(4165):
  isq=i<70;j=i if isq else i-70;name=('S' if isq else 'E')+str(j)
  b=struct.pack('<2I',len(name),12)+name.encode()+struct.pack('<12I',*[(0x80000000 if isq else 0)+12*j+k for k in range(12)])
  f.write(struct.pack('<2Q',0,len(b)));f.write(b)
 f.write(struct.pack('<2Q',1,len(codes)));f.write(codes)
 for j in range(2,10):f.write(struct.pack('<2Q',j,4*len(a[j])));a[j].tofile(f)
 f.write(struct.pack('<2Q',10,0));f.write(struct.pack('<3Q',11,8,0))
h=hashlib.sha256(open(path,'rb').read()).hexdigest()
print('KMB_SHA',h,'ops',len(ops),'projection',P,flush=True)
assert h=='0d9a21d806841fe0957dc69329dc12a4fe8e04d67eac3b8f7b9a6a0fe86b6cf4'
import kickmix as km,numpy as np
def run(seed):
 r=random.Random(seed);ini=[];want=[]
 for w in range(36):
  for kind in range(4):
   pool=[j for j in range(N) if kind==0 or (kind==1 and j%63==7) or (kind==2 and math.gcd(j,N)==1) or (kind==3 and j>=71)]
   xs=r.sample(pool,w);G=[1];cnt={u:0 for u in U}
   for x in xs:
    u=pw(E[x],65);cnt[u]+=1;B=[0]*(len(G)+1)
    for i,v in enumerate(G):B[i]^=m(u,v);B[i+1]^=v
    G=B
   pp=planes(G)
   q=[r.randrange(2) for i in range(840)]+[0]*49
   for base,Pp in zip(BASE,pp):
    for i,v in enumerate(Pp[:-1]):
     for j in range(6):q[base+6*i+j]=(enc(v)>>j)&1
   out=q[:]
   for j,u in enumerate(U):
    for b in range(6):out[OUT+6*j+b]^=(cnt[u]>>b)&1
   ini.append(q);want.append(out)
 n=len(ini);ini=np.array(ini,dtype=bool).T;want=np.array(want,dtype=bool).T
 c=km.Circuit.from_file(path,format='kmb')
 s=km.Simulator(batch_size=n,debug_print=False,counting_operations=True,seed=seed)
 s.use_same_registers_as(c);qs=km.array([km.q(i) for i in range(Q)])
 ms=km.array([km.b(i) for i in range(C)])
 M=np.random.default_rng(seed+891).integers(0,2,(C,n),dtype=np.uint8).astype(bool)
 s.write_across_shots(qs,ini);s.write_across_shots(ms,M);s.do(c);got=s.read_across_shots(qs)
 err=dict(data=int((got[:402]^want[:402]).any(axis=0).sum()),targets=int((got[402:780]^want[402:780]).any(axis=0).sum()),untouched=int((got[780:840]^want[780:840]).any(axis=0).sum()),ancilla=int(got[840:].any(axis=0).sum()),mask=int((s.read_across_shots(ms)^M).any(axis=0).sum()),private=int(s.read_across_shots(km.array([km.b(C)])).any(axis=0).sum()),phase=int(s.read_phase_flipped_across_shots().sum()))
 assert not any(err.values()),err
 st=s.operation_statistics()
 return dict(shots=n,seed=seed,errors=err,mean_paid=int(st.num_toffoli_like)/n,native_stats=dict(st))
rec=dict(scope='six padded multiplicity bitplanes supplied, exact count XOR; not raw syndrome or norm polynomial input',sha256=h,kickmix='1.0.0',native=[run(17),run(73)])
open('native_bitplane_receipt.json','w').write(json.dumps(rec,indent=2))
print(json.dumps(rec),flush=True)
