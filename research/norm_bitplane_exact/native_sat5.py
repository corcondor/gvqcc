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
ops=[]
def g(k,*q,c=None,me=None):ops.append((k|(128 if c is not None else 0),q,me,c))
def lin(a,b,c):
 if c:
  for i,v in enumerate(cols(c)):
   for j in bits(v):g(33,a+i,b+j)
def shift(u):
 if not u:return
 for i in range(35):
  for j in range(i+1,35):
   if j&i==i:lin(12*j,12*i,pw(u,j-i))
  if 35&i==i:
   for b in bits(pw(u,35-i)):g(17,12*i+b)
def jet(j):
 v=[12*k+i for k in range(5) for i in P];t=list(range(840,869));o=420+3*j
 for x in v:g(17,x)
 g(49,v[0],v[1],t[0])
 for k in range(2,30):
  g(49,t[k-2],v[k],t[k-1])
  if (k+1)%6==0:
   g(33,t[k-1],o)
   if (k+1)%12==0:g(33,t[k-1],o+1)
   if (k+1)%24==0:g(33,t[k-1],o+2)
 for k in range(29,1,-1):
  g(80,t[k-1],me=C);g(32,t[k-2],v[k],c=C)
 g(80,t[0],me=C);g(32,v[0],v[1],c=C)
 for x in v:g(17,x)
 g(64,me=C)
prev=0
for j,u in enumerate(U):
 shift(u^prev);jet(j);prev=u
shift(prev);g(17,888);g(17,888)
codes=bytearray();a={i:array('I') for i in range(2,10)}
for k,ws,me,co in ops:
 codes.append(k)
 for j,v in zip({0:(),1:(7,),2:(5,6),3:(2,3,4)}[(k&48)>>4],ws):a[j].append(v)
 if k&64:a[8].append(me)
 if k&128:a[9].append(co)
path='norm_jet_saturated5.kmb'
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
assert h=='9f867b6371604a0a9e4270dc385f32abaedbf638918b7e7475f6ea17b077b24f'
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
   G=[0]*(35-w)+G
   words=G[:-1]+[r.randrange(4096) for i in range(35)]
   q=[(words[i//12]>>(i%12))&1 for i in range(840)]+[0]*49;out=q[:]
   for j,u in enumerate(U):
    k=min(cnt[u],5)
    for b in range(3):out[420+3*j+b]^=(k>>b)&1
   ini.append(q);want.append(out)
 n=len(ini);ini=np.array(ini,dtype=bool).T;want=np.array(want,dtype=bool).T
 c=km.Circuit.from_file(path,format='kmb')
 s=km.Simulator(batch_size=n,debug_print=False,counting_operations=True,seed=seed)
 s.use_same_registers_as(c);qs=km.array([km.q(i) for i in range(Q)])
 ms=km.array([km.b(i) for i in range(C)])
 M=np.random.default_rng(seed+891).integers(0,2,(C,n),dtype=np.uint8).astype(bool)
 s.write_across_shots(qs,ini);s.write_across_shots(ms,M);s.do(c);got=s.read_across_shots(qs)
 err=dict(data=int((got[:420]^want[:420]).any(axis=0).sum()),targets=int((got[420:609]^want[420:609]).any(axis=0).sum()),untouched=int((got[609:840]^want[609:840]).any(axis=0).sum()),ancilla=int(got[840:].any(axis=0).sum()),mask=int((s.read_across_shots(ms)^M).any(axis=0).sum()),private=int(s.read_across_shots(km.array([km.b(C)])).any(axis=0).sum()),phase=int(s.read_phase_flipped_across_shots().sum()))
 assert not any(err.values()),err
 st=s.operation_statistics()
 return dict(shots=n,seed=seed,errors=err,mean_paid=int(st.num_toffoli_like)/n,native_stats=dict(st))
rec=dict(scope='norm polynomial input, dirty min(count,5) XOR outputs; not raw syndrome',sha256=h,kickmix='1.0.0',native=[run(17),run(73)])
open('native_sat5_receipt.json','w').write(json.dumps(rec,indent=2))
print(json.dumps(rec),flush=True)
