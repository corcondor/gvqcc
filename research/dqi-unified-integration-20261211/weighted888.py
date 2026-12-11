# SPDX-License-Identifier: Apache-2.0
# Reuse #394/#676 natural-order weighted moment shear and #672 packed return.
# 888Q physical P + retained 35 moments ABI, NOT raw-S.
import hashlib,struct,json,collections,sys,random
from pathlib import Path
import numpy as np
import packed_return as pr
import packed_quotient as pq
import solve,forney as f
Q=888;PUB=49140;F=4096;M=4095
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
def sha(p):
 with open(p,'rb') as r:return hashlib.file_digest(r,'sha256').hexdigest()
def build_shear():
 t=pr.Tape();w=[tuple(range(12*i,12*i+12)) for i in range(70)]
 d=w[:35][::-1];y=w[35:]
 def rec(lo,hi):
  if hi-lo<2:return
  mid=(lo+hi)//2
  rec(mid,hi)
  t.toeplitz(d,y[lo:mid],y[mid:hi],mid-lo-1,1,-1,True)
  rec(lo,mid)
 rec(0,35)
 for i in range(17):
  for a,b in zip(y[i],y[34-i]):
   t.cx(a,b);t.cx(b,a);t.cx(a,b)
 assert sum(g[0]==1 for g in t.ops)==6174
 _,_,_,_,_,work=pq.layout(17)
 for label,ops in [('forward',t.ops),('reverse',reversed(t.ops))]:
  c=solve.emit(ops,work)
  r=solve.serialize(c,'weighted_'+label+'.kmb');print(label,r,flush=True)
def read(p):
 with open(p,'rb') as r:
  assert r.read(16)==MAGIC
  v,q,b,n=struct.unpack('<4I',r.read(16));assert v==2 and q==Q
  h=struct.unpack('<9Q',r.read(72));regs=[]
  for i in range(n):
   k,l=struct.unpack('<QQ',r.read(16));assert k==0;regs.append(r.read(l))
  a={}
  while x:=r.read(16):
   k,l=struct.unpack('<QQ',x)
   if k<=9:
    dt='u1' if k==1 else '<u4';a[k]=np.memmap(p,mode='r',dtype=dt,offset=r.tell(),shape=(l//np.dtype(dt).itemsize,)) if l else np.array([],dtype=dt)
   r.seek(l,1)
 return b,h,a
def build():
 build_shear()
 _,hf,fw=read('weighted_forward.kmb');b,hs,s=read('deferred_stage.kmb');_,hr,rv=read('weighted_reverse.kmb')
 o=s[1];inds=np.flatnonzero(o&128);cs=s[9];jj=np.flatnonzero(cs<PUB);pos=inds[jj]
 assert np.all(o[pos]==160) and len(jj)==PUB and np.array_equal(cs[jj],np.arange(PUB))
 exp=[];x=1
 for i in range(M):exp.append(x);x=f.mul(x,2)
 assert x==1
 invx=[f.powf(x,4094) for x in exp]
 cols=[tuple(12*j+k for k in f.bits(f.mul(v,1<<i))) for j,v in enumerate(invx) for i in range(12)]
 reps=np.ones(len(o),np.uint8);reps[pos]=[len(cols[i]) for i in range(PUB)]
 co=np.repeat(cs,reps[inds]);offset=np.cumsum(reps[inds],dtype=np.int64)-reps[inds]
 for i,j in enumerate(jj):co[offset[j]:offset[j]+len(cols[i])]=cols[i]
 ar=(o&48)>>4
 a={1:np.repeat(o,reps),9:co}
 for k in (2,3,4,7,8):a[k]=s[k]
 for k in (5,6):a[k]=np.repeat(s[k],reps[ar==2])
 n=lambda k:len(fw[k])+len(a[k])+len(rv[k])
 h=(n(1),hf[1]+hs[1]+hr[1],n(5),n(7),n(8),n(9),0,0,0)
 out='weighted888.kmb'
 with open(out,'wb') as w:
  w.write(MAGIC+struct.pack('<4I',2,Q,b,4165)+struct.pack('<9Q',*h))
  def packet(k,z):w.write(struct.pack('<QQ',k,len(z)));w.write(z)
  for name,i,quantum in [(f'P{i}',i,True) for i in range(35)]+[(f'S{i}',i+35,True) for i in range(35)]+[(f'E{i}',i,False) for i in range(4095)]:
   z=name.encode();packet(0,struct.pack('<II',len(z),12)+z+b''.join(struct.pack('<I',(12*i+j)|(0x80000000 if quantum else 0)) for j in range(12)))
  for k in range(1,10):
   w.write(struct.pack('<QQ',k,n(k)*(1 if k==1 else 4)))
   for z in (fw[k],a[k],rv[k]):z.tofile(w)
  packet(10,b'');packet(11,struct.pack('<Q',0))
 receipt=dict(Q=Q,bits=b,ops=h[0],paid=h[1],hmr=h[4],sha256=sha(out),stage_sha256=sha('deferred_stage.kmb'),scope='P + retained 35 moments, fixed profile. NOT raw-S')
 Path('weighted888-build.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt,flush=True)
def words(a):
 return [sum(int(a[12*i+k])<<k for k in range(12)) for i in range(len(a)//12)]
def bits(a):
 return ((np.array(a,dtype=np.uint16)[:,None]>>np.arange(12,dtype=np.uint16))&1).reshape(-1).astype(bool)
def series(p,nw):
 s=[]
 for k in range(70):
  z=nw[34-k] if k<35 else 0
  for j in range(1,min(k,35)+1):z^=f.mul(p[35-j],s[k-j])
  s.append(z)
 return s
def product(p,z):
 o=[0]*(len(p)+len(z)-1)
 for i,a in enumerate(p):
  for j,b in enumerate(z):o[i+j]^=f.mul(a,b)
 return o
def trace(a):
 r=0
 for _ in range(12):r^=a;a=f.mul(a,a)
 return r
def profiles(p):
 a=[f.powf(v,2048) for v in p[::2]];b=[f.powf(v,2048) for v in p[1::2]]
 def trim(a):
  while a and not a[-1]:a.pop()
  return a
 def rem(a,b):
  a=trim(a[:]);b=trim(b[:]);z=f.powf(b[-1],4094)
  while len(a)>=len(b):
   k=len(a)-len(b);v=f.mul(z,a[-1])
   for i,w in enumerate(b):a[k+i]^=f.mul(v,w)
   trim(a)
  return a
 a=rem(a,b);r=[]
 while a:r.append(len(a)-1);b,a=a,rem(b,a)
 return r
def native():
 import kickmix as km
 c=km.Circuit.from_file('weighted888.kmb');B=c.num_bits
 qs=km.array([km.q(i) for i in range(Q)]);bs=km.array([km.b(i) for i in range(B)])
 a=np.fromfile('deferred_fixture.bin',dtype='<u8');assert len(a)==Q+B+1
 unpack=lambda x:((x[:,None]>>np.arange(64,dtype=np.uint64))&1).astype(bool)
 oq=unpack(a[:Q]);ob=unpack(a[Q:Q+B]);oph=unpack(a[-1:])[0];q=np.zeros_like(oq)
 for i in range(64):
  p=words(oq[:420,i])+[1];N=words(oq[420:840,i])
  Nw=[f.mul(N[-1],p[0])]+[N[j-1]^f.mul(N[-1],p[j]) for j in range(1,35)]
  q[:840,i]=bits(p[:-1]+series(p,Nw)[:35])
 panels=[('pinned_fixed',q,ob,oph,64)]
 rng=random.Random(202612110909);pads=[x for x in range(1,F) if trace(x)][:17]
 ex=[];x=1
 for _ in range(M):ex.append(x);x=f.mul(x,2)
 lg={x:i for i,x in enumerate(ex)}
 for panel in range(2):
  q=np.zeros((Q,64),dtype=bool);b=np.zeros((B,64),dtype=bool);ph=np.zeros(64,dtype=bool);inc=0
  for i in range(64):
   wt=(panel*64+i)%36;roots=rng.sample(ex,wt)
   if panel==0 and i==0:roots=[ex[117*j] for j in range(35)];wt=35
   amps=[rng.randrange(1,F) for _ in roots];p=[1]
   for x in roots:p=product(p,[x,1])
   if (35-wt)%2:p=product(p,[0,1])
   for k in pads[:(35-wt)//2]:p=product(p,[k,1,1])
   inc+=profiles(p)==list(range(16,-1,-1))
   sy=[0]*35
   for x,e in zip(roots,amps):
    v=e
    for j in range(35):v=f.mul(v,x);sy[j]^=v
   mask=[rng.randrange(F) for _ in range(M)]
   q[:840,i]=bits(p[:-1]+sy);b[:PUB,i]=bits(mask)
   ph[i]=sum((mask[lg[x]]&e).bit_count() for x,e in zip(roots,amps))%2
  panels.append((f'broad_{panel}',q,b,ph,inc))
 results=[]
 for label,q,b,ph,inc in panels:
  for seed in (37,217):
   sim=km.Simulator(batch_size=64,seed=seed,counting_operations=True);sim.use_same_registers_as(c);sim.write_across_shots(qs,q);sim.write_across_shots(bs,b);sim.do(c)
   qr=sim.read_across_shots(qs);br=sim.read_across_shots(bs);phase=sim.read_phase_flipped_across_shots()
   re=np.any(qr[:840]!=q[:840],axis=0);sk=np.any(qr[840:]!=q[840:],axis=0);pe=phase!=ph;mk=np.any(br[:PUB]!=b[:PUB],axis=0)
   row=dict(panel=label,seed=seed,n=64,in_profile=inc,restore=int(re.sum()),workspace=int(sk.sum()),phase=int(pe.sum()),mask=int(mk.sum()),union=int((re|sk|pe|mk).sum()),paid=int(sim.operation_statistics().num_toffoli_like)/64)
   results.append(row);print(row,flush=True);Path('weighted888-native.json').write_text(json.dumps(results,indent=2)+'\n')
 assert not any(r['union'] for r in results if r['panel']=='pinned_fixed')
if __name__=='__main__':
 if '--native-only' not in sys.argv:build()
 native()
