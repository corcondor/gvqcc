#!/usr/bin/env python3
import numpy as np, struct, mmap, sys
from pathlib import Path
parent=Path(sys.argv[1]);output=Path(sys.argv[2])
def regmap(path):
 reg={}
 with open(path,'rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as m:
  pos=104
  while pos<len(m):
   tag,n=struct.unpack_from('<QQ',m,pos);pos+=16
   if tag==0:
    l,z=struct.unpack_from('<II',m,pos);name=bytes(m[pos+8:pos+8+l]).decode()
    reg[name]=np.frombuffer(m,dtype='<u4',count=z,offset=pos+8+l).copy()
   pos+=n
  return reg,struct.unpack_from('<I',m,24)[0]
reg,B=regmap(parent);assert B==694204
qs=np.concatenate([reg['S'+str(j)]&0x7fffffff for j in range(70)])
pub=np.concatenate([reg['E'+str(j)] for j in range(4095)])
assert len(qs)==840 and len(pub)==49140 and max(pub)<B
def mul(a,b):
 v=0
 while b:
  if b&1:v^=a
  a<<=1
  if a&4096:a^=0x1053
  b>>=1
 return v
al=np.empty(4095,dtype=np.int64);al[0]=1
for i in range(1,len(al)):al[i]=mul(int(al[i-1]),2)
assert len(set(al))==4095
lg=np.zeros(4096,dtype=np.int64);lg[al]=np.arange(4095)
ks=np.arange(36,dtype=float);off=np.sqrt(ks[1:]*(4095-ks[1:]+1))
_,vec=np.linalg.eigh(np.diag(ks*(4096-2*2016)/np.sqrt(2016*(4096-2016)))+np.diag(off,1)+np.diag(off,-1))
w=np.abs(vec[:,-1]);w/=np.linalg.norm(w)
rows=np.arange(1,71,dtype=np.int64)[:,None]
def mk(seed,n,stress=False):
 rng=np.random.default_rng(seed)
 if not stress:
  weights=rng.choice(36,size=n,p=w*w);mask=rng.integers(0,4095,(n,4095),endpoint=True,dtype=np.int64)
 else:
  weights=np.arange(n)%36;mask=rng.integers(0,4096,(n,4095),dtype=np.int64)
 syn=np.zeros((n,70),np.int64);phase=np.zeros(n,dtype=bool)
 for i in np.flatnonzero(weights):
  pos=rng.choice(4095,size=int(weights[i]),replace=False)
  vals=rng.integers(1,4095,size=int(weights[i]),endpoint=True,dtype=np.int64)
  syn[i]=np.bitwise_xor.reduce(al[(lg[vals][None,:]+rows*pos[None,:])%4095],axis=1)
  phase[i]=sum(int(x).bit_count() for x in vals&mask[i,pos])%2
 return syn,mask,phase
def bits(a):return ((a[:,:,None]>>np.arange(12))&1==1).transpose(1,2,0).reshape(-1,len(a))
def pack(x):return np.ascontiguousarray(np.packbits(x,axis=1,bitorder='little')).view('<u8').reshape(-1)
with output.open('wb') as f:
 f.write(struct.pack('<I',10))
 for k,(seed,n,stress) in enumerate([(202612070832,256,False),(202612070933,256,False),(202612101731,128,True)]):
  syn,mask,phase=mk(seed,n,stress);a,b=bits(syn),bits(mask)
  for i in range(0,n,64):
   u=np.zeros(900,dtype='<u8');v=np.zeros(B,dtype='<u8')
   u[qs]=pack(a[:,i:i+64]);v[pub]=pack(b[:,i:i+64])
   f.write(struct.pack('<QQ',1230401+i+1000*k,int(pack(phase[None,i:i+64])[0])))
   u.tofile(f);v.tofile(f);pub.astype('<u4').tofile(f)
