# SPDX-License-Identifier: Apache-2.0
"""Reversible anchored ghost lift; local ABI only, not a complete DQI."""
import hashlib,json,random,struct,sys
from pathlib import Path
POLY=0x1053
FAMILIES=([3877,2089,1],[2448,0,3133,0,1])
def mul(a,b):
 z=0
 while b:
  if b&1:z^=a
  b>>=1;a<<=1
  if a&4096:a^=POLY
 return z
def ev(f,x):
 v=0
 for c in f[::-1]:v=mul(v,x)^c
 return v
def seq(f,a,n=70):
 d=len(f)-1;v=list(a)
 while len(v)<n:
  w=0
  for c,x in zip(f,v[-d:]):w^=mul(c,x)
  v.append(w)
 return v
def cols_to_cx(c):
 rows=[sum(((v>>j)&1)<<i for i,v in enumerate(c)) for j in range(12)];ops=[]
 def xor(a,b):rows[b]^=rows[a];ops.append((a,b))
 for j in range(12):
  i=next(i for i in range(j,12) if rows[i]>>j&1)
  if i!=j:xor(i,j);xor(j,i);xor(i,j)
  for i in range(12):
   if i!=j and rows[i]>>j&1:xor(j,i)
 assert rows==[1<<i for i in range(12)]
 return ops[::-1]
def compile_lift(f):
 d=len(f)-1;ops=[];A=[list(range(840+12*j,852+12*j)) for j in range(d)]
 for j in range(d):
  for b in range(12):ops.append((12*j+b,A[j][b]))
 turn=[]
 m=cols_to_cx([mul(f[0],1<<b) for b in range(12)])
 for i in range(70):
  for b in range(12):ops.append((A[0][b],12*i+b))
  if i==69:break
  step=[(A[0][a],A[0][b]) for a,b in m]
  for j,c in enumerate(f[1:-1],1):
   for b in range(12):
    v=mul(c,1<<b)
    for t in range(12):
     if v>>t&1:step.append((A[j][b],A[0][t]))
  ops+=step;turn+=step;A=A[1:]+A[:1]
 ops+=turn[::-1];return ops
def direct(f):
 d=len(f)-1;ops=[(12*j+b,840+12*j+b) for j in range(d) for b in range(12)]
 for i in range(d*12):
  a=[0]*d;a[i//12]=1<<(i%12)
  for j,v in enumerate(seq(f,a)):
   for b in range(12):
    if v>>b&1:ops.append((840+i,j*12+b))
 return ops
def bits(w):return sum(v<<(12*i) for i,v in enumerate(w))
def run(ops,x):
 for a,b in ops:x^=((x>>a)&1)<<b
 return x
def expected(f,x):
 d=len(f)-1;y=[(x>>(12*i))&4095 for i in range(70)];a=[(x>>(840+12*i))&4095 for i in range(d)];g=[u^v for u,v in zip(y,a)];return bits([u^v for u,v in zip(y,seq(f,g))]+g)
def write_kmb(path,Q,ops):
 magic=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf');h=struct.pack('<4I9Q',2,Q,0,0,len(ops),0,len(ops),0,0,0,0,0,0)
 cols={1:bytes([33])*len(ops),5:b''.join(struct.pack('<I',a) for a,b in ops),6:b''.join(struct.pack('<I',b) for a,b in ops),11:bytes(8)}
 path.write_bytes(magic+h+b''.join(struct.pack('<QQ',j,len(cols.get(j,b'')))+cols.get(j,b'') for j in range(1,12)))
def read_kmb(path):
 p=path.read_bytes();h=struct.unpack_from('<4I9Q',p,16);i=104;cols={}
 while i<len(p):
  j,n=struct.unpack_from('<QQ',p,i);i+=16;cols[j]=p[i:i+n];i+=n
 assert i==len(p) and cols[1]==bytes([33])*h[4] and len(cols[5])==len(cols[6])==4*h[4]
 return list(zip(struct.unpack('<%dI'%h[4],cols[5]),struct.unpack('<%dI'%h[4],cols[6])))
def verify(f,witness=None):
 d=len(f)-1;Q=840+12*d;assert f[-1]==1 and f[0] and all(ev(f,x) for x in range(4096))
 A=direct(f);B=compile_lift(f);name,ops=min([('direct',A),('rolling',B)],key=lambda t:len(t[1]));path=Path(f'ghost_anchor_d{d}.kmb');write_kmb(path,Q,ops);tape=read_kmb(path);assert tape==ops
 for i in range(Q):
  x=1<<i;y=run(tape,x);assert y==expected(f,x)==run(A,x)==run(B,x) and run(tape[::-1],y)==x
 rng=random.Random(20261206+d);checks=0
 for _ in range(256):
  s=[rng.randrange(4096) for _ in range(70)];g=[rng.randrange(4096) for _ in range(d)];y=[u^v for u,v in zip(s,seq(f,g))];x=bits(y+s[:d]);z=run(tape,x);assert z==bits(s+g)
  m=rng.getrandbits(12*d);assert ((m&(z>>840)).bit_count()&1)==((m&((x>>840)^x)).bit_count()&1);checks+=1
 w=None
 if witness:
  a=witness['input_moments'];y=witness['tensor']['output_moments'];g=[u^v for u,v in zip(a[:d],y[:d])]
  if seq(f,g)==[u^v for u,v in zip(a,y)]:assert run(tape,bits(y+a[:d]))==bits(a+g);w=True
  else:w=False
 return dict(degree=d,Q=Q,paid=0,direct_CX=len(A),rolling_CX=len(B),chosen=name,emitted_CX=len(tape),basis_checks=Q,random_phase_checks=checks,anchor_bits=d*12,real_witness_restored_with_reference_anchors=w,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
 witness=json.loads(Path(sys.argv[1]).read_text())[0] if len(sys.argv)>1 else None
 result=[verify(f,witness) for f in FAMILIES];print(json.dumps(result,indent=2));Path('anchor_receipt.json').write_text(json.dumps(result,indent=2))
