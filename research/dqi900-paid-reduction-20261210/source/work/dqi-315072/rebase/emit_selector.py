'''Exact physical two-coordinate wrapper for pinned KMB. No sampled decision in emitted circuit.
The cost estimator is the classical cell projection (96 dummy measurements). The
coordinate transform is exact for a legal syndrome, irrespective of estimator.
Apache-2.0: retain parent attribution and notices.
'''
import sys,struct,mmap,hashlib,os,json
from pathlib import Path
from array import array
import numpy as np
SHA='fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb'
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
class K:
 def __init__(self,p):
  self.f=open(p,'rb');self.m=mmap.mmap(self.f.fileno(),0,access=mmap.ACCESS_READ);self.h=list(struct.unpack_from('<4I9Q',self.m,16));self.sections=[];self.cols={};self.reg={};at=104
  while at<len(self.m):
   t,n=struct.unpack_from('<QQ',self.m,at);at+=16;self.sections.append((t,at,n));
   if 1<=t<=9:self.cols[t]=(at,n)
   if t==0:
    a,b=struct.unpack_from('<II',self.m,at);s=self.m[at+8:at+8+a].decode();self.reg[s]=list(struct.unpack_from('<'+'I'*b,self.m,at+8+a))
   at+=n
  assert at==len(self.m)
class Ops:
 def __init__(self):self.c={j:array('B' if j==1 else 'I') for j in range(1,10)}
 def op(self,r,a=0,b=0,t=0,m=0,c=0):
  self.c[1].append(r);n=(r>>4)&3
  if n==1:self.c[7].append(a)
  if n==2:self.c[5].append(a);self.c[6].append(b)
  if n==3:self.c[2].append(a);self.c[3].append(b);self.c[4].append(t)
  if r&64:self.c[8].append(m)
  if r&128:self.c[9].append(c)
 def cx(self,a,b):self.op(194,m=b,c=a)
 def set(self,b,v=0):self.op(64+v,m=b)
 def x(self,b):self.op(66,m=b)
 def push(self,b):self.op(129,c=b)
 def pop(self):self.op(1)
 def swap(self,a,b):self.cx(a,b);self.cx(b,a);self.cx(a,b)
def mul(a,b):
 v=0
 while b:
  if b&1:v^=a
  a<<=1
  if a&4096:a^=0x1053
  b>>=1
 return v
def pow2(k):
 v=1
 for _ in range(k):v=mul(v,2)
 return v
def linear(s):
 rows=[sum(((mul(s,1<<j)>>i)&1)<<j for j in range(12)) for i in range(12)];ops=[]
 for j in range(12):
  i=next(k for k in range(j,12) if (rows[k]>>j)&1)
  if i!=j:rows[i],rows[j]=rows[j],rows[i];ops.append((34,i,j))
  for i in range(12):
   if i!=j and (rows[i]>>j)&1:rows[i]^=rows[j];ops.append((33,j,i))
 assert rows==[1<<j for j in range(12)]
 ops=ops[::-1]
 for x in range(4096):
  v=x
  for op,i,j in ops:
   if op==33:v^=((v>>i)&1)<<j
   else:
    a=((v>>i)^(v>>j))&1;v^=(a<<i)|(a<<j)
  assert v==mul(s,x)
 return ops
def lengths(part,j):
 if isinstance(part,Ops):return len(part.c[j])*(1 if j==1 else 4)
 k,offset=part;return k.cols[j][1]
def emit_file(path,k,B,parts):
 lens={j:sum(lengths(p,j) for p in parts) for j in range(1,10)};h=k.h[:];h[2]=B
 for i,j in enumerate([1,2,5,7,8,9],4):h[i]=lens[j]//(1 if j==1 else 4)
 with open(path,'wb') as out:
  out.write(k.m[:16]);out.write(struct.pack('<4I9Q',*h))
  for t,at,n in k.sections:
   out.write(struct.pack('<QQ',t,lens.get(t,n)))
   if not 1<=t<=9:out.write(k.m[at:at+n]);continue
   for part in parts:
    if isinstance(part,Ops):part.c[t].tofile(out);continue
    src,off=part;a,z=src.cols[t]
    if not off or t not in (8,9):
     for i in range(a,a+z,8_000_000):out.write(src.m[i:min(i+8_000_000,a+z)])
    else:
     for i in range(a,a+z,8_000_000):
      x=np.frombuffer(src.m,dtype='<u4',count=min(8_000_000,a+z-i)//4,offset=i);assert int(x.max(initial=0))<src.h[2];(x+off).tofile(out)
 print(path,h[1:5],Path(path).stat().st_size,flush=True);return h

def main():
 src,proj,out=sys.argv[1:4];assert sha(src)==SHA
 k,p=K(src),K(proj);B=k.h[2];assert p.h[2]==B+12;B1=B;B2=2*B+12;c0=B1+B;c1=B2+B;sel=3*B+24;eq=sel+1;diff=sel+2;NEW=sel+3
 E=[k.reg['E'+str(j)] for j in range(4095)];S=[[v&0x7fffffff for v in k.reg['S'+str(j)]] for j in range(70)]
 assert all(len(w)==12 for w in E+S) and all(x<B for w in E for x in w)
 prep=[Ops(),Ops()]
 for sh,base in [(0,B1),(1,B2)]:
  for j in range(4095):
   for a,b in zip(E[(j-sh)%4095],E[j]):prep[sh].cx(a,b+base)
 select=Ops();select.set(sel);select.set(eq,1);select.set(diff)
 for j in range(11,-1,-1):
  select.push(eq);select.push(c0+j);select.x(c1+j);select.op(193,m=sel,c=c1+j);select.x(c1+j);select.pop();select.pop()
  select.cx(c0+j,diff);select.cx(c1+j,diff);select.op(192,m=eq,c=diff);select.set(diff)
 select.set(eq)
 qops=[]
 for i in range(70):
  for op,a,b in linear(pow2(i+1)):qops.append((op,S[i][a],S[i][b]))
 select.push(sel)
 for op,a,b in qops:select.op(op,a,b)
 for j in range(1,4095):
  for a,b in zip(E[0],E[j]):select.swap(a,b)
 select.pop()
 # Clear private projected states before parent. This cannot affect selector or parent.
 for j in range(B,sel):select.set(j)
 restore=Ops();restore.push(sel)
 for j in range(4094,0,-1):
  for a,b in zip(E[0],E[j]):restore.swap(a,b)
 for op,a,b in reversed(qops):restore.op(op,a,b)
 restore.pop();restore.set(sel)
 # same register metadata for all chunks, for native sequential replay.
 emit_file('selector_projection0.kmb',k,c0+12,[prep[0],(p,B1)])
 emit_file('selector_projection1.kmb',k,c1+12,[prep[1],(p,B2)])
 emit_file('selector_transform.kmb',k,NEW,[select]);emit_file('selector_restore.kmb',k,sel+1,[restore]);
 full=emit_file(out,k,NEW,[prep[0],(p,B1),prep[1],(p,B2),select,(k,0),restore]);assert full[4]<499_000_000
 rec={'parent_sha256':SHA,'projection_sha256':sha(proj),'child_sha256':sha(out),'qubits':full[1],'classical_bits':full[2],'ops':full[4],'static_paid':full[5],'selector':sel,'count0':c0,'count1':c1,'phase_projection_dummy_HMR':96,'coordinate_basis_checks':70*4096,'note':'two private classical projections then one whole physical parent, no sampling labels or extra paid; no universal correctness claim'}
 Path('build_receipt.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
if __name__=='__main__':main()
