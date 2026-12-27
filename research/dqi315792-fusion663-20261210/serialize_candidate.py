#!/usr/bin/env python3
import sys,struct,mmap,hashlib,subprocess,json
from pathlib import Path
root=Path(sys.argv[1]);out=Path(sys.argv[2])
names=['projection0.kmb','projection1.kmb','projection2.kmb','projection3.kmb','transform.kmb','parent_663fusion.kmb','restore.kmb']
class K:
 def __init__(self,p):
  self.f=open(p,'rb');self.m=mmap.mmap(self.f.fileno(),0,access=mmap.ACCESS_READ);self.sections=[];self.cols={};at=104
  self.q,self.b=struct.unpack_from('<II',self.m,20)
  while at<len(self.m):
   t,n=struct.unpack_from('<QQ',self.m,at);at+=16;self.sections.append((t,at,n))
   if 1<=t<=9:self.cols[t]=(at,n)
   at+=n
  assert at==len(self.m)
parts=[K(root/n) for n in names];k=parts[0]
cols={j:sum(x.cols[j][1] for x in parts) for j in range(1,10)}
h=bytearray(k.m[:104]);struct.pack_into('<I',h,24,max(x.b for x in parts))
for i,t in enumerate([1,2,5,7,8,9]):struct.pack_into('<Q',h,32+8*i,cols[t]//(1 if t==1 else 4))
assert cols[1]==479694228 and cols[2]//4==318457
# Register metadata must match exactly in all slices.
meta=lambda x:[(t,bytes(x.m[a:a+n])) for t,a,n in x.sections if not 1<=t<=9]
assert all(meta(x)==meta(k) for x in parts)
sha=hashlib.sha256();size=0
with open(out,'wb') as o:
 z=subprocess.Popen(['zstd','-q','-3','-T2','-c'],stdin=subprocess.PIPE,stdout=o)
 def put(b):
  global size
  sha.update(b);z.stdin.write(b);size+=len(b)
 put(h)
 for t,a,n in k.sections:
  put(struct.pack('<QQ',t,cols.get(t,n)))
  if 1<=t<=9:
   for x in parts:
    a0,n0=x.cols[t]
    for j in range(0,n0,8000000):put(x.m[a0+j:a0+min(j+8000000,n0)])
  else:put(k.m[a:a+n])
 z.stdin.close();assert z.wait()==0
def digest(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
receipt={'parent_sha256':'7c819f9f7c7e5e2909fb9a932cabdbff2fb4d52b66b7eb81d617029a2a26a4d9','child_sha256':sha.hexdigest(),'bytes':size,'compressed_sha256':digest(out),'compressed_bytes':out.stat().st_size,'qubits':900,'classical_bits':max(x.b for x in parts),'ops':cols[1],'static_paid':cols[2]//4,'static_paid_saved':24,'slice_sha256':{n:digest(root/n) for n in names},'official':False,'native':False,'adopted':False,'submitted':False}
print(json.dumps(receipt,indent=2),flush=True);out.with_suffix('.receipt.json').write_text(json.dumps(receipt,indent=2))
