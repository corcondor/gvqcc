import struct,numpy as np,hashlib,json
from pathlib import Path
p=Path('parent.kmb')
with p.open('rb') as f:
 h=struct.unpack('<16s4I9Q',f.read(104)); assert h[1:5]==(2,889,272549,4165)
 for i in range(h[4]):
  k,n=struct.unpack('<QQ',f.read(16));assert k==0;f.seek(n,1)
 end_reg=f.tell()
 f.seek(104); regs=f.read(end_reg-104)
 a={}
 while x:=f.read(16):
  k,n=struct.unpack('<QQ',x);size=1 if k==1 else 4 if k<11 else 8
  a[k]=np.memmap(p,mode='r',dtype='u1' if k==1 else '<u4' if k<11 else '<u8',offset=f.tell(),shape=(n//size,));f.seek(n,1)
c=a[1];lo,hi=125828460,177806687
assert c[lo-1]==129 and c[hi]==1
# branch is fully self-contained except the public mask; private state initialized to zero.
def counts(ops):
 return [len(ops),int(np.count_nonzero((ops&48)==48)),int(np.count_nonzero((ops&48)==32)),int(np.count_nonzero((ops&48)==16)),int(np.count_nonzero(ops&64)),int(np.count_nonzero(ops&128)),0,0,0]
s=counts(c[:lo]);n=counts(c[lo:hi]);ps={1:0,2:1,3:1,4:1,5:2,6:2,7:3,8:4,9:5}
planes={k:a[k][s[v]:s[v]+n[v]] for k,v in ps.items()}
# Full branch internal classical IDs are bounded by the original classical state.
bits=max(int(planes[8].max()),int(planes[9].max()),49139)+1
# All private classical scratch is reset after the branch.
cleanup=np.arange(49140,bits,dtype='<u4')
n[0]+=len(cleanup);n[4]+=len(cleanup)
with open('full-exact.kmb','wb') as f:
 f.write(struct.pack('<16s4I9Q',h[0],2,889,bits,4165,*n));f.write(regs)
 for k in range(1,10):
  ar=planes[k]; extra=np.full(len(cleanup),64,dtype='u1') if k==1 else cleanup if k==8 else None
  f.write(struct.pack('<QQ',k,ar.nbytes+(0 if extra is None else extra.nbytes)));ar.tofile(f)
  if extra is not None:extra.tofile(f)
 f.write(struct.pack('<QQQQQ',10,0,11,8,0))
with open('full-exact.kmb','rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
print(json.dumps(dict(parent='1708540260c05931d0a35edf911507cc100b1f99bec0b0a24788ccee3efde100',sha256=sha,Q=889,bits=bits,ops=n[0],static_paid=n[1],extracted=[lo,hi]),indent=2))
