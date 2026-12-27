import struct,collections,hashlib,json
from pathlib import Path
import numpy as np
H=struct.Struct('<16s4I9Q');P=struct.Struct('<QQ'); U=(1<<64)-1

def read(data):
 h=list(H.unpack_from(data));off=H.size;regs=[]
 def packet(k):
  nonlocal off
  t,n=P.unpack_from(data,off);assert t==k;off+=16;r=data[off:off+n];off+=n;return r
 for _ in range(h[4]):regs.append(packet(0))
 s={k:packet(k) for k in range(1,12)};ptr=[0]*12
 def pop(k,n):
  j=ptr[k];ptr[k]+=n;return s[k][j:j+n]
 rows=[]
 for o in s[1]:
  q=tuple(struct.unpack('<I',pop(k,4))[0] for k in {0:(),1:(7,),2:(5,6),3:(2,3,4)}[(o>>4)&3]);b=struct.unpack('<I',pop(8,4))[0] if o&64 else None;c=struct.unpack('<I',pop(9,4))[0] if o&128 else None;a=int.from_bytes(pop(10,16),'little') if o&127==19 else None;rows.append((o,q,b,c,a))
 return h,regs,rows

def write(h,regs,rows):
 h=h[:];s={k:bytearray() for k in range(1,12)};s[11]=bytearray(8)
 for o,q,b,c,a in rows:
  s[1].append(o)
  for k,v in zip({0:(),1:(7,),2:(5,6),3:(2,3,4)}[(o>>4)&3],q,strict=True):s[k]+=struct.pack('<I',v)
  if b is not None:s[8]+=struct.pack('<I',b)
  if c is not None:s[9]+=struct.pack('<I',c)
  if a is not None:s[10]+=int(a%(1<<128)).to_bytes(16,'little')
 h[5:12]=[len(s[1]),len(s[2])//4,len(s[5])//4,len(s[7])//4,len(s[8])//4,len(s[9])//4,len(s[10])//16]
 return H.pack(*h)+b''.join(P.pack(0,len(r))+r for r in regs)+b''.join(P.pack(k,len(v))+v for k,v in s.items())

def inspect(p):
 b=Path(p).read_bytes();h,regs,rows=read(b);assert write(h,regs,rows)==b
 for i,r in enumerate(rows):
  if r[0]&127==19:print(i,r[1],r[3],(r[4]/2**128))
 for a in range(0,len(rows),500):
  rr=rows[a:a+500];c=collections.Counter(r[0]&127 for r in rr);w=sorted(set(q for r in rr for q in r[1]));print(a, c[49]+c[48]+c[50],c[80],c[19],w)
if __name__=='__main__':
 import sys;inspect(sys.argv[1])
