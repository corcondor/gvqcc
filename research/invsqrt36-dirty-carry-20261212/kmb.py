# SPDX-License-Identifier: Apache-2.0
# KMB v2 columnar format, adapted from corcondor/gvqcc research/r3262_maoxin36/build_deferred.py (17a5bd3).
# Inherited attribution: Syed Asad Ali; Team ThemBones (Danish Ali), Rithvik Redrouthu,
# varianceofx, evgendvorkin, maoxin123; deferred repair Elias T.-H. Shieh and team.
import struct,hashlib,collections
H=struct.Struct('<16s4I9Q'); P=struct.Struct('<QQ')
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
def read(data):
 h=list(H.unpack_from(data)); assert h[0]==MAGIC and h[1]==2 and h[-2:]==[0,0]
 off=H.size; regs=[]
 def packet(k):
  nonlocal off
  t,n=P.unpack_from(data,off); assert t==k and off+16+n<=len(data);off+=16;r=data[off:off+n];off+=n;return r
 for _ in range(h[4]):regs.append(packet(0))
 s={k:packet(k) for k in range(1,12)};assert off==len(data) and s[11]==bytes(8)
 ptr=[0]*12
 def pop(k,n):
  j=ptr[k];ptr[k]+=n;v=s[k][j:j+n];assert len(v)==n;return v
 def integer(k):return struct.unpack('<I',pop(k,4))[0]
 rows=[]
 for o in s[1]:
  ks={0:(),1:(7,),2:(5,6),3:(2,3,4)}[(o>>4)&3]
  rows.append((o,tuple(integer(k) for k in ks),integer(8) if o&64 else None,integer(9) if o&128 else None,pop(10,16) if o&127==19 else None))
 assert all(ptr[k]==len(s[k]) for k in range(2,11)) and len(rows)==h[5]
 return h,regs,rows
def write(h,regs,rows):
 h=h[:];s={k:bytearray() for k in range(1,12)};s[11]=bytearray(8)
 for o,q,b,c,a in rows:
  s[1].append(o);ks={0:(),1:(7,),2:(5,6),3:(2,3,4)}[(o>>4)&3];assert len(ks)==len(q)
  for k,v in zip(ks,q):s[k]+=struct.pack('<I',v)
  if b is not None:s[8]+=struct.pack('<I',b);h[3]=max(h[3],b+1)
  if c is not None:s[9]+=struct.pack('<I',c);h[3]=max(h[3],c+1)
  if a is not None:s[10]+=a
 h[5:12]=[len(s[1]),len(s[2])//4,len(s[5])//4,len(s[7])//4,len(s[8])//4,len(s[9])//4,len(s[10])//16]
 return H.pack(*h)+b''.join(P.pack(0,len(r))+r for r in regs)+b''.join(P.pack(k,len(v))+v for k,v in s.items())

