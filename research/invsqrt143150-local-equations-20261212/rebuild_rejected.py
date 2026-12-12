# SPDX-License-Identifier: Apache-2.0
# Original circuit builder: Syed Asad Ali. See inherited NOTICE.
# Research only: this candidate has phase errors at x=1,3. Never submit.
import base64, hashlib, json, struct, zlib
from pathlib import Path
import sys
H=struct.Struct('<16s4I9Q')
P=struct.Struct('<QQ')
PIN='8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407'
REJECTED='7e380decc4b6488297c6a81e3aa1926eeab4ed1cc0f6d63f196d524d84cc3918'
PATCH='eNrFlcuWgyAMht/FNQuSIMKzeFx4XfXMbt5/sLUKGrC1juWcushHyAXytyyVFSUaQUqAqcTP7+22fCpRAjo+2XMg3lw8zYQOGYGSO2l2eMF6JCrhV6LSqVHVRR2+X7t0dy7Ack5Kuc+ToIUPemQF6utvxronffnNUKSb/xq0OCFo4d12AOwaZDK5epmlziO6P1+WGTmyypVnwhy0nCRqrt8sbTFeW0zwfGc92ABiwBjEdTPFELZsLAgj8ziyUVdtYv7sibL7sQCmEt4rFDU/cJMfy6YmxEIe0xrzFa2hE1ofa9Nee6Mi/sZU5zBQ29WDAWzRDH3bFQ3SoAe3Ovfbnerku5HHWPRhFA+l4AsLQFZrBagahLZp+trWHWnZtTUMj9VlqfNekyvLytXs9NzAS9mKyQTzps9j9zxcrNz5pmVz2uDFmv+YGRb38/PwmC/FnjmU4jWgSJBAirdskWKPWTUmkCME4u1Zmb3o9uacFYGzykUPCj1l6SeDD1z9AXWehT4='
def read(data):
 h=list(H.unpack_from(data));off=H.size
 assert h[0]==bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf') and h[1]==2
 def packet(k):
  nonlocal off
  t,n=P.unpack_from(data,off);assert t==k
  off+=16;r=data[off:off+n];off+=n;return r
 regs=[packet(0) for _ in range(h[4])]
 s={k:packet(k) for k in range(1,12)};assert off==len(data) and s[11]==bytes(8)
 ptr=[0]*12
 def pop(k,n):
  j=ptr[k];ptr[k]+=n;return s[k][j:j+n]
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
  s[1].append(o);ks={0:(),1:(7,),2:(5,6),3:(2,3,4)}[(o>>4)&3]
  for k,v in zip(ks,q):s[k]+=struct.pack('<I',v)
  if b is not None:s[8]+=struct.pack('<I',b);h[3]=max(h[3],b+1)
  if c is not None:s[9]+=struct.pack('<I',c);h[3]=max(h[3],c+1)
  if a is not None:s[10]+=a
 h[5:12]=[len(s[1]),len(s[2])//4,len(s[5])//4,len(s[7])//4,len(s[8])//4,len(s[9])//4,len(s[10])//16]
 return H.pack(*h)+b''.join(P.pack(0,len(r))+r for r in regs)+b''.join(P.pack(k,len(v))+v for k,v in s.items())
def main():
 src=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(src).hexdigest()==PIN
 h,g,r=read(src)
 p=[(o,tuple(q),b,c,bytes.fromhex(a) if a else None) for o,q,b,c,a in json.loads(zlib.decompress(base64.b64decode(PATCH)))]
 assert len(p)==112
 out=write(h,g,r[:11288]+p+r[11403:34765]+r[34770:])
 assert hashlib.sha256(out).hexdigest()==REJECTED
 dest=Path('rare_1431_25_NOT_ADOPTED.kmb')
 dest.write_bytes(out)
 print('REJECTED: phase counterexamples x=1,3; SHA256',REJECTED)
if __name__=='__main__':main()
