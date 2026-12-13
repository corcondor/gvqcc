"""Replay all legal inputs and verify the new joint cofactor relation.
Requires the two owner-supplied KMBs next to parent repro.py.
Original circuit builder Syed Asad Ali (Apache-2.0); preserve NOTICE/LICENSE.
No official rerun or modified circuit.
"""
import sys,hashlib,json,collections,functools
from pathlib import Path
import numpy as np
D=Path(__file__).parent;sys.path.insert(0,str(D.parent))
from gemini_invariants import read,replay,P1
from repro import meta,mul,N
doc=json.loads((D/'joint_verified.json').read_text());assert doc['parent']==P1
K=read(D.parent/'invsqrt36_1420_5000.kmb',P1);ops=K[-1];md=meta(ops);B,gs,coins,paid=md;assert paid==1420.5
cuts={13527,13530,13617,13623,13630,13635,13660,13679,13685}
def unpack(v,n):return np.unpackbits(np.frombuffer(v.to_bytes((n+7)//8,'little'),np.uint8),bitorder='little')[:n]
def main():
 counts=collections.Counter();words=set();live=[]
 for low in range(1,N+1,262144):
  xs=np.arange(low,min(low+262144,N+1),dtype=np.uint32);n=len(xs);A=(1<<n)-1
  st,_,_=replay(ops,md,xs,cuts)
  def plain(t,j):
   f=st[t][j];assert set(f)<={0},(t,j);return f.get(0,0)
  def fixed(t,j,g):
   an=B.anf(g);z=mul(st[t][j],{m:A for m in an})
   if not z:return 0
   assert set(z)==set(an) and len(set(z.values()))==1;return next(iter(z.values()))
  h=plain(13527,9);z=plain(13527,23);x8=plain(13527,8)
  L=x8^plain(13527,20)^plain(13527,24);P10=plain(13527,30);p1=plain(13530,7);W=h^p1
  assert h==z&x8 and P10==L&(A^h) and p1==P10&x8 and not(h&p1) and not(z&p1)
  assert W&z==h and W&(A^z)==p1
  assert P10==W^(W&z)^((A^x8)&(plain(13527,20)^plain(13527,24)))
  q=[plain(13630,j) for j in range(36)];C=q[15];assert C==plain(13679,15)
  for j in (0,3,4,8,12,19,20,23,24,33):assert q[j]==plain(13527,j)==fixed(13685,j,gs[13685])
  assert q[23]==z and not(h&q[24])
  M=q[8]^q[20];L=M^q[24];T=q[4]^q[12];U=M^h
  P9=(q[4]^U)&(q[12]^U);D1=U^C^P9
  F1=L&(q[8]^h)&q[19];F2=(A^q[8]^q[19]^q[24]^C^(M&h))&D1
  assert F1==plain(13617,30)^((plain(13617,14)^q[8]^plain(13617,2))&q[19])
  assert F2==plain(13623,14)^C
  assert F1==functools.reduce(int.__and__,[fixed(13635,j,gs[13635]) for j in ops[13635][1]],A)
  assert [fixed(13660,j,gs[13660]) for j in (14,7,20)]==[D1,h,M]
  P90=(q[4]^M)&(q[12]^M);D0=M^C^P90;A0=A^q[8]^q[19]^q[24]^C
  E1=F1^(L&q[8]&q[19]);E2=F2^(A0&D0)
  a=q[3]^A^q[33]^q[12]^q[8]^z;b=q[0]^z;l=q[4]^q[8]^q[12]^q[20]^z;d=A^q[8]^q[12];m=((q[3]^d)&(q[33]^d))^d
  def F(u):
   p=(a^u)&(b^u);return z^u^p^((l^p)&(m^z^u^p))
  assert F(h)==C;E3=F(h)^F(0)
  assert E1==h&M&q[19] and E2==h&((q[19]&T)^(M&q[4]&q[12])^(C&(T^M)))
  assert not((E1|E2|E3)&(A^h)) and not(E2&(A^E1)&(A^E3))
  J=q[19]^P9;S=C&J
  assert E2==(E1&(A^(C&(A^T))))^(E3&((q[19]&(A^C))^(q[4]&q[12])))
  assert E2==(E1&(A^C^S))^(E3&(J^S))
  assert E2==((A^C)&E1)^(J&((C&E1)^((A^C)&E3)))
  hm=unpack(h,n).astype(bool);es=[unpack(e,n).astype(np.uint64) for e in (E1,E2,E3)]
  row=np.zeros(n,np.uint16);lv=np.zeros(n,np.uint64)
  for i,j in enumerate(doc['active']):row|=unpack(q[j],n).astype(np.uint16)<<i
  for j,v in enumerate(q):lv|=unpack(v,n).astype(np.uint64)<<j
  for i,e in enumerate(es):row|=e.astype(np.uint16)<<(8+i);lv|=e<<(36+i)
  words.update(map(int,np.unique(row[hm])));live.append(lv[hm])
  for c0 in (0,1):
   for j0 in (0,1):counts[f'C{c0}J{j0}']+=(h&(C if c0 else A^C)&(J if j0 else A^J)).bit_count()
  counts.update(inputs=n,h=h.bit_count(),p1=p1.bit_count(),W=W.bit_count(),E1=E1.bit_count(),E2=E2.bit_count(),E3=E3.bit_count())
  for i,k in enumerate(np.bincount((es[0][hm]+2*es[1][hm]+4*es[2][hm]).astype(np.int64),minlength=8)):counts[f'mask_{i}']+=int(k)
  print('checked',counts['inputs'],flush=True)
 assert dict(counts)==doc['counts'] and sorted(words)==doc['care_words']
 lv=np.unique(np.concatenate(live));nn=len(lv);A=(1<<nn)-1
 def bit(i):return int.from_bytes(np.packbits((lv>>np.uint64(i))&1,bitorder='little'),'little')
 e1,e2,e3=[bit(i) for i in (36,37,38)];v=[A]+[bit(i) for i in range(36)];bb={}
 for f in [e1&z for z in v]+[e3&z for z in v]:
  while f:
   p=f.bit_length()-1
   if p not in bb:bb[p]=f;break
   f^=bb[p]
 r=e2
 for p in sorted(bb,reverse=True):
  if r>>p&1:r^=bb[p]
 assert nn==doc['all_live_care_words'] and len(bb)==51 and r
 print('PASS: full-domain joint identities, care set, affine obstruction')
if __name__=='__main__':main()
