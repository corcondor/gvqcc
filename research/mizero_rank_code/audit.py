#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Reproduce the rank-code switching audit on the #466 research baseline.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh and team;
Mizero Lucky Gall. Retain inherited NOTICE and LICENSE. Not an official verifier.
"""
import collections, random, json, math, base64, lzma, sys
from itertools import combinations
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'mizero_joint_phase_functional_rank'))
from reproduce import read,write,reconstruct,sha,DONOR_B64,fuse,test
SOURCE='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
TARGET='5ef545ec0f00c2765f43fe021a1a61af12225c800c6f8a6b6ba3b25e52cf1704'
W=[24,22,27,31,25,29,26,28,33,32]
CUTS=[34713,34731,34782,34833,34936,35039]
def mask(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
def pack(x,n):return np.unpackbits(np.frombuffer(x.to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little',count=n)
def capture(rows,xs,seed,nb):
 F=(1<<len(xs))-1;q=[mask((xs>>i)&1) for i in range(22)]+[0]*14;b=[0]*nb;s=[F];occ=collections.Counter();sn={}
 for i,(raw,w,m,c,ang) in enumerate(rows):
  if i in CUTS:sn[i]=q[:]
  k=raw&127;g=s[-1] if c is None else s[-1]&b[c]
  if raw==129:s.append(g)
  elif raw==1:s.pop()
  elif k in (17,33,49):
   for j in w[:-1]:g&=q[j]
   q[w[-1]]^=g
  elif k in (34,50):
   if k==50:g&=q[w[0]]
   a,t=w[-2:];d=g&(q[a]^q[t]);q[a]^=d;q[t]^=d
  elif k==80:
   occ[m]+=1;coin=random.Random((seed<<40)+(m<<16)+occ[m]).getrandbits(len(xs))
   q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
  elif k==64:b[m]&=~g
  elif k==65:b[m]|=g
  elif k==66:b[m]^=g
  elif k not in (0,16,19,32,48):raise ValueError(raw)
 assert len(s)==1
 assert q==[mask((xs>>i)&1) for i in range(22)]+[0]*14
 return sn
def rank(vs):
 B={}
 for x in vs:
  x=int(x)
  while x:
   j=x.bit_length()-1
   if j in B:x^=B[j]
   else:B[j]=x;break
 return len(B)
def get_masks(sn,n):
 p=np.zeros(n,dtype=np.uint16)
 for j,w in enumerate(W):p|=pack(sn[CUTS[0]][w],n).astype(np.uint16)<<j
 return {int(v):mask(p==v) for v in np.unique(p)}
def simulate(rows,qs,sm):
 q=qs[:];j=0
 for op,w,*_ in rows:
  a,b,*t=w
  if op==33:
   if b!=23:q[b]^=q[a]
  elif op==50:
   assert a==23
   if sm>>j&1:q[b],q[t[0]]=q[t[0]],q[b]
   j+=1
  else:raise ValueError(op)
 return q
def optimize(rows,sn,masks):
 patches=[]
 for A,B in zip(CUTS,CUTS[1:]):
  ops=rows[A:B];n=sum(o[0]==50 for o in ops);valid=[]
  for p,g in masks.items():
   start=[v&g for v in sn[A]];end=[v&g for v in sn[B]]
   allow=[sm for sm in range(1<<n) if simulate(ops,start,sm)==end];assert allow
   valid.append(allow)
  best=None
  for k in range(n+1):
   for v in range(1<<n):
    if v.bit_count()!=k:continue
    for one in range(1<<n):
     if one&v:continue
     opts=[[m for m in a if m&~v==one] for a in valid]
     if all(opts):best=(v,one,[a[0] for a in opts]);break
    if best:break
   if best:break
  v,one,sel=best
  patches.append(dict(A=A,B=B,old=n,new=v.bit_count(),v=v,one=one,sel=sel,patterns=list(masks),allowed=[len(a) for a in valid]))
 return patches
def solve(cols,target):
 B={};labels=[]
 for i,v in enumerate(cols):
  x=v;t=1<<i
  while x:
   j=x.bit_length()-1
   if j in B:a,b=B[j];x^=a;t^=b
   else:B[j]=(x,t);break
 t=0;x=target
 while x:
  j=x.bit_length()-1;assert j in B
  a,b=B[j];x^=a;t^=b
 return [i for i in range(len(cols)) if t>>i&1]
def row(op,*w):return (op,tuple(w),None,None,None)
def synth(rows,patches):
 out=[];pmap={p['A']:p for p in patches};i=0
 while i<len(rows):
  if i not in pmap:out.append(rows[i]);i+=1;continue
  p=pmap[i];j=0
  cols=[(1<<len(p['patterns']))-1]+[sum(((v>>k)&1)<<i for i,v in enumerate(p['patterns'])) for k in range(10)]
  for o in rows[p['A']:p['B']]:
   op,w,*_=o
   if op==33:
    if w[1]!=23:out.append(o)
   else:
    a,b,t=w;assert op==50 and a==23
    if p['v']>>j&1:
     m=sum(((v>>j)&1)<<k for k,v in enumerate(p['sel']))
     g=[row(17,23) if k==0 else row(33,W[k-1],23) for k in solve(cols,m)]
     out+=g+[o]+g[::-1]
    elif p['one']>>j&1:out.append(row(34,b,t))
    j+=1
  i=p['B']
 return out
def extract(rows,A,B,w,p):
 n=len(w);q=[0]*36
 for j,k in enumerate(w):q[k]=1<<j
 for j,k in enumerate(W):q[k]=((p>>j)&1)<<n
 for op,ws,*_ in rows[A:B]:
  a,b,*t=ws
  if op==33:q[b]^=q[a]
  elif op==50:
   assert q[a] in (0,1<<n)
   if q[a]:q[b],q[t[0]]=q[t[0]],q[b]
  else:raise ValueError(op)
 assert q[23]==q[35]==0 and all(q[k]<(1<<n) for k in w)
 return tuple(q[k] for k in w)
def rank_audit(rows,sn,masks):
 results=[]
 for A,B,w in [(34713,34731,list(range(4,12))),(34731,34833,list(range(4))),(34833,35039,list(range(12,20))),(34713,35039,list(range(20)))]:
  mats={p:extract(rows,A,B,w,p) for p in masks}
  sp={p:rank([sn[A][k]&g for k in w]+[g])-1 for p,g in masks.items()}
  full=[p for p in masks if sp[p]==len(w)]
  uniq=list(dict.fromkeys(mats[p] for p in full))
  d=[rank([a^b for a,b in zip(x,y)]) for x,y in combinations(uniq,2)]
  m=len(uniq);bound=math.ceil(sum(d)/(m*m//4)) if m>1 else 0
  allm=list(dict.fromkeys(mats.values()))
  theoretical=sum(rank([a^b for a,b in zip(x,y)]) for x,y in combinations(allm,2))
  results.append(dict(A=A,B=B,affine_ranks=sp,full_bands=full,distinct_matrices=m,pair_rank_distances=d,rank_code_lower_bound=bound,all_matrix_rank_sum=theoretical,existing=sum(o[0]==50 for o in rows[A:B])))
 return results
def main():
 raw=fuse(reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True))));assert sha(raw)==SOURCE
 h,regs,rows=read(raw)
 xs=np.unique(np.r_[np.arange(1,16385),[4**k for k in range(11)],np.random.default_rng(77).integers(1,3133453,65536)]).astype(np.uint32)
 sn=capture(rows,xs,77,h[3]);masks=get_masks(sn,len(xs))
 p=optimize(rows,sn,masks);r=rank_audit(rows,sn,masks);assert [x['rank_code_lower_bound'] for x in r]==[8,6,14,18];assert r[-1]['all_matrix_rank_sum']==784
 assert sum(x['old'] for x in p)==sum(x['new'] for x in p)==28
 new=write(h,regs,synth(rows,p));assert sha(new)==TARGET,(sha(new),len(read(new)[2]))
 assert len(read(new)[2])==35324
 # full-domain reference comparison with inherited paired replay; this does not invoke official KickMix.
 reports=test(raw,new,3133452)
 Path('band_synth.kmb').write_bytes(new)
 receipt=dict(source=SOURCE,target=TARGET,train=len(xs),patches=p,rank_audit=r,reports=reports,official=False,adopted=False)
 Path('rank_code_replay.json').write_text(json.dumps(receipt,indent=2)+'\n')
 print(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
