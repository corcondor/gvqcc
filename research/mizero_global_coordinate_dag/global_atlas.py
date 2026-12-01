#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Whole-tape omitted-coordinate atlas. Direct affine exchanges, virtual updates,
shortest path. Sample-discovered relations require independent replay.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh and team.
See inherited NOTICE and LICENSE.
"""
import sys,json,random,functools,time,argparse
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'r3262_maoxin36'))
from build_deferred import read,write,sha
from full_domain import to_mask,MAX_X
FULL=36;MASK=(1<<36)-1;INF=(10**30,)*3

def ix(x):
 while x:
  a=x&-x;yield a.bit_length()-1;x^=a

def affine(q,f):
 basis={};relations=[]
 for j,v in [(36,f),*enumerate(q)]:
  c=1<<j
  while v:
   p=v.bit_length()-1
   if p not in basis:basis[p]=(v,c);break
   w,d=basis[p];v^=w;c^=d
  if not v:relations.append(c)
 return relations

def relation(rel,j,k=None):
 bj=[r for r in rel if r>>j&1]
 if k is None:return min(bj,key=int.bit_count)
 both=[r for r in bj if r>>k&1]
 if not both:both=[x^y for x in bj for y in rel if y>>k&1]
 assert both and all(r>>j&1 and r>>k&1 for r in both)
 return min(both,key=int.bit_count)

def train(rows,lanes,seed):
 rng=random.Random(seed);xs=np.array(list(range(1,1025))+[rng.randrange(1,MAX_X+1) for _ in range(lanes-1024)],dtype=np.uint64);n=len(xs);f=(1<<n)-1
 q=[to_mask((xs>>j)&1) for j in range(22)]+[0]*14;b=[0]*4096;m=[rng.getrandbits(n) for _ in b];stack=[f];rels=[];weights=[]
 for i in range(len(rows)+1):
  rels.append(affine(q,f) if len(stack)==1 else [])
  if i==len(rows):break
  op,qs,bit,cond,ang=rows[i];k=op&127;g=stack[-1]
  if cond is not None:g&=b[cond]
  weights.append(g.bit_count() if k in (48,49,50) else 0)
  if k==1:
   if op==129:stack.append(g)
   else:stack.pop()
  elif k==17:q[qs[0]]^=g
  elif k==33:q[qs[1]]^=g&q[qs[0]]
  elif k==34:a,c=qs;d=g&(q[a]^q[c]);q[a]^=d;q[c]^=d
  elif k==49:q[qs[2]]^=g&q[qs[0]]&q[qs[1]]
  elif k==50:a,c,d=qs;v=g&q[a]&(q[c]^q[d]);q[c]^=v;q[d]^=v
  elif k==80:v=m[bit]&g;q[qs[0]]&=f^g;b[bit]=(b[bit]&(f^g))|v
  elif k==64:b[bit]&=f^g
  elif k==65:b[bit]|=g
  elif k==66:b[bit]^=g
 assert len(stack)==1
 return rels,weights,n

def step(row,j,depth):
 op,qs,bit,cond,ang=row;k=op&127
 if j==FULL or j not in qs:return j,False
 if k in (17,33,49) and j==qs[-1]:return j,True
 if k==34 and cond is None and depth==0:return qs[1] if j==qs[0] else qs[0],True
 return None,False

def solve(rows,rels,weights,mode):
 valid=range(36 if mode=='full35' else 37);costs=[INF]*37
 for j in range(22,36):costs[j]=(0,0,0)
 if mode!='full35':costs[FULL]=(0,0,0)
 prev=[];depth=0
 def add(c,p,f,s):return tuple(a+b for a,b in zip(c,(f,p,s) if mode=='coverage' else (p,f,s)))
 for i in range(len(rows)+1):
  eligible=list(ix(functools.reduce(int.__or__,rels[i],0)&MASK));connected=eligible+([FULL] if mode!='full35' and eligible else [])
  after=costs[:];src=list(range(37))
  if connected:
   j=min(connected,key=lambda j:costs[j]);best=costs[j]
   if best!=INF:
    for k in connected:
     c=add(best,0,0,1)
     if c<after[k]:after[k]=c;src[k]=j
  if i==len(rows):
   final=min([j for j in valid if j>=22],key=lambda j:after[j]);return prev,src,final if after[final]!=INF else None,after[final],i
  nextc=[INF]*37;back=[None]*37;row=rows[i]
  for j in valid:
   if after[j]==INF:continue
   k,skip=step(row,j,depth)
   if k is None:continue
   c=add(after[j],0 if skip else weights[i],j==FULL,0)
   if c<nextc[k]:nextc[k]=c;back[k]=(src[j],j,skip)
  prev.append(back);costs=nextc
  if all(c==INF for c in costs):return prev,src,None,INF,i
  if row[0]==129:depth+=1
  elif row[0]==1:depth-=1

def unpack(path,rows):
 prev,src,final,cost,blocked=path;post=final;cur=src[post];choices=[]
 for i in reversed(range(len(rows))):
  old,new,skip=prev[i][cur];choices.append((old,new,cur,skip));cur=old
 return cur,list(reversed(choices)),(src[post],post)

def emit(h,regs,rows,rels,path,mode,out):
 start,choices,end=unpack(path,rows);loc={j:j for j in range(36) if j!=start};free=start if start!=FULL else None
 if mode=='full35':loc={j:j-int(j>start) for j in loc};free=None
 outrows=[];switches=[];skips=[];fullops=0
 def gate(k,qs=()):outrows.append((k,tuple(qs),None,None,None))
 def xor_into(p,r,exclude):
  if r>>36&1:gate(17,[p])
  for j in ix(r&MASK):
   if j not in exclude:gate(33,[loc[j],p])
 def switch(a,b,i):
  nonlocal free
  if a==b:return
  rr=relation(rels[i],b if a==FULL else a,None if a==FULL or b==FULL else b)
  if a==FULL:
   p=loc[b];xor_into(p,rr,{b});free=p;del loc[b]
  elif b==FULL:
   assert free is not None;p=free;xor_into(p,rr,{a});loc[a]=p;free=None
  else:
   p=loc[b];xor_into(p,rr,{a,b});del loc[b];loc[a]=p
  switches.append((i,a,b,rr))
 for i,(old,j,k,skip) in enumerate(choices):
  switch(old,j,i);op,qs,bit,cond,ang=rows[i]
  if skip:
   if op==34:
    a,b=qs;other=b if j==a else a;loc[j]=loc.pop(other)
   elif op&127 in (48,49,50):skips.append((i,op,qs,cond))
  else:outrows.append((op,tuple(loc[v] for v in qs),bit,cond,ang))
  fullops+=int(j==FULL)
 switch(*end,len(rows));final=end[1]
 if mode!='full35' and final!=FULL:
  assert free is not None;loc[final]=free
 for j in range(22):
  p=loc[j]
  if p!=j:
   other=next(k for k,v in loc.items() if v==j);gate(34,[p,j]);loc[other]=p;loc[j]=j
 hh=h[:];hh[2]=35 if mode=='full35' else 36
 raw=write(hh,regs,outrows);out.write_bytes(raw)
 return dict(mode=mode,sha256=sha(raw),width=read(raw)[0][2],ops=len(outrows),static_paid=sum(r[0]&127 in (48,49,50) for r in outrows),switches=switches,skipped_paid=skips,full_ops=fullops,source_ops=len(rows),objective=path[3])

def main():
 p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--lanes',type=int,default=8192);p.add_argument('--seed',type=int,default=83921);p.add_argument('--out',type=Path,default=Path('.'));a=p.parse_args()
 a.out.mkdir(parents=True,exist_ok=True);raw=a.source.read_bytes();h,regs,rows=read(raw)
 assert sha(raw)=='1dea9641abd86406957e345a9d5dfe98355262d5c3425989d2fd56409ccb8a29'
 rels,weights,n=train(rows,a.lanes,a.seed);report={'source_sha256':sha(raw),'source_static_paid':sum(r[0]&127 in (48,49,50) for r in rows),'training_lanes':n,'source_training_paid':sum(weights)/n,'results':[]}
 for mode in ('full35','coverage','paid'):
  path=solve(rows,rels,weights,mode)
  r={'mode':mode,'blocked_cut':path[4]} if path[2] is None else emit(h,regs,rows,rels,path,mode,a.out/(mode+'.kmb'))
  report['results'].append(r);print({k:v if k not in ('switches','skipped_paid') else len(v) for k,v in r.items()},flush=True)
 assert report['results'][0]['blocked_cut']==350
 assert report['results'][2]['sha256']=='27a98b98e1a5b0d92e8d993ed6b9cc50fac869ac7545b11e26e772fc363ed7e0'
 assert report['results'][2]['full_ops']==7546 and report['results'][2]['static_paid']==1751
 (a.out/'receipt.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
