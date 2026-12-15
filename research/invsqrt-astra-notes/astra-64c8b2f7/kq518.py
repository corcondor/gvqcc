"""Search a witness over selected scale cohorts by GF(2) elimination; verify independently using kq517.py.  Sparse ANF in formal HMR coins, with coefficients as input bitsets."""
from pathlib import Path
from collections import Counter
from functools import reduce
import sys
import hashlib
import numpy as np
import kickmix as km
from formal581 import read,sha
assert sha('child484.kmb')=='450d89f3d28aa06c991eb4b0458c2bedc40119292f04c7ecbb5c90bbe40836e7'
K=['']+read('child484.kmb');N=3133452
def insert(d,v):
 while v and (j:=v.bit_length()-1) in d:v^=d[j]
 if v:d[v.bit_length()-1]=v
def rem(d,v):
 r=0
 while v:
  j=v.bit_length()-1
  if j in d:v^=d[j]
  else:r|=1<<j;v^=1<<j
 return r
def sl(v):
 while v:
  b=v&-v;yield b.bit_length()-1;v^=b
from time import perf_counter
import random
mask=0
def add(a,b):
    if not a:return b
    if not b:return a
    new=a.copy()
    for z,c in b.items():
        d=new.get(z,0)^c
        if d:new[z]=d
        elif z in new:del new[z]
    return new
def mul(a,b):
    if not a or not b:return {}
    if a==one:return b
    if b==one:return a
    r={}
    for k,u in a.items():
        for l,v in b.items():
            z=k|l
            d=r.get(z,0)^(u&v)
            if d:r[z]=d
            elif z in r:del r[z]
    return r
def symbol(i):return {1<<i:mask}
one={0:mask}
def replace(lines,Q0,B0,start,obs):
    Q=Q0[:];B=B0[:];phase={}
    track=0
    cond=one;stack=[];rot=[];paid=Counter();observed=[]
    seen={}
    chain=[]
    F=-2
    TR=-1
    PT=start+1
    localcoins=0
    for k,s in enumerate(lines,1):
        if k in (F+1,TR):chain.append((Q[:],B[:]))
        if k==TR:
            assert not any(z for u in Q for z in u)
            q=[u.get(0,0)for u in Q]
            rows=word(q,[33,12,20,8,24,0])+((word(q,[3,4,19,2])^15)<<6)
            print("rows",len(np.unique(rows)),"special",np.count_nonzero(np.isin(rows,[704,968])))
        if k in (6677,6678,7741,8614,20581):obs(k,'snap',[],Q,{})
        words=s.split()
        g=words[0]
        if g in ("APPEND_TO_REGISTER","REGISTER"):continue
        if g=='POP_CONDITION':
            cond=stack.pop();continue
        use=cond
        if 'if'in words:
            j=words.index('if')
            use=mul(use,B[int(words[j+1][1:])]);words=words[:j]
        if g=='PUSH_CONDITION':
            stack.append(cond);cond=use;continue
        if g=='Z_POW':
            assert not any(z&track for z in use)
            if k>PT:rot.append((words[2],use,Q[int(words[1][1:])]))
            continue
        p=[int(x[1:])for x in words[1:]]
        if g=='BIT_INVERT':B[p[0]]=add(B[p[0]],use);continue
        if (k>=PT or False) and g in ('CCX','CCZ','CSWAP'):
            assert all(x==mask for x in use.values())
            paid[tuple(sorted(use))]+=1
        if g=='HMR':
            i,j=p
            localcoins+=1
            # Coupled raw coins: two disjoint branches may reuse one variable since only one branch executes.
            if j==2124:observed.append((j,k,Q[i]));assert use==one
            fresh=symbol(j)
            assert not mul(seen.get(j,{}),use)
            seen[j]=add(seen.get(j,{}),use)
            if False:
                assert not stack and use==one and B[j]=={}
                print("fresh raw b",j,"at",k)
            assert not any(z&track for z in use)
            if (False) or k>=PT:phase=add(phase,mul(mul(use,fresh),Q[i]))
            B[j]=add(B[j],mul(use,add(fresh,B[j])))
            Q[i]=add(Q[i],mul(use,Q[i]))
        elif g in ('X','CX','CCX'):
            if k<PT:assert not any(z&track for z in use)
            val=use
            for i in p[:-1]:val=mul(val,Q[i])
            Q[p[-1]]=add(Q[p[-1]],val)
        elif g in ('SWAP','CSWAP'):
            assert not any(z&track for z in use)
            val=mul(use,add(Q[p[-1]],Q[p[-2]]))
            if g=='CSWAP':val=mul(val,Q[p[0]])
            for i in p[-2:]:Q[i]=add(Q[i],val)
        elif g in ('Z','NEG','CZ','CCZ'):
            if k<PT and not False:use={u:t for u,t in use.items() if u&track}
            if not use:continue
            val=use
            for i in p:val=mul(val,Q[i])
            phase=add(phase,val)
        else:raise ValueError(s)
        if k>=6678 and g in ('CCX','CSWAP') and use:obs(k,g,p,Q,use)
    assert not stack and cond==one
    return Q,B,phase,rot,paid,observed,chain
def test(K=K,show=0):
 global mask,one
 T=perf_counter();ms=list(range(64,256))+[j/4 for j in range(256,1024)if j%4]+[j/16 for j in random.Random(722).sample(range(1024,4096),1500)if j%4]
 xx=[];families=[]
 for u in ms:
  f=[]
  for s in range(8):
   x=u*4**s
   if x==int(x)and x<=N:f.append(len(xx));xx.append(int(x))
  families.append(f)
 M=mask=(1<<len(xx))-1;one={0:M};d={}
 for f in families:insert(d,sum(1<<j for j in f))
 base0={0:M};scale=None;target=None;cc=None
 def addq(q):
  for z in q.values():insert(d,z)
 def obs(i,g,p,Q,use):
  nonlocal scale,target,cc
  if i==6677 and g=='snap':target=Q[18][0];assert len(Q[18])==1;return
  if i==7741 and g=='snap':
   r=mul(Q[0],mul(Q[18],Q[22]));cc=r[0];assert len(r)==1
   print('ccz',cc.bit_count(),'q18',target.bit_count())
  if i==8614 and g=='snap':
   scale=[Q[j]for j in (13,17,28)]
   assert all(len(z)==1 and 0 in z for z in scale)
   assert not any('q13'in line.split()or'q17'in line.split()or'q28'in line.split()for line in K[8614:20581])
  full=g=='snap'and i in (6678,20581)
  if g=='snap'and not full:return
  targets=range(36)if full else p[1:]if g=='CSWAP'else p[2:]
  for j in targets:
   z=Q[j]; addq(z)
   for q in (scale if 8614<i<20581 else Q):
    addq(mul(q,z))
  if i in (6678,20581):print('rank',i,len(d),perf_counter()-T,flush=True)
 Q=[{0:sum(((x>>j)&1)<<i for i,x in enumerate(xx))}for j in range(22)]+[{}for i in range(14)]
 B=[{}for i in range(6112)]
 replace(K[1:],Q,B,len(K),obs)
 r=rem(d,target);print('res',len(d),r.bit_count(),perf_counter()-T,flush=True)
 if not r:return
 z=1<<(r.bit_length()-1)
 for i,w in sorted(d.items()):
  if (w&z).bit_count()&1:z|=1<<i
 assert ((z&target).bit_count()&1) and ((z&cc).bit_count()&1)and all((v&z).bit_count()%2==0 for v in d.values())
 print('WITNESS',z.bit_count(),'u18',(z&target).bit_count(),'cc',(z&cc).bit_count(),'elapsed',perf_counter()-T,flush=True)
 Path('dual518.txt').write_text(str([xx[i]for i in sl(z)]))
if __name__=='__main__':test()

