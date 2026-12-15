"""Causal dual certificate for b474, fixed physical data/measurement path; all formal coins.  Sparse ANF in formal HMR coins, with coefficients as input bitsets."""
from pathlib import Path
from collections import Counter
from functools import reduce
import sys
import hashlib
import numpy as np
import kickmix as km
from formal581 import read,sha
assert sha('child484.kmb')=='450d89f3d28aa06c991eb4b0458c2bedc40119292f04c7ecbb5c90bbe40836e7'
K=['']+read('child484.kmb')
from time import perf_counter
import ast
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
            if g=='CCZ'and k>=6678:obs(k,g,p,Q,use)
            if k<PT and not False:use={u:t for u,t in use.items() if u&track}
            if not use:continue
            val=use
            for i in p:val=mul(val,Q[i])
            phase=add(phase,val)
        else:raise ValueError(s)
        if k>=6678 and g in ('CCX','CSWAP') and use:obs(k,g,p,Q,use)
    assert not stack and cond==one
    return Q,B,phase,rot,paid,observed,chain
def test(K=K):
 global mask,one
 T=perf_counter();xx=ast.literal_eval(Path("dual518.txt").read_text())
 assert len(set(xx))==len(xx)and len(xx)%2==0 and min(xx)>=1 and max(xx)<=3133452
 M=mask=(1<<len(xx))-1;one={0:M};stats=Counter()
 d={};extra=0;vectors=set()
 def checkS(A):
  nonlocal extra
  for t,u in A.items():
   vectors.add(u)
   assert u.bit_count()%2==0
   for l,v in A.items():
    if l<t and (v&u).bit_count()%2:extra+=1
   x=u;w=(u.bit_count()>>1)&1
   while x and x.bit_length()-1 in d:
    v,r=d[x.bit_length()-1];x^=v;w^=r
   if x:d[x.bit_length()-1]=(x,w)
   else:assert not w,('S',t.bit_count())
 checkS(one)
 def chk(A):
  stats['coefficients']+=len(A);stats['columns']+=1
  assert not any(v.bit_count()&1 for v in A.values())
 def obs(i,g,p,Q,use):
  if g=='CCZ':
   stats['all_active_or_inactive_CCZ']+=1
   z=mul(Q[p[0]],mul(Q[p[1]],Q[p[2]]))
   if any(v.bit_count()&1 for v in z.values()):print('odd CCZ on witness',i,len(z))
   return
  if i==6677 and g=='snap':
   assert K[i]=='HMR q18 b474'and len(Q[18])==1 and Q[18][0].bit_count()%2
   print('L6677',Q[18][0].bit_count())
  if i==7741 and g=='snap':
   c=mul(Q[0],mul(Q[18],Q[22]))
   assert K[i]=='CCZ q18 q22 q0 if b474'and len(c)==1 and c[0].bit_count()%2
   print('L7741',c[0].bit_count())
  full=g=='snap'and i==6678
  if g=='snap'and not full:return
  stats[g]+=1
  targets=range(36)if full else p[1:]if g=='CSWAP'else p[2:]
  for j in targets:
   z=Q[j];chk(z);checkS(z)
   for q in Q:chk(mul(q,z))
 Q=[{0:sum(((x>>j)&1)<<i for i,x in enumerate(xx))}for j in range(22)]+[{}for i in range(14)]
 B=[{}for i in range(6112)]
 replace(K[1:],Q,B,len(K),obs)
 assert extra==0
 mu=0
 for i,(v,w) in sorted(d.items()):
  if ((v&mu).bit_count()&1)^w:mu|=1<<i
 assert all((v.bit_count()+2*(mu&v).bit_count())%4==0 for v in vectors)
 print('Z4 lift rank',len(d),'number of negative weights',mu.bit_count(),'distinct live ANF masks',len(vectors),'extra constraints',extra)
 Path('weights519.json').write_text(__import__('json').dumps({str(x):(-1 if mu>>i&1 else 1)for i,x in enumerate(xx)}))
 print('PASS all formal independent HMR symbols; witness points',len(xx),dict(stats),'seconds',perf_counter()-T)
if __name__=='__main__':test()

