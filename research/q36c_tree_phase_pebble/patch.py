# SPDX-License-Identifier: Apache-2.0
# Exact q36c donor, no probabilistic predicate replacement.
from pathlib import Path
from fractions import Fraction
import sys,struct
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_temporal_field_projection'))
from build import Tape, sha, verify_phase, PARENT
UNIT=1<<24
# Original phase windows from #567/#573. All local guards remain intact.
SITES=[
 (115938925,115939175,[2,5,7,44,54,69,72,81,83,97,112,115,121,156,179,189,215,232,243,276,277,280,359],[103,131,210,217,328,347],Fraction(57,2)),
 (117282297,117282547,[5,15,30,44,48,67,98,103,121,123,131,146,156,162,163,190,210,255,261,276,307,328,379,837],[63,112,115,179,189,243],Fraction(59,2)),
 (123191580,123191830,[1,9,26,30,54,72,81,85,97,146,151,162,179,188,189,219,232,243,277,280,287,347,359,379],[44,78,131,163,168,328],Fraction(59,2))
]
def parse(path):
 p={};best={}
 with open(path) as f:
  while True:
   l=f.readline()
   if not l:break
   typ,n,s,c,h,t,m,r,a=l.split()
   n,s,c,h,t,m,r,a=map(int,(n,s,c,h,t,m,r,a))
   nodes=[tuple(map(int,f.readline().split())) for _ in range(m)]
   roots=list(map(int,f.readline().split()));act=list(map(int,f.readline().split()))
   assert len(roots)==r and len(act)==a
   rec=(typ,Fraction(c,UNIT),h,t,nodes,roots,act)
   (p if typ=='P' else best)[(n,s)]=rec
 return p,best
def phase(W,C,p,best):
 rows=[]
 def emit(op,a=0,b=0,t=0,bit=0,c=0):rows.append((op,a,b,t,bit,c))
 def rec(terms,free,depth=0,root=False):
  n=len(terms);s=len(free)
  if n==1:emit(16,terms[0]);return
  if n==2:emit(32,*terms);return
  if n==3:emit(48,*terms);return
  typ,_,_,_,nodes,roots,act=(best if root else p)[(n,s)]
  live={};free=sorted(free)
  def wire(i):return terms[-i-1] if i<0 else live[i]
  def cover(i):
   if i<0 or i in live:return [wire(i)]
   a,b,_=nodes[i];return cover(a)+cover(b)
  phases=0
  for a in act:
   if a>0:
    j=a-1;assert j not in live and free
    x,y,_=nodes[j];u,v=wire(x),wire(y)
    t=free.pop(0);emit(49,u,v,t);live[j]=t
   elif a<0:
    j=-a-1;w=live.pop(j);free.append(w);free.sort()
    coin=691866+depth;assert coin<691922
    emit(80,w,bit=coin);emit(129,c=coin)
    rec(cover(j),free.copy(),depth+1);emit(1)
   else:
    phases+=1
    if typ in ('P','B'):
     j=len(nodes)-1
     if j in live:emit(32,live[j],terms[-1])
     else:emit(48,live[j-1],terms[-2],terms[-1])
    elif len(roots)==2:emit(32,*[wire(x) for x in roots])
    elif len(roots)==3:emit(48,*[wire(x) for x in roots])
    else:raise ValueError('bad roots')
  assert not live and phases==1 and len(free)==s
 for w in W:emit(17,w)
 rec(W,C,root=True)
 for w in W[::-1]:emit(17,w)
 return rows
def main():
 src,dst,plans,audit,mp=sys.argv[1:];assert sha(src)==PARENT
 p,best=parse(plans);t=Tape(src);patches=[]
 approved={int(x.split()[1]) for x in open(audit) if x.startswith('SAFE ')}
 saving=Fraction(0);hm=0;static=0
 for lo,hi,W,C,oldcost in SITES:
  old=t.read(lo,hi)
  assert verify_phase(old,W,C)==(oldcost,31)
  if lo not in approved:print('UNAPPROVED',lo);continue
  rows=phase(W,C,p,best)
  cost,h=verify_phase(rows,W,C)
  cert=best[(len(W),len(C))]
  assert (cost,h)==(cert[1],cert[2])
  pay=lambda ops:sum((r[0]&127) in (48,49) for r in ops)
  assert pay(rows)==cert[3]
  if cost>oldcost or (cost==oldcost and h>=31):continue
  patches.append((lo,hi,rows))
  saving+=oldcost-cost;hm+=31-h;static+=pay(old)-pay(rows)
  print('EXACT_PATCH',lo,'local_Epaid',oldcost,'->',cost,'HMR',31,'->',h,'static_paid',pay(old),'->',pay(rows),'ops',hi-lo,'->',len(rows),flush=True)
 print('LOCAL_AGGREGATE',str(saving),hm,static,flush=True)
 if saving<=0:print('NO_POSITIVE_EXPECTED_LOCAL_GAIN');return
 t.write(dst,patches)
 # Exact KMB header: new IDs are contiguous from the parent bit count.
 maxid=max([691865]+[b for _,_,rs in patches for op,a,c,t,b,g in rs if op==80]+[g for _,_,rs in patches for op,a,c,t,b,g in rs if op==129])
 with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',maxid+1))
 orig=np.flatnonzero((t.ops&127)==80).astype('<u8');keys=[];cur=0;nextkey=1<<60
 for lo,hi,rows in patches:
  a=np.searchsorted(orig,lo);b=np.searchsorted(orig,hi)
  keys.extend(orig[cur:a].tolist())
  assert b-a==31
  for r in rows:
   if (r[0]&127)==80:keys.append(nextkey);nextkey+=1
  cur=b
 keys.extend(orig[cur:].tolist())
 np.array(keys,dtype='<u8').tofile(mp)
 print('EXACT_CANDIDATE',sha(dst),'HMR',len(orig),'->',len(keys),'local_Epaid_saved',saving,flush=True)
if __name__=='__main__':main()
