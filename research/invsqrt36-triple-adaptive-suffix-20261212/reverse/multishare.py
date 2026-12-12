"""Arbitrarily many triangular helper signals. See MULTI.md, original builder Syed Asad Ali."""
import reverse_bound as R
from reverse_bound import B,Y,span,mat,labels,extension,close,choices,canon
from heapq import heappush,heappop
from collections import Counter

def solve(indices,cutoff):
 R.indices=indices;R.Z=[B[i]for i in indices];R.L=span(R.Z)
 R.degrees.cache_clear();R.close.cache_clear()
 N=len(indices)
 assert len(mat(Y+R.Z))==11+N
 P=1<<(N+2);limit=int(cutoff*P)
 q=close(());s3=close((),3);s4=close(s3,4);full=canon(range(1<<N))
 V3=set(span(s3));V4=set(span(s4))
 print('directions',indices,'ranks',len(q)+11,len(s3)+11,len(s4)+11)
 print('D5(C3) intersection',labels(extension(s3,5)),'C4',labels(s4))
 assert set(extension(s3,5))<=V4 and len(s4)<N
 # Lower bounds after spending 1,2,>=3 paid, selected by current live space.
 def d(s):return 0 if set(s)<=V3 else 1 if set(s)<=V4 else 2
 val=[(0,0),(P//2,0),(5*P//4,P//2)]
 def active(s,c):
  return c*P+(val[d(s)][c-1] if c<=2 else 0)
 frontier={};Q=[];n=Counter()
 def submit(s,wt,path):
  if wt>limit:return
  if s in frontier and frontier[s][0]<=wt:return
  frontier[s]=(wt,path);heappush(Q,(wt,s))
 submit(q,0,[])
 for t in (s3,s4,full):
  submit(t,active(t,1),[('activation',active(t,1)/P,labels(t))])
 while Q:
  wt,s=heappop(Q)
  if wt!=frontier[s][0]:continue
  n[wt/P]+=1
  if len(s)==N:
   print('states',sorted(n.items()))
   print('bound',wt/P,'reverse path',frontier[s][1],flush=True)
   return wt/P
  assert wt<=active(s,1)
  c={0:wt}
  for j in range(1,9):
   if len(c)==2**(N-len(s)) or wt+active(s,j)>2*limit:break
   for z in choices(s,j+2):c.setdefault(z,active(s,j))
  def step(A,start):
   for v in seq:
    if v<=start:continue
    V=[v^e for e in A]
    if min(V)<v:continue
    T=A+V;num=sum(c[e]for e in T)
    assert num%len(T)==0
    fee=num//len(T)
    if fee>limit:continue
    t=close(canon(s+tuple(T)))
    submit(t,fee,frontier[s][1]+[(fee/P,labels(canon(T)))])
    step(T,v)
  seq=sorted(set(c)-{0});step([0],0)
 raise AssertionError('budget too low')
for indexes,goal in [
 ([1,3,4,6,7,8,9,10,14,16,18],2.125),
 ([1,3,4,6,7,9,14,16,18],2.25)]:
 result=solve(indexes,goal)
 assert result==goal
