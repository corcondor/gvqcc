"""Sibling histories have opposite current HMR signs, independent of earlier phase debt."""
import reverse_bound as R
from reverse_bound import *
def solve(indices,budget):
 R.indices=indices;R.Z=[B[i] for i in indices];R.L=span(R.Z)
 degrees.cache_clear();close.cache_clear()
 N=len(indices);P=1<<(N+2)
 lim=int(budget*P)
 Q=[];d={};n=Counter()
 C3=close((),3);C4=close(C3,4)
 V3=set(span(C3));V4=set(span(C4))
 # Without this extra inclusion F1 outside C4 only has lower bound 2.
 strong=set(extension(C3,5))<=V4
 def floor(s,j):
  if j>2:return j*P
  if set(s)<=V3:return j*P
  if set(s)<=V4:return 3*P//2 if j==1 else 2*P
  return (9*P//4 if strong else 2*P) if j==1 else 5*P//2
 def submit(s,c,p):
  if c>lim:return
  t=close(s,2)
  if t in d and d[t][0]<=c:return
  d[t]=c,p;heappush(Q,(c,t))
 submit((),0,[])
 while Q:
  wt,s=heappop(Q)
  if d[s][0]<wt:continue
  n[wt/P]+=1
  if len(s)==N:
   print('bound',wt/P,'states',sorted(n.items()),'path',d[s][1],flush=True)
   return wt/P
  seen=set()
  for j in range(1,(2*lim-wt)//P+1):
   for v in sorted(choices(s,j+2)):
    if v in seen:continue
    seen.add(v)
    c=max(wt,floor(s,j));assert (wt+c)%2==0
    w=(wt+c)//2
    submit(canon(s+(v,)),w,d[s][1]+[(j,w/P,labels([v]))])
 raise AssertionError('no path within budget')
if __name__=='__main__':
 for I,lim in [([1,3,4,6,7,8,9,10,14,16,18],2.125),([1,3,4,6,7,8,9,14,16,18],2.125),([1,3,4,6,7,9,14,16,18],2.25)]:
  print(I);assert solve(I,lim)==lim
