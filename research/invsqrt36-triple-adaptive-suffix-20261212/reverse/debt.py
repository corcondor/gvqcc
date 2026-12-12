"""Sibling histories have opposite current HMR signs, independent of earlier phase debt."""
import reverse_bound as R
from reverse_bound import *
def solve(indices,budget):
 R.indices=indices;R.Z=[B[i] for i in indices];R.L=span(R.Z)
 degrees.cache_clear();close.cache_clear()
 N=len(indices);P=1<<N
 lim=int(budget*P)
 Q=[];d={};n=Counter()
 def submit(s,c,p):
  if c>lim:return
  t=close(s,2+c//P)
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
  for j in range(1+wt//P,(2*lim-wt)//P+1):
   for v in sorted(choices(s,j+2)):
    if v in seen:continue
    seen.add(v)
    assert (wt+j*P)%2==0
    w=(wt+j*P)//2
    submit(canon(s+(v,)),w,d[s][1]+[(j,w/P,labels([v]))])
 print('greater than',budget,sorted(n.items()))
if __name__=='__main__':
 for I,lim in [([4,6,7,14,16,18],2.625),([1,6],2.5),([3,6],3),([1,4],3),([3,4],3),([1,6,7],3)]:
  print(I);solve(I,lim)
