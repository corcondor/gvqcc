from dag import *
from collections import Counter
import sys
def walk(n):
 G=allpaths(n);V=inst(gs[n])
 stats=Counter()
 def recurse(H,E,states,peak=0):
  if len(H)==1:
   stats[peak]+=1
   if peak<=10:yield states[::-1]
   return
  for S,a,b,u in G[H]:
   C=canonical(list(E)+[a,b])
   v=next((x for x in C if x>>8 not in S),None)
   if v is None:continue
   B=canonical([x if x>>8 in S else x^v for x in C]+[v^u])
   assert all(x>>8 in S for x in B)
   yield from recurse(S,B,states+[(a,b,u,list(B),list(E))],max(peak,len(B),len(C)))
 yield from recurse(frozenset(range(512)),canonical([64,128,8192,16384,32768,65536]),[])
 print(n,stats)
if __name__=='__main__':
 for n in [0,1,3]:
  valid=list(walk(n));json.dump(valid,open(f'order{n}.json','w'))
  if valid:print('first',valid[0])
