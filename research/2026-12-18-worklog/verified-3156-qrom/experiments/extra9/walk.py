from allprod import *
from collections import defaultdict,Counter
def test(X,O,tp):
 paths=defaultdict(list);L=[frozenset([0])];P=list(planes(X))
 for j in range(9):
  R=set()
  for s in L:
   for a,b,c in P:
    if a>>8 in s and b>>8 in s and c>>8 not in s:
     e=s.union(k^(c>>8)for k in s);R.add(e);paths[e].append((s,a,b,c))
  L=R
 stats=Counter()
 def rec(V,E,o,peak):
  if peak>17:return
  if len(V)==1:
   stats[peak]+=1
   if peak<=10:yield o[::-1]
   return
  for U,a,b,c in paths[V]:
   r=next((t for t in E if (t>>8)not in U),0)
   if not r:continue
   M=cn([a,b]+[z^r if z>>8 not in U else z for z in E])
   H=cn(M+(c^r,))
   yield from rec(U,H,o+[(a,b,c,H,E)],max(peak,len(M)+1))
 ok=list(rec(frozenset(range(512)),O,[],0))
 print('ranking',tp,stats,flush=True)
 if ok:pickle.dump((X,O,ok),open(str(tp)+'solution.p','wb'))
