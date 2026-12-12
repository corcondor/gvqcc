"""Exclude each possible first AND of the five-product model."""
from collections import defaultdict, Counter
import json,sys
data=[tuple(map(int,s.split()))for s in sys.stdin]
assert [(u,v)for u,v,k in data]==[(u,v)for u in range(1,256)for v in range(u+1,256)if (u^v)>v]
assert all(0<=k<16 for u,v,k in data)
good=defaultdict(set)
for u,v,k in data:
 # For a fixed half-space a=r, the two cosets inside this 6-flat family
 # both have to pass before its splitting form b mod a may be used.
 for a,b,w in ((u,v,lambda s,t:s),(v,u,lambda s,t:t),(u^v,u,lambda s,t:s^t)):
  for r in range(2):
   if all(k>>(s+2*t)&1 for s in range(2)for t in range(2)if w(s,t)==r):
     good[a,r].add(min(b,b^a))
G=set()
for a,r in list(good):
 X=good[a,r]
 if any(min(b^c,b^c^a)in X for b in X for c in X if b<c): G.add((a,r))
first=[(u,v)for u,v,k in data if all((a,r)in G for r in (0,1)for a in (u,v,u^v))]
print(json.dumps(dict(six_flats=4*len(data),six_not_excluded=sum(k.bit_count()for _,_,k in data),
 seven_flats=510,seven_not_excluded=sorted(G),possible_first_planes=len(data),
 first_planes_not_excluded=first),indent=2))
assert not first
