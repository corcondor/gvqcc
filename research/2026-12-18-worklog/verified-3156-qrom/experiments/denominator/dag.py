from life import *
from collections import defaultdict
from functools import lru_cache
from time import time
def allpaths(n):
 Ps=[tuple(map(int,l.split()))for l in open('p%d'%n)]
 G=defaultdict(list)
 V={frozenset([0])};sizes=[]
 for j in range(1,10):
  T=set();count=0
  for s in V:
   for a,b,u in Ps:
    if a>>8 in s and b>>8 in s and u>>8 not in s:
     h=s.union(x^(u>>8) for x in s)
     G[h].append((s,a,b,u));T.add(h);count+=1
  V=T;sizes.append((len(V),count))
 print('flags',n,sizes,flush=True)
 return G
if __name__=='__main__':
 for i in [0,1,3]:
  g=allpaths(i)
  paths=defaultdict(int);paths[frozenset([0])]=1
  for k,p in g.items():
   for s,a,b,u in p:paths[k]+=paths[s]
  print('paths',paths[frozenset(range(512))])
