import numpy as np
from itertools import combinations
import markerReplay as M
X=list(map(int,np.unique(np.r_[np.arange(1,2049),np.linspace(1,3133452,8192,dtype=int)])))
M.K=['']+M.read('child726.kmb')
M.K=[('Z '+w.split()[1]) if w.startswith('Z_POW ') else w for w in M.K]
want={12207:15,12209:15,12218:15,12220:15,12230:15,12235:15,12238:15,12242:18}
obs={};cuts={}
for k,g,p,h,q,b in M.replay(X,0,12242):
 if 12189<=k<=12205: cuts[k]=tuple(q)
 if k in want:obs[k]=q[want[k]]
one=(1<<len(X))-1
def elim(d,x):
 while x and x.bit_length() in d:x^=d[x.bit_length()]
 return x
def span(vals):
 d={}
 for x in vals:
  x=elim(d,x)
  if x:d[x.bit_length()]=x
 return d
def quad(v):return span([one]+v+[a&b for a,b in combinations(v,2)])
sets=[[12209,12220,12235],[12209,12220,12235,12230,12242]]
for k,Q in cuts.items():
 V=span([one,*Q]);V2=quad(list(Q))
 print(k,len(V),len(V2),[(len(span([elim(V,obs[j])for j in S])),len(span([elim(V2,obs[j])for j in S])))for S in sets])
